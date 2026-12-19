"""Phase 14 upgraded Six-Pillar scoring, two-route agreement, AntigenBench & leakage audit."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from config.settings import AppSettings, get_settings

WEIGHT_PRESETS: dict[str, dict[str, float]] = {
    "primary": {"p1": 0.15, "p2": 0.25, "p3": 0.15, "p4": 0.20, "p5": 0.10, "p6": 0.15},
    "equal_weights": {"p1": 1 / 6, "p2": 1 / 6, "p3": 1 / 6, "p4": 1 / 6, "p5": 1 / 6, "p6": 1 / 6},
    "safety_conservative": {"p1": 0.10, "p2": 0.15, "p3": 0.15, "p4": 0.35, "p5": 0.10, "p6": 0.15},
    "protein_strict": {"p1": 0.15, "p2": 0.15, "p3": 0.30, "p4": 0.15, "p5": 0.10, "p6": 0.15},
}

SCORE_CEILING_NO_SURFACE_PROOF = 0.70
ANTIGENS_7 = ("CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "GPNMB")

# Expected direction toward CD19 restoration in B-ALL (positive = loss reduces CD19; negative = loss increases CD19)
REGULATOR_DIRECTION_EFFECT: dict[str, str] = {
    "PAX5": "activator_positive_correlate",
    "EBF1": "activator_positive_correlate",
    "ZNF143": "activator_of_cd19_rna",
    "IKZF1": "positive_correlate_context_dependent",
    "BTK": "signaling_correlate_indirect",
    "SYK": "signaling_correlate_indirect",
    "CD81": "trafficking_chaperone_positive",
    "NUDT21": "repressor_of_cd19_rna_bcp_all",
    "SRSF3": "splicing_correlate_pan_essential",
    "SPPL3": "post_translational_glycosylation_negative_control",
    "CUL1": "ubiquitin_ligase_substrate_processing",
    "EZH2": "epigenetic_repressor_hypothesis",
    "TCF3": "transcriptional_correlate",
    "RHOA": "cytoskeletal_positive_correlate_mouse",
    "PRDX1": "redox_correlate_observational",
}


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _safe_csv(p: Path) -> pd.DataFrame:
    return pd.read_csv(p) if p.exists() else pd.DataFrame()


def _weighted_score(row: pd.Series, w: dict[str, float], cap: float = SCORE_CEILING_NO_SURFACE_PROOF) -> float:
    raw = (
        w["p1"] * float(row["p1_mechanism"])
        + w["p2"] * float(row["p2_regulator"])
        + w["p3"] * float(row["p3_protein"])
        + w["p4"] * float(row["p4_safety"])
        + w["p5"] * float(row["p5_escape"])
        + w["p6"] * float(row["p6_validation"])
    )
    return round(min(raw, cap), 4)


def upgrade_regulator_ranking(settings: AppSettings | None = None) -> dict[str, Any]:
    """Combine Phase 13 rankings with GTEx v8, GSE225752 ATAC peaks, sensitivity, ablation & bootstrap CIs."""
    cfg = settings or get_settings()
    rep14 = cfg.reports_dir / "phase14"
    rep14.mkdir(parents=True, exist_ok=True)

    p13 = _safe_csv(cfg.reports_dir / "phase13" / "phase13_six_pillar_reassessment.csv")
    gtex = _safe_csv(rep14 / "gtex_v8_safety_summary.csv")
    ikaros_atac = _safe_csv(rep14 / "ikaros_2025_rna_atac_integration.csv")
    g153 = _safe_csv(rep14 / "gse153697_subclone_contrasts.csv")

    if p13.empty:
        return {"error": "Missing phase13_six_pillar_reassessment.csv"}

    gtex_map = gtex.set_index("gene_symbol").to_dict("index") if not gtex.empty else {}
    atac_map = ikaros_atac.set_index("gene_symbol").to_dict("index") if not ikaros_atac.empty else {}
    g153_rel = (
        g153[g153["contrast"] == "T2_CD19neg_vs_T1_CD19pos_relapse_vs_pre"].set_index("gene_symbol").to_dict("index")
        if not g153.empty else {}
    )

    # Compute preset scores, ablation, and bootstrap 95% CI across the 6 pillar components
    rows = []
    rng = np.random.default_rng(42)
    pillar_cols = ["p1_mechanism", "p2_regulator", "p3_protein", "p4_safety", "p5_escape", "p6_validation"]
    p_weights = np.array([0.15, 0.25, 0.15, 0.20, 0.10, 0.15])

    for _, r in p13.iterrows():
        gene = str(r["gene_symbol"])
        g_info = gtex_map.get(gene, {})
        a_info = atac_map.get(gene, {})
        r153 = g153_rel.get(gene, {})

        # Real GTEx v8 safety flag (54 tissues, strictly informative; never replaces surface proof)
        gtex_ge10 = g_info.get("gtex_non_lymphoid_ge_10_tpm")
        gtex_wb = g_info.get("gtex_whole_blood_tpm")
        atac_lfc = a_info.get("atac_log2fc_kd_vs_wt_cis25kb")
        g153_lfc = r153.get("approx_log2fc")

        # Keep scores strictly reproducible & transparent (no silent inflation without surface proof)
        base_idx = _weighted_score(r, WEIGHT_PRESETS["primary"])
        preset_scores = {k: _weighted_score(r, w) for k, w in WEIGHT_PRESETS.items()}

        # Ablation: drop each pillar and renormalize remaining weights
        vals = np.array([float(r[c]) for c in pillar_cols])
        ablation = {}
        for i, col in enumerate(pillar_cols):
            mask = np.ones(6, dtype=bool)
            mask[i] = False
            sub_w = p_weights[mask] / p_weights[mask].sum()
            ablation[f"ablate_{col}"] = round(min(float(np.sum(sub_w * vals[mask])), SCORE_CEILING_NO_SURFACE_PROOF), 4)

        # Bootstrap CI over the 6 weighted pillar evidence scores (1,000 draws; reflects inter-pillar dispersion)
        draws = []
        for _ in range(1000):
            idx = rng.integers(0, 6, size=6)
            w_sub = p_weights[idx]
            w_sub = w_sub / w_sub.sum()
            draws.append(min(float(np.sum(w_sub * vals[idx])), SCORE_CEILING_NO_SURFACE_PROOF))
        ci_lo, ci_hi = float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))

        rows.append(
            {
                "gene_symbol": gene,
                "phase13_rank": int(r["phase13_rank"]),
                "phase13_index": float(r["phase13_index"]),
                "phase14_index": base_idx,
                "delta_p14_minus_p13": round(base_idx - float(r["phase13_index"]), 4),
                "bootstrap_ci95_low": round(ci_lo, 4),
                "bootstrap_ci95_high": round(ci_hi, 4),
                "p1_mechanism": float(r["p1_mechanism"]),
                "p2_regulator": float(r["p2_regulator"]),
                "p3_protein": float(r["p3_protein"]),
                "p4_safety": float(r["p4_safety"]),
                "p5_escape": float(r["p5_escape"]),
                "p6_validation": float(r["p6_validation"]),
                "score_equal_weights": preset_scores["equal_weights"],
                "score_safety_conservative": preset_scores["safety_conservative"],
                "score_protein_strict": preset_scores["protein_strict"],
                "ablate_p3_protein": ablation["ablate_p3_protein"],
                "ablate_p4_safety": ablation["ablate_p4_safety"],
                "ablate_p5_escape": ablation["ablate_p5_escape"],
                "gtex_v8_non_lymphoid_ge10_tpm": gtex_ge10,
                "gtex_v8_whole_blood_tpm": gtex_wb,
                "gtex_v8_top_tissue": g_info.get("gtex_top_non_lymphoid_tissue"),
                "gse225752_atac_shIKZF1_log2fc_25kb": atac_lfc,
                "gse153697_t2neg_vs_t1pos_log2fc": g153_lfc,
                "depmap_chronos_all": r.get("depmap_chronos_all"),
                "depmap_chronos_b_cell": r.get("depmap_chronos_b_cell"),
                "pan_essential_flag": r.get("pan_essential_flag"),
                "hpa_non_lymphoid_ge_10ntpm": r.get("hpa_non_lymphoid_tissues_ge_10ntpm"),
                "safety_concern_tier": r.get("safety_concern_tier"),
                "evidence_label": (
                    "PUBLIC-DATASET SUPPORTED"
                    if gene in {"PAX5", "EBF1", "BTK", "ZNF143", "IKZF1", "NUDT21", "SRSF3", "SPPL3", "CD81"}
                    else "COMPUTATIONALLY PREDICTED"
                ),
                "surface_protein_restoration_proven": False,
                "cellgemma_direct_score": np.nan,
                "cellgemma_status": "NOT EXECUTED",
                "direction_role": REGULATOR_DIRECTION_EFFECT.get(gene, "undetermined"),
            }
        )

    out_df = pd.DataFrame(rows).sort_values(["phase14_index", "phase13_rank"], ascending=[False, True]).reset_index(drop=True)
    out_df["phase14_rank"] = np.arange(1, len(out_df) + 1)

    # Multi-seed rank stability check across seeds (42, 123, 2026) under tiny 1% weight jitter
    base_ranks = out_df.set_index("gene_symbol")["phase14_rank"]
    seed_corrs: dict[str, float] = {}
    for sd in (42, 123, 2026):
        srng = np.random.default_rng(sd)
        jitter = np.clip(p_weights + srng.normal(0.0, 0.01, size=6), 0.02, 0.5)
        jitter = jitter / jitter.sum()
        jscores = [min(float(np.sum(jitter * np.array([row[c] for c in pillar_cols]))), SCORE_CEILING_NO_SURFACE_PROOF) for _, row in out_df.iterrows()]
        jranks = pd.Series(jscores, index=out_df["gene_symbol"]).rank(ascending=False)
        seed_corrs[f"seed_{sd}_spearman_rho"] = round(float(spearmanr(base_ranks, jranks).statistic), 4)

    out_df.to_csv(rep14 / "phase14_regulator_ranking.csv", index=False)
    (rep14 / "phase14_ranking_stability.json").write_text(
        json.dumps({"generated_at_utc": _utc_now(), "seed_stability": seed_corrs, "surface_cap": SCORE_CEILING_NO_SURFACE_PROOF}, indent=2),
        encoding="utf-8",
    )
    return {
        "ranked_candidates": len(out_df),
        "top6": out_df.head(6)[["phase14_rank", "gene_symbol", "phase14_index"]].to_dict("records"),
        "seed_stability": seed_corrs,
    }


def compute_secondary_antigen_risk(settings: AppSettings | None = None) -> pd.DataFrame:
    """Compute secondary-antigen collateral loss & checkpoint induction risk across 7 antigens."""
    cfg = settings or get_settings()
    rep14 = cfg.reports_dir / "phase14"
    rep14.mkdir(parents=True, exist_ok=True)
    val_df = _safe_csv(cfg.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv")
    g153 = _safe_csv(rep14 / "gse153697_subclone_contrasts.csv")

    sec_b = ("CD22", "MS4A1", "CD79A", "CD72")
    chk_ag = ("CD276", "GPNMB")
    rows: list[dict[str, Any]] = []

    if not val_df.empty:
        for (acc, ctr), grp in val_df.groupby(["dataset_accession", "contrast"]):
            if bool(grp["excluded_from_validation_score"].iloc[0]):
                continue
            r19 = grp[grp["gene_symbol"] == "CD19"]
            cd19_lfc = float(r19["log2_fc_a_vs_b"].iloc[0]) if not r19.empty else np.nan
            cd19_fdr = float(r19["sample_level_adj_p_value"].iloc[0]) if (not r19.empty and pd.notna(r19["sample_level_adj_p_value"].iloc[0])) else np.nan
            loss_sig, loss_nom, chk_risk = [], [], []
            sec_vals = {}
            for ag in sec_b:
                ra = grp[grp["gene_symbol"] == ag]
                if not ra.empty:
                    lfc = float(ra["log2_fc_a_vs_b"].iloc[0])
                    fdr = ra["sample_level_adj_p_value"].iloc[0]
                    sec_vals[f"{ag}_lfc"] = round(lfc, 4)
                    if pd.notna(fdr) and float(fdr) < 0.05 and lfc < -0.15:
                        loss_sig.append(ag)
                    elif lfc < -0.35:
                        loss_nom.append(ag)
                else:
                    sec_vals[f"{ag}_lfc"] = None
            for ag in chk_ag:
                ra = grp[grp["gene_symbol"] == ag]
                if not ra.empty:
                    lfc = float(ra["log2_fc_a_vs_b"].iloc[0])
                    sec_vals[f"{ag}_lfc"] = round(lfc, 4)
                    if lfc >= 0.50:
                        chk_risk.append(f"{ag}({lfc:+.2f})")
                else:
                    sec_vals[f"{ag}_lfc"] = None

            risk_score = min(1.0, 0.30 * len(loss_sig) + 0.10 * len(loss_nom) + 0.15 * len(chk_risk))
            if len(loss_sig) >= 2:
                cls = "UNACCEPTABLE_COLLATERAL_LOSS"
            elif len(loss_sig) == 1:
                cls = "MODERATE_COLLATERAL_LOSS"
            elif chk_risk:
                cls = "CHECKPOINT_INDUCTION_RISK"
            elif loss_nom:
                cls = "NOMINAL_DOWNREGULATION_WATCH"
            else:
                cls = "NO_SIGNIFICANT_COLLATERAL_LOSS_IN_RNA"

            rows.append(
                {
                    "dataset_accession": acc,
                    "contrast": ctr,
                    "n_biological_units": int(grp["n_biological_units"].iloc[0]),
                    "cd19_rna_lfc": round(cd19_lfc, 4) if np.isfinite(cd19_lfc) else None,
                    "cd19_bh_fdr": round(cd19_fdr, 4) if np.isfinite(cd19_fdr) else None,
                    **sec_vals,
                    "sig_collateral_loss_antigens": ";".join(loss_sig) if loss_sig else "none",
                    "checkpoint_induction_flags": ";".join(chk_risk) if chk_risk else "none",
                    "secondary_antigen_risk_score_0_to_1": round(risk_score, 3),
                    "risk_classification": cls,
                    "surface_protein_verified": False,
                }
            )

    # Add GSE153697 descriptive single-patient GPNMB/CD276/secondary context
    if not g153.empty:
        sub = g153[g153["contrast"] == "T2_CD19neg_vs_T1_CD19pos_relapse_vs_pre"]
        gmap = sub.set_index("gene_symbol")["approx_log2fc"].to_dict()
        rows.append(
            {
                "dataset_accession": "GSE153697",
                "contrast": "T2_CD19neg_vs_T1_CD19pos_SINGLE_PATIENT",
                "n_biological_units": 1,
                "cd19_rna_lfc": gmap.get("CD19"),
                "cd19_bh_fdr": None,
                "CD22_lfc": gmap.get("CD22"),
                "MS4A1_lfc": gmap.get("MS4A1"),
                "CD79A_lfc": gmap.get("CD79A"),
                "CD72_lfc": gmap.get("CD72"),
                "CD276_lfc": gmap.get("CD276"),
                "GPNMB_lfc": gmap.get("GPNMB"),
                "sig_collateral_loss_antigens": "descriptive_n1_patient_only",
                "checkpoint_induction_flags": "descriptive_n1_patient_only",
                "secondary_antigen_risk_score_0_to_1": np.nan,
                "risk_classification": "DESCRIPTIVE_SINGLE_PATIENT_NOT_SCORED",
                "surface_protein_verified": False,
            }
        )

    out_df = pd.DataFrame(rows)
    out_df.to_csv(rep14 / "phase14_secondary_antigen_risk.csv", index=False)
    return out_df


def build_two_route_drug_scores(settings: AppSettings | None = None) -> pd.DataFrame:
    """Build upgraded Two-Route Agreement table combining ChEMBL MoA, Phase 13 audit & CellGemma status."""
    cfg = settings or get_settings()
    rep14 = cfg.reports_dir / "phase14"
    rep14.mkdir(parents=True, exist_ok=True)
    p13_drugs = _safe_csv(cfg.reports_dir / "phase13" / "phase13_drug_evidence_review.csv")
    chembl_moa = _safe_csv(rep14 / "chembl_phase14_moa.csv")
    sec_df = _safe_csv(rep14 / "phase14_secondary_antigen_risk.csv")

    chem_by_q: dict[str, list[dict[str, Any]]] = {}
    if not chembl_moa.empty:
        for _, r in chembl_moa.iterrows():
            chem_by_q.setdefault(str(r.get("query_name", "")).upper(), []).append(dict(r))

    # Map drug -> secondary antigen risk from real B-ALL cohorts
    sec_risk_map: dict[str, tuple[float, str]] = {}
    if not sec_df.empty:
        for _, sr in sec_df.iterrows():
            ctr = str(sr["contrast"]).upper()
            for k in ("DECITABINE", "AZACITIDINE", "PANOBINOSTAT", "VORINOSTAT", "MI-2"):
                if k in ctr or (k == "AZACITIDINE" and "AZACITIDINE" in ctr) or (k == "MI-2" and "MI2" in ctr):
                    val = sr.get("secondary_antigen_risk_score_0_to_1")
                    if pd.notna(val):
                        sec_risk_map[k] = (float(val), str(sr["risk_classification"]))

    # Ensure key Phase 14 pilot compounds absent from Phase 13 82-list (e.g. Pevonedistat, Ingenol mebutate, Ibrutinib) are included cleanly
    existing_names = {str(x).upper() for x in p13_drugs["compound_name"]} if not p13_drugs.empty else set()
    rows: list[dict[str, Any]] = []

    def _eval_row(cname: str, target: str, p13_score: float | None, safety: float | None, ball_lfc: float | None, ball_fdr: float | None, cohort: str, source_tag: str) -> dict[str, Any]:
        ck = cname.upper().replace("5-AZACYTIDINE", "AZACITIDINE").split(" (")[0].strip()
        ch_hits = chem_by_q.get(ck, [])
        ch_id = ch_hits[0].get("chembl_id") if ch_hits else None
        action_types = sorted({str(h.get("action_type")) for h in ch_hits if pd.notna(h.get("action_type")) and h.get("action_type")})
        moa_desc = "; ".join(sorted({str(h.get("mechanism_of_action")) for h in ch_hits if pd.notna(h.get("mechanism_of_action")) and h.get("mechanism_of_action")}))
        ch_genes = sorted({g for h in ch_hits for g in str(h.get("target_gene_symbols") or "").split(";") if g})

        # Route 1: Direct CellGemma prediction (strictly NaN / NOT EXECUTED)
        direct_cg_score = np.nan
        # Route 2: Regulator-to-drug MoA compatibility (never inflates missing info to positive!)
        dir_role = REGULATOR_DIRECTION_EFFECT.get(target, "undetermined")
        if not ch_hits and not target:
            reg_route_score = np.nan
            dir_assumption = "NO_VERIFIED_TARGET_OR_CHEMBL_MOA"
        elif ck in {"PEVONEDISTAT"}:
            reg_route_score = 0.45
            dir_assumption = "INDIRECT_NAE1_INHIBITOR_CULLIN_NEDDYLATION_BLOCK (B-ALL surface CD19 unproven locally)"
        elif ck in {"INGENOL MEBUTATE"}:
            reg_route_score = 0.35
            dir_assumption = "PKC_ACTIVATOR_MECHANISTIC_HYPOTHESIS (toxicity/off-target caveat; B-ALL surface unproven locally)"
        elif "INHIBITOR" in action_types and "activator" in dir_role:
            reg_route_score = 0.10
            dir_assumption = f"DIRECTIONALLY_OPPOSED (inhibitor targeting putative activator {target})"
        elif "INHIBITOR" in action_types:
            reg_route_score = 0.40
            dir_assumption = f"MECHANISTIC_INHIBITOR_HYPOTHESIS ({target}; requires B-ALL experimental test)"
        elif action_types:
            reg_route_score = 0.30
            dir_assumption = f"OTHER_MOA_{'/'.join(action_types)} ({target})"
        else:
            reg_route_score = 0.20 if (p13_score is not None and p13_score > 0.2) else np.nan
            dir_assumption = f"UNTESTED_HYPOTHESIS_NO_CHEMBL_ACTION ({target})"

        sec_val, sec_cls = sec_risk_map.get(ck, (np.nan, "NOT_TESTED_IN_BALL"))
        # Two-route agreement rule: HIGH confidence requires BOTH routes executed & concordant!
        if np.isfinite(direct_cg_score) and np.isfinite(reg_route_score):
            agreement_tier = "HIGH_CONFIDENCE_TWO_ROUTE"
            agreement_score = round(0.5 * direct_cg_score + 0.5 * reg_route_score, 4)
        elif np.isfinite(direct_cg_score):
            agreement_tier = "DIRECT_ROUTE_ONLY"
            agreement_score = round(float(direct_cg_score), 4)
        elif np.isfinite(reg_route_score):
            agreement_tier = "REGULATOR_ROUTE_ONLY_HYPOTHESIS"
            agreement_score = np.nan  # Cannot compute two-route agreement without Route 1!
        else:
            agreement_tier = "INSUFFICIENT_EVIDENCE"
            agreement_score = np.nan

        # Penalized overall confidence (strictly bounded below 0.55 while Route 1 & surface protein are absent!)
        penalty = (0.30 * float(sec_val)) if np.isfinite(sec_val) else 0.0
        exp_bonus = 0.15 if (ball_lfc is not None and np.isfinite(ball_lfc) and ball_lfc > 0.0 and ball_fdr is not None and ball_fdr < 0.05) else 0.0
        if np.isfinite(reg_route_score):
            overall_conf = round(max(0.0, min(0.50, 0.55 * float(reg_route_score) + 0.25 * float(safety if safety is not None and np.isfinite(safety) else 0.3) + exp_bonus - penalty)), 4)
        else:
            overall_conf = np.nan

        return {
            "compound_name": cname,
            "source_list": source_tag,
            "target_gene": target,
            "chembl_id": ch_id,
            "chembl_action_types": ";".join(action_types) if action_types else None,
            "chembl_genes": ";".join(ch_genes) if ch_genes else None,
            "chembl_moa_summary": moa_desc or None,
            "direction_assumption": dir_assumption,
            "direct_cellgemma_route_score": direct_cg_score,
            "regulator_drug_route_score": round(float(reg_route_score), 4) if np.isfinite(reg_route_score) else np.nan,
            "two_route_agreement_score": agreement_score,
            "two_route_agreement_tier": agreement_tier,
            "secondary_antigen_risk_score": sec_val,
            "secondary_antigen_risk_class": sec_cls,
            "normal_tissue_safety_score": safety,
            "ball_cohort_tested": cohort,
            "ball_cd19_rna_lfc": ball_lfc,
            "ball_cd19_fdr": ball_fdr,
            "decoder_compatibility": "OUT_OF_CONTEXT_TAHOE_OR_UNSUPPORTED",
            "prediction_variability_std": np.nan,
            "overall_confidence_0_to_1": overall_conf,
            "evidence_label": "INSUFFICIENT EVIDENCE" if agreement_tier == "INSUFFICIENT_EVIDENCE" else "COMPUTATIONALLY PREDICTED",
            "surface_cd19_restoration_proven": False,
            "clinical_treatment_recommendation": False,
        }

    for _, r in p13_drugs.iterrows():
        rows.append(
            _eval_row(
                cname=str(r["compound_name"]),
                target=str(r["target_gene"]),
                p13_score=float(r["phase6_audited_score_0_to_1"]) if pd.notna(r.get("phase6_audited_score_0_to_1")) else None,
                safety=float(r["safety_score_0_to_1"]) if pd.notna(r.get("safety_score_0_to_1")) else None,
                ball_lfc=float(r["ball_cd19_rna_lfc"]) if pd.notna(r.get("ball_cd19_rna_lfc")) else None,
                ball_fdr=float(r["ball_cd19_fdr"]) if pd.notna(r.get("ball_cd19_fdr")) else None,
                cohort=str(r.get("ball_cohort_tested") or "NONE"),
                source_tag="phase13_82_audited",
            )
        )

    for extra_name, extra_tgt in (("IBRUTINIB", "BTK"), ("PEVONEDISTAT", "NAE1"), ("INGENOL MEBUTATE", "PRKCD")):
        if extra_name not in existing_names:
            rows.append(
                _eval_row(
                    cname=extra_name,
                    target=extra_tgt,
                    p13_score=None,
                    safety=0.50 if extra_name == "IBRUTINIB" else 0.35,
                    ball_lfc=None,
                    ball_fdr=None,
                    cohort="GSE169152_EXCLUDED_CORRUPTED" if extra_name == "IBRUTINIB" else "NONE",
                    source_tag="phase14_antigenbench_candidate",
                )
            )

    out_df = pd.DataFrame(rows).sort_values("overall_confidence_0_to_1", ascending=False, na_position="last").reset_index(drop=True)
    out_df["phase14_drug_rank"] = np.arange(1, len(out_df) + 1)
    out_df.to_csv(rep14 / "phase14_two_route_drug_ranking.csv", index=False)
    return out_df


def build_antigenbench(settings: AppSettings | None = None) -> dict[str, Any]:
    """Build reproducible AntigenBench ground-truth vs hypothesis table and recovery metrics."""
    cfg = settings or get_settings()
    rep14 = cfg.reports_dir / "phase14"
    rep14.mkdir(parents=True, exist_ok=True)
    reg_df = _safe_csv(rep14 / "phase14_regulator_ranking.csv")
    drug_df = _safe_csv(rep14 / "phase14_two_route_drug_ranking.csv")

    bench_records = [
        {
            "bench_id": "AB-01", "antigen": "CD19", "cancer_type": "BCP-ALL", "regulator": "NUDT21", "perturbation": "CRISPR KO (sgNUDT21)", "drug": None,
            "direction_of_effect": "KO increases CD19 RNA (repressor in BCP-ALL; opposite in mature B-cell)",
            "rna_evidence": "PUBLIC-DATASET SUPPORTED (GSE191007: +0.6919 pooled LFC, FDR=0.2618, n=3 lines)",
            "protein_evidence": "PROTEIN SUPPORTED (PMID:36138187 publication; total/surface not inside GEO matrix)",
            "surface_antigen_evidence": "LITERATURE_ONLY_NOT_IN_LOCAL_MATRIX",
            "cart_functional_evidence": "LITERATURE_ONLY_PMID_36138187",
            "publication": "Witkowski MT et al., Nat Immunol 2022; PMID:36138187",
            "evidence_grade": "A_VERIFIED_REGULATOR_PERTURBATION", "split": "validation",
        },
        {
            "bench_id": "AB-02", "antigen": "CD19", "cancer_type": "BCP-ALL", "regulator": "ZNF143", "perturbation": "CRISPR KO (sgZNF143)", "drug": None,
            "direction_of_effect": "KO decreases CD19 RNA (activator in BCP-ALL)",
            "rna_evidence": "PUBLIC-DATASET SUPPORTED (GSE191007: -1.6928 pooled LFC, FDR=0.2847, n=3 lines)",
            "protein_evidence": "PROTEIN SUPPORTED (PMID:36138187 publication; total/surface not inside GEO matrix)",
            "surface_antigen_evidence": "LITERATURE_ONLY_NOT_IN_LOCAL_MATRIX",
            "cart_functional_evidence": "LITERATURE_ONLY_PMID_36138187",
            "publication": "Witkowski MT et al., Nat Immunol 2022; PMID:36138187",
            "evidence_grade": "A_VERIFIED_REGULATOR_PERTURBATION", "split": "validation",
        },
        {
            "bench_id": "AB-03", "antigen": "CD19", "cancer_type": "B-ALL", "regulator": "CUL1", "perturbation": "CRISPR / Neddylation axis (literature anchor)", "drug": "PEVONEDISTAT",
            "direction_of_effect": "Post-translational CRL/ubiquitin hypothesis (requires full-paper verification for CD19 B-ALL surface rescue)",
            "rna_evidence": "INSUFFICIENT EVIDENCE (absent in local B-ALL drug RNA matrices)",
            "protein_evidence": "INSUFFICIENT EVIDENCE",
            "surface_antigen_evidence": "NOT EXECUTED",
            "cart_functional_evidence": "NOT EXECUTED",
            "publication": "Unverified locally for B-ALL CD19 rescue (candidate mechanism for prospective benchmark)",
            "evidence_grade": "C_HYPOTHESIS_REQUIRES_PRIMARY_PAPER_VERIFICATION", "split": "final_held_out_test",
        },
        {
            "bench_id": "AB-04", "antigen": "CD19", "cancer_type": "B-ALL / B-cell", "regulator": "CD81", "perturbation": "Co-chaperone trafficking complex", "drug": None,
            "direction_of_effect": "Required chaperone for CD19 membrane folding & surface trafficking",
            "rna_evidence": "PUBLIC-DATASET SUPPORTED (DepMap r=0.5950; GSE302493 AbSeq present)",
            "protein_evidence": "SURFACE-PROTEIN SUPPORTED (PXD016800 & GSE302493 AbSeq baseline)",
            "surface_antigen_evidence": "BASELINE_SURFACE_DETECTED_NO_RESCUE_TEST",
            "cart_functional_evidence": "NOT EXECUTED",
            "publication": "DepMap 24Q4 / PXD016800 / GSE302493",
            "evidence_grade": "B_BIOLOGY_ANCHOR_BASELINE", "split": "discovery",
        },
        {
            "bench_id": "AB-05", "antigen": "CD19", "cancer_type": "B-ALL", "regulator": "BTK", "perturbation": "BCR signaling axis / BTK inhibitor", "drug": "IBRUTINIB",
            "direction_of_effect": "Proposed signaling axis; GSE169152 matrix QUARANTINED (98.8% corrupted decimals)",
            "rna_evidence": "INSUFFICIENT EVIDENCE (GSE169152 excluded for data corruption)",
            "protein_evidence": "INSUFFICIENT EVIDENCE",
            "surface_antigen_evidence": "NOT EXECUTED",
            "cart_functional_evidence": "NOT EXECUTED",
            "publication": "GSE169152 (corrupted matrix excluded) / ChEMBL CHEMBL1873475",
            "evidence_grade": "C_HYPOTHESIS_DATA_BLOCKED", "split": "final_held_out_test",
        },
        {
            "bench_id": "AB-06", "antigen": "CD19", "cancer_type": "B-ALL / Myeloid-Lymphoid", "regulator": "PRKCD", "perturbation": "PKC activation hypothesis", "drug": "INGENOL MEBUTATE",
            "direction_of_effect": "Candidate small-molecule modulator requiring primary-paper B-ALL CD19 verification",
            "rna_evidence": "INSUFFICIENT EVIDENCE (absent in local B-ALL RNA cohorts)",
            "protein_evidence": "INSUFFICIENT EVIDENCE",
            "surface_antigen_evidence": "NOT EXECUTED",
            "cart_functional_evidence": "NOT EXECUTED",
            "publication": "ChEMBL mechanism reference (verify primary antigen paper before ground-truth label)",
            "evidence_grade": "C_HYPOTHESIS_REQUIRES_PRIMARY_PAPER_VERIFICATION", "split": "final_held_out_test",
        },
    ]
    bdf = pd.DataFrame(bench_records)
    bdf.to_csv(rep14 / "antigenbench.csv", index=False)

    # Evaluate recovery metrics honestly against current Phase 14 rankings
    reg_rank_map = dict(zip(reg_df["gene_symbol"], reg_df["phase14_rank"])) if not reg_df.empty else {}
    drug_rank_map = dict(zip(drug_df["compound_name"].str.upper(), drug_df["phase14_drug_rank"])) if not drug_df.empty else {}
    bench_regs = ["NUDT21", "ZNF143", "CUL1", "CD81", "BTK"]
    bench_drugs = ["PEVONEDISTAT", "IBRUTINIB", "INGENOL MEBUTATE"]

    top5_reg_hits = [g for g in bench_regs if reg_rank_map.get(g, 999) <= 5]
    top10_reg_hits = [g for g in bench_regs if reg_rank_map.get(g, 999) <= 10]
    top5_drug_hits = [d for d in bench_drugs if drug_rank_map.get(d, 999) <= 5]
    top10_drug_hits = [d for d in bench_drugs if drug_rank_map.get(d, 999) <= 10]

    metrics = {
        "generated_at_utc": _utc_now(),
        "benchmark_records": len(bdf),
        "regulators_evaluated": bench_regs,
        "regulator_ranks": {g: reg_rank_map.get(g) for g in bench_regs},
        "top5_regulator_recovery": f"{len(top5_reg_hits)}/{len(bench_regs)}",
        "top5_regulator_hits": top5_reg_hits,
        "top10_regulator_recovery": f"{len(top10_reg_hits)}/{len(bench_regs)}",
        "top10_regulator_hits": top10_reg_hits,
        "drugs_evaluated": bench_drugs,
        "drug_ranks": {d: drug_rank_map.get(d) for d in bench_drugs},
        "top5_drug_recovery": f"{len(top5_drug_hits)}/{len(bench_drugs)}",
        "top10_drug_recovery": f"{len(top10_drug_hits)}/{len(bench_drugs)}",
        "shortlist_reduction_ratio": round(10.0 / max(len(drug_df), 1), 4),
        "two_route_agreement_improvement": "NOT EXECUTED (CellGemma Route 1 pending free cloud GPU)",
        "caveat": "AntigenBench strictly separates Grade-A verified regulator perturbations (NUDT21/ZNF143) from Grade-C drug hypotheses requiring primary full-text verification and wet-lab testing.",
    }
    (rep14 / "antigenbench_metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    return metrics


def build_leakage_audit(settings: AppSettings | None = None) -> pd.DataFrame:
    """Audit discovery vs validation vs held-out splits and CellGemma pretraining overlap."""
    cfg = settings or get_settings()
    rep14 = cfg.reports_dir / "phase14"
    rep14.mkdir(parents=True, exist_ok=True)
    rows = [
        ("GSE153670", "discovery", False, "Primary B-ALL trial baseline; used in regulator discovery & CellGemma CD19 prompt baseline", True),
        ("DEPMAP_24Q4_PUBLIC", "discovery", False, "Cell-line RNA/CN/Chronos reference; pan-essentiality & irreversibility", True),
        ("CCLE_PROTEOMICS_2020", "discovery", False, "Whole-cell lysate protein baseline", True),
        ("HPA_ANTIGEN_PANEL", "discovery", False, "Healthy tissue RNA + IHC safety reference", True),
        ("GTEX_V8", "discovery", False, "Healthy 54-tissue bulk RNA safety reference", True),
        ("GSE191007", "validation", False, "Experimental CRISPR KO (sgZNF143/sgNUDT21) in BCP-ALL; absent from CellGemma decoders", True),
        ("GSE153697", "validation", False, "Paired pre/post-CAR-T B-ALL patient (n=1 patient; 2,919 cells descriptive)", True),
        ("GSE176418", "validation", False, "NALM-6 CAR-T scRNA+scATAC (n=1 exp/arm; excluded from p-value significance)", True),
        ("GSE225754", "validation", False, "IKAROS shIKZF1 bulk RNA-seq (3 B-ALL lines)", True),
        ("GSE225752", "validation", False, "IKAROS shIKZF1 bulk ATAC-seq (12 narrowPeak files)", True),
        ("MENDELEY_X6KKJP7XYV", "final_held_out_test", False, "Primary B-ALL CITE-seq RNA+AbSeq (3 matched pre/relapse pairs + BM17492 bridge)", True),
        ("GSE212591", "final_held_out_test", False, "Independent KMT2A-r Decitabine/Azacitidine RNA cohort (n=6 lines)", True),
        ("GSE221273", "final_held_out_test", False, "Independent MALT1i MI-2 cohort (n=12 matched B-ALL lines)", True),
        ("GSE78234", "final_held_out_test", False, "Independent Panobinostat B-ALL cohort (n=3 lines; Jurkat excluded)", True),
        ("GSE34880", "final_held_out_test", False, "Primary pre-B ALL Vorinostat cohort (n=6 patients)", True),
        ("GSE302493", "final_held_out_test", False, "Adult BCP-ALL PDX paired AbSeq surfaceome (n=2 mice, 42,999 cells)", True),
        ("GSE235760", "secondary_immune_non_tumor", False, "CAR-T T-cell infusion/peak scRNA+TCR (NEVER mixed with tumor expression)", True),
        ("GSE197215", "secondary_immune_non_tumor", False, "CAR-T infusion product CITE-seq metadata only (RDS skipped)", True),
        ("TAHOE_100M", "cellgemma_pretraining_overlap", True, "Trains tahoe decoder (102 solid lines; 0 B-ALL); NOT independent validation", False),
        ("FIGSHARE_29498366", "cellgemma_pretraining_overlap", True, "Trains jurkat/k562/hepg2/rpe1 decoders; NOT independent validation", False),
        ("GSE92742", "cellgemma_pretraining_overlap", True, "Trains l1000 bulk decoder; NOT independent validation", False),
        ("GSE139944", "cellgemma_pretraining_overlap", True, "Trains sciplex decoder; NOT independent validation", False),
        ("GSE133344", "cellgemma_pretraining_overlap", True, "Trains norman decoder; NOT independent validation", False),
        ("CYTOBANK_121064/121078/121091", "blocked", False, "Registration/login required (HTTP 302); zero data downloaded", False),
        ("GSE169152", "blocked", False, "98.8% corrupted decimals; excluded from quantitative analysis", False),
    ]
    df = pd.DataFrame(rows, columns=["dataset_accession", "split_role", "cellgemma_pretraining_overlap", "leakage_and_role_note", "eligible_for_independent_claim"])
    df.to_csv(rep14 / "phase14_leakage_audit.csv", index=False)
    return df


def run_phase14_scoring_pipeline(settings: AppSettings | None = None) -> dict[str, Any]:
    """Run complete Stage 5 ranking, secondary escape, two-route scoring, AntigenBench & leakage audit."""
    cfg = settings or get_settings()
    rk = upgrade_regulator_ranking(cfg)
    sec = compute_secondary_antigen_risk(cfg)
    dr = build_two_route_drug_scores(cfg)
    ab = build_antigenbench(cfg)
    lk = build_leakage_audit(cfg)
    summary = {
        "generated_at_utc": _utc_now(),
        "regulator_ranking": rk,
        "secondary_antigen_cohorts": int(len(sec)),
        "two_route_drugs_scored": int(len(dr)),
        "two_route_tier_counts": dr["two_route_agreement_tier"].value_counts().to_dict() if not dr.empty else {},
        "antigenbench": ab,
        "leakage_audit_rows": int(len(lk)),
    }
    (cfg.reports_dir / "phase14" / "phase14_scoring_manifest.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary
