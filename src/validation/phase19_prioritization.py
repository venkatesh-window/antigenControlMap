"""Phase 19 read-only evidence-weighted CAR-T antigen restoration candidate prioritization.

Integrates Phase 18 external B-ALL RNA evidence (GSE214319, GSE78234, GSE272398)
with existing Phase 5/13/14/15 regulator rankings, drug-target reviews, GTEx/HPA
safety tables, secondary-antigen escape risks, and CellGemma top_k=1000 visibility.

Strictly read-only with respect to Phase 0-18 outputs, gates, and registries.
Never trains a model, never runs GPU inference, never downloads raw data, never
pools RNA-seq/microarray/protein modalities, and never assigns HIGH confidence
without direct, independent B-ALL evidence and post-perturbation protein support.
"""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings

ANTIGENS: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276")
ANTIGEN_DISPLAY: dict[str, str] = {
    "CD19": "CD19",
    "CD22": "CD22",
    "MS4A1": "CD20/MS4A1",
    "CD33": "CD33",
    "CD276": "CD276",
}
VALID_CONFIDENCE: frozenset[str] = frozenset({"HIGH", "MODERATE", "LOW", "INSUFFICIENT_EVIDENCE"})
SCORE_CEILING_NO_SURFACE_PROOF = 0.70

CANDIDATE_SPECS: tuple[dict[str, Any], ...] = (
    # Priority regulators (Phase 13/14 + Phase 16-18 ZNF217)
    {"candidate_name": "PAX5", "candidate_type": "regulator", "target_gene": "PAX5"},
    {"candidate_name": "EBF1", "candidate_type": "regulator", "target_gene": "EBF1"},
    {"candidate_name": "BTK", "candidate_type": "regulator", "target_gene": "BTK"},
    {"candidate_name": "ZNF143", "candidate_type": "regulator", "target_gene": "ZNF143"},
    {"candidate_name": "PRDX1", "candidate_type": "regulator", "target_gene": "PRDX1"},
    {"candidate_name": "IKZF1", "candidate_type": "regulator", "target_gene": "IKZF1"},
    {"candidate_name": "NUDT21", "candidate_type": "regulator", "target_gene": "NUDT21"},
    {"candidate_name": "SRSF3", "candidate_type": "regulator", "target_gene": "SRSF3"},
    {"candidate_name": "SPPL3", "candidate_type": "regulator", "target_gene": "SPPL3"},
    {"candidate_name": "ZNF217", "candidate_type": "regulator", "target_gene": "ZNF217"},
    # Focus small-molecule drugs (existing audited cohorts + Phase 18)
    {"candidate_name": "Panobinostat", "candidate_type": "drug", "target_gene": "HDAC1"},
    {"candidate_name": "Dexamethasone", "candidate_type": "drug", "target_gene": "NR3C1"},
    {"candidate_name": "Decitabine", "candidate_type": "drug", "target_gene": "DNMT1"},
    {"candidate_name": "5-Azacytidine", "candidate_type": "drug", "target_gene": "DNMT1"},
    {"candidate_name": "Vorinostat", "candidate_type": "drug", "target_gene": "HDAC"},
    {"candidate_name": "MALT1-MI2", "candidate_type": "drug", "target_gene": "MALT1"},
    {"candidate_name": "Tirabrutinib", "candidate_type": "drug", "target_gene": "BTK"},
    {"candidate_name": "Ibrutinib", "candidate_type": "drug", "target_gene": "BTK"},
    {"candidate_name": "Tazemetostat", "candidate_type": "drug", "target_gene": "EZH2"},
)

INPUT_FILES: dict[str, str] = {
    "phase18_evidence": "reports/phase18/ball_external_evidence.csv",
    "phase18_consistency": "reports/phase18/ball_cross_dataset_consistency.csv",
    "phase13_pillars": "reports/phase13/phase13_six_pillar_reassessment.csv",
    "phase13_drugs": "reports/phase13/phase13_drug_evidence_review.csv",
    "phase14_secondary_risk": "reports/phase14/phase14_secondary_antigen_risk.csv",
    "phase14_gtex": "reports/phase14/gtex_v8_safety_summary.csv",
    "phase14_mendeley": "reports/phase14/mendeley_pre_vs_relapse_pairs.csv",
    "phase15_visibility": "reports/phase15/phase15_gene_token_compatibility.csv",
    "phase15_modality": "reports/phase15/phase15_modality_evidence_matrix.csv",
    "phase5_hpa": "reports/phase5/phase5_hpa_expanded_evidence.csv",
}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _safe_float(v: Any) -> float:
    try:
        x = float(v)
        return x if np.isfinite(x) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def _load_inputs(project_root: Path) -> tuple[dict[str, pd.DataFrame], dict[str, dict[str, Any]]]:
    dfs: dict[str, pd.DataFrame] = {}
    hashes: dict[str, dict[str, Any]] = {}
    for key, rel in INPUT_FILES.items():
        p = project_root / rel
        if not p.exists():
            raise FileNotFoundError(f"Required upstream Phase 0-18 input missing: {p}")
        dfs[key] = pd.read_csv(p)
        hashes[key] = {"path": rel, "bytes": int(p.stat().st_size), "sha256": _sha256_file(p)}
    return dfs, hashes


def _format_safety_text(
    gene: str,
    gtex_map: dict[str, dict[str, Any]],
    hpa_map: dict[str, dict[str, Any]],
    p13_map: dict[str, dict[str, Any]],
) -> tuple[str, float, list[str]]:
    """Build factual normal-tissue/essentiality summary and deterministic penalty."""
    notes: list[str] = []
    flags: list[str] = []
    penalty = 0.0

    gx = gtex_map.get(gene)
    if gx is not None:
        n_ge10 = _safe_float(gx.get("gtex_non_lymphoid_ge_10_tpm"))
        max_tpm = _safe_float(gx.get("gtex_max_non_lymphoid_tpm"))
        top_t = str(gx.get("gtex_top_non_lymphoid_tissue") or "unknown")
        if np.isfinite(n_ge10):
            notes.append(f"GTEx v8: {int(n_ge10)}/51 non-lymphoid tissues >=10 TPM (max {max_tpm:.2f} in {top_t})")
            if n_ge10 >= 25:
                penalty += 0.12
                flags.append("broad_gtex_expression")
            elif n_ge10 >= 10:
                penalty += 0.06
                flags.append("moderate_gtex_expression")
    else:
        notes.append(f"{gene} not in cached GTEx v8 summary")

    hp = hpa_map.get(gene)
    if hp is not None:
        h_n = _safe_float(hp.get("hpa_non_lymphoid_tissues_ge_10ntpm"))
        tnk = _safe_float(hp.get("hpa_t_nk_cell_max_ntpm"))
        if np.isfinite(h_n):
            notes.append(f"HPA: {int(h_n)}/51 non-lymphoid tissues >=10 nTPM, T/NK max {tnk:.1f} nTPM")
            if h_n >= 25 and "broad_gtex_expression" not in flags:
                penalty += 0.10
                flags.append("broad_hpa_expression")
    elif gene == "CD33":
        notes.append("CD33 absent from cached HPA/GTEx tables (myeloid lineage risk requires external audit)")
        flags.append("missing_cached_safety_table")

    p13 = p13_map.get(gene)
    if p13 is not None:
        if str(p13.get("pan_essential_flag")).lower() == "true":
            notes.append(f"DepMap pan-essential (Chronos all={_safe_float(p13.get('depmap_chronos_all')):.3f})")
            penalty += 0.15
            flags.append("pan_essential")
        elif str(p13.get("safety_concern_tier")) == "LOW_SAFETY_ESSENTIAL":
            penalty += 0.12
            flags.append("low_safety_essential")
        dd = _safe_float(p13.get("b_all_deep_del"))
        if np.isfinite(dd) and dd > 0:
            notes.append(f"DepMap B-ALL deep deletions={int(dd)}")
    return "; ".join(notes), round(penalty, 4), flags


def _collect_pair_evidence(
    cand: dict[str, Any],
    antigen: str,
    dfs: dict[str, pd.DataFrame],
) -> dict[str, Any]:
    """Gather all distinct modality-separated evidence records for one (candidate, antigen) pair."""
    cname = cand["candidate_name"]
    ctype = cand["candidate_type"]
    tgene = cand["target_gene"]

    p18 = dfs["phase18_evidence"]
    sr = dfs["phase14_secondary_risk"]
    p13p = dfs["phase13_pillars"]
    p13d = dfs["phase13_drugs"]

    supporting_datasets: list[str] = []
    modalities: list[str] = []
    evidence_class = "computational_hypothesis"
    ball_context = "UNTESTED_NO_BALL_PERTURBATION"
    direction = "UNKNOWN"
    stat_strength_parts: list[str] = []
    lims: list[str] = []
    direct_up_sig = False
    direct_down_sig = False
    direct_pos_trend = False
    direct_insufficient = False
    direct_not_measured = False
    collateral_penalty = 0.0
    context_bonus = 0.0
    n_indep_ball_ds = 0
    secondary_risk_note = "none_recorded"

    # 1. Phase 18 direct B-ALL external evidence
    if cname == "Panobinostat":
        sub18 = p18[(p18["dataset_id"] == "GSE78234") & (p18["gene_symbol"] == antigen)]
        ball_sub = sub18[sub18["is_b_all_context"].astype(str).str.lower() == "true"]
        supporting_datasets.append("GSE78234")
        modalities.append("microarray_gpl570_rma_log2")
        evidence_class = "direct_ball_microarray_rna"
        ball_context = "B-ALL_MATCHED_3_LINES_PLUS_JURKAT_T_ALL_SEPARATED"
        up_lines = ball_sub[ball_sub["evidence_label"] == "RNA_UP"]["cell_line"].tolist()
        dn_lines = ball_sub[ball_sub["evidence_label"] == "RNA_DOWN"]["cell_line"].tolist()
        for _, r in ball_sub.iterrows():
            stat_strength_parts.append(
                f"GSE78234/{r['cell_line']}(n={int(r['n_treated'])}p): delta={r['effect_size']:+.4f} RMA_log2, FDR={r['adjusted_p_value']:.4g} [{r['evidence_label']}]"
            )
        if up_lines:
            direction = f"UP_IN_{','.join(up_lines)}"
            direct_up_sig = True
            n_indep_ball_ds = 1
            context_bonus = 0.15
        elif dn_lines:
            direction = f"DOWN_IN_{','.join(dn_lines)}"
            direct_down_sig = True
            n_indep_ball_ds = 1
            context_bonus = 0.15
        else:
            direction = "NO_SIGNIFICANT_CHANGE"
            n_indep_ball_ds = 1
            context_bonus = 0.10
        lims.append("Affymetrix GPL570 microarray only (not RNA-seq); single dose 5 nM 24 h; Jurkat T-ALL excluded from B-ALL verdict; subtype-specific (not pan-B-ALL).")

    elif cname == "Dexamethasone":
        sub18 = p18[(p18["dataset_id"] == "GSE214319") & (p18["gene_symbol"] == antigen)]
        supporting_datasets.append("GSE214319")
        modalities.append("rnaseq_gpl24676_deseq2_vst")
        evidence_class = "direct_ball_rnaseq_vst_low_power"
        ball_context = "B-ALL_MATCHED_3_LINES_VST_ONLY_N2"
        insuff = sub18[sub18["evidence_label"] == "INSUFFICIENT_EVIDENCE"]
        for _, r in sub18.iterrows():
            stat_strength_parts.append(
                f"GSE214319/{r['cell_line']}(n=2v2): dVST={r['effect_size']:+.4f}, FDR_s={r['adjusted_p_value']:.3g}/FDR_w={r['adjusted_p_value_welch']:.3g}/FDR_p={r['adjusted_p_value_paired']:.3g} [{r['evidence_label']}]"
            )
        if not insuff.empty:
            direct_insufficient = True
            neg_d = (insuff["effect_size"] < 0).any()
            pos_d = (insuff["effect_size"] > 0).any()
            direction = "MIXED_INSUFFICIENT_N2" if (neg_d and pos_d) else ("TEND_DOWN_INSUFFICIENT_N2" if neg_d else "TEND_UP_INSUFFICIENT_N2")
            if neg_d:
                collateral_penalty += 0.05
        else:
            direction = "NO_SIGNIFICANT_CHANGE"
        context_bonus = -0.08  # Low-power n=2 VST penalty
        lims.append("VST-only (no raw integer counts); n=2 vs n=2 low statistical power; divergent Student/Welch/paired FDRs; 4 undocumented Gres columns in sheet 1.")

    elif cname == "ZNF217":
        sub18 = p18[(p18["dataset_id"] == "GSE272398") & (p18["gene_symbol"] == antigen)]
        supporting_datasets.append("GSE272398")
        modalities.append("rnaseq_gpl24676_rsem_deseq2")
        evidence_class = "direct_ball_crispr_ko_rnaseq"
        ball_context = "B-ALL_MATCHED_KOPN8_ONLY"
        if (sub18["evidence_label"] == "NOT_MEASURED").all():
            direct_not_measured = True
            direction = "NOT_MEASURED"
            stat_strength_parts.append("GSE272398/KOPN-8: 0.00 RSEM counts across all 6 samples [NOT_MEASURED]")
        else:
            for _, r in sub18.iterrows():
                stat_strength_parts.append(
                    f"GSE272398/{r['perturbation']}(n=2v2): l2fc={r['effect_size']:+.4f}, padj={r['adjusted_p_value']:.4g} [{r['evidence_label']}]"
                )
            if (sub18["evidence_label"] == "RNA_DOWN").any():
                direction = "DOWN_CONCORDANT_2_SGRNAS" if (sub18["evidence_label"] == "RNA_DOWN").all() else "DOWN_1_SGRNA"
                direct_down_sig = True
                n_indep_ball_ds = 1
                context_bonus = 0.10
                if antigen == "MS4A1":
                    secondary_risk_note = "CD20_LOSS_BOTH_SGRNAS"
                    collateral_penalty += 0.05
            elif (sub18["evidence_label"] == "RNA_UP").any():
                direction = "UP"
                direct_up_sig = True
                n_indep_ball_ds = 1
                context_bonus = 0.10
            else:
                direction = "NO_SIGNIFICANT_CHANGE"
                n_indep_ball_ds = 1
                context_bonus = 0.08
        lims.append("Single cell line (KOPN-8) and single KO gene (ZNF217); ZNF217 mRNA persists (+0.31/+0.06 l2fc); #1/#2 vs 1164/833 unstated in GEO.")

    # 2. Existing Phase 14 secondary-antigen / perturbation cohorts (strictly separate from Phase 18!)
    sr_match_map = {
        "NUDT21": "GSE191007_sgNUDT21",
        "ZNF143": "GSE191007_sgZNF143",
        "IKZF1": "GSE225754_shIKZF1",
        "Decitabine": "GSE212591_Decitabine",
        "5-Azacytidine": "GSE212591_Azacitidine",
        "Vorinostat": "GSE34880_Vorinostat",
        "MALT1-MI2": "GSE221273_MALT1",
    }
    if cname in sr_match_map:
        acc, tok = sr_match_map[cname].split("_", 1)
        m = sr[(sr["dataset_accession"] == acc) & (sr["contrast"].str.contains(tok, case=False, na=False))]
        if not m.empty:
            r = m.iloc[0]
            supporting_datasets.append(acc)
            modalities.append("existing_phase7_14_bulk_or_pseudobulk_rna")
            evidence_class = "direct_ball_perturbation_rna_phase7_14"
            n_u = int(r["n_biological_units"])
            ball_context = f"B-ALL_MATCHED_N{n_u}_UNITS"
            n_indep_ball_ds += 1
            context_bonus = max(context_bonus, 0.15 if n_u >= 6 else 0.10)
            col_name = "cd19_rna_lfc" if antigen == "CD19" else f"{antigen}_lfc"
            val = _safe_float(r[col_name]) if col_name in r.index else float("nan")
            fdr_cd19 = _safe_float(r["cd19_bh_fdr"])
            if antigen == "CD33" or not np.isfinite(val):
                direct_not_measured = True
                direction = "NOT_MEASURED" if antigen == "CD33" else "NOT_IN_MATRIX"
                stat_strength_parts.append(f"{acc}/{tok}(n={n_u}): {antigen} absent from Phase 14 secondary-risk table")
            else:
                if antigen == "CD19":
                    stat_strength_parts.append(f"{acc}/{tok}(n={n_u}): CD19 l2fc={val:+.4f}, BH_FDR={fdr_cd19:.4g}")
                    if np.isfinite(fdr_cd19) and fdr_cd19 < 0.05 and val > 0:
                        direct_up_sig = True
                        direction = "UP"
                    elif np.isfinite(fdr_cd19) and fdr_cd19 < 0.05 and val < 0:
                        direct_down_sig = True
                        direction = "DOWN"
                    elif val > 0:
                        direct_pos_trend = True
                        direction = "TREND_UP_NS"
                    else:
                        direction = "TREND_DOWN_NS"
                else:
                    sig_loss = str(r.get("sig_collateral_loss_antigens") or "")
                    chk_flag = str(r.get("checkpoint_induction_flags") or "")
                    stat_strength_parts.append(f"{acc}/{tok}(n={n_u}): {antigen} l2fc={val:+.4f} (per-antigen FDR in Phase 7; loss_flag={sig_loss}; chk={chk_flag})")
                    if antigen in sig_loss.split(";"):
                        direct_down_sig = True
                        direction = "DOWN_COLLATERAL_LOSS"
                        collateral_penalty += 0.15
                        secondary_risk_note = f"SIG_COLLATERAL_LOSS ({r['risk_classification']})"
                    elif antigen == "CD276" and "CD276" in chk_flag:
                        direction = "UP_CHECKPOINT_RISK"
                        collateral_penalty += 0.15
                        secondary_risk_note = "CHECKPOINT_INDUCTION_RISK_CD276"
                    elif val > 0:
                        direct_pos_trend = True
                        direction = "TREND_UP_UNVERIFIED_FDR"
                    else:
                        direction = "TREND_DOWN_UNVERIFIED_FDR"
            if str(r.get("risk_classification")) == "UNACCEPTABLE_COLLATERAL_LOSS":
                secondary_risk_note = "UNACCEPTABLE_COLLATERAL_LOSS_PANEL"
                collateral_penalty = max(collateral_penalty, 0.15)
            elif str(r.get("risk_classification")) == "CHECKPOINT_INDUCTION_RISK":
                secondary_risk_note = "CHECKPOINT_INDUCTION_RISK"
                collateral_penalty = max(collateral_penalty, 0.12)
            lims.append(f"Phase 14 {acc} RNA-only (no post-perturbation protein/surface assay).")

    # 3. Phase 13 six-pillar observational regulator evidence (indirect correlate vs perturbation)
    if ctype == "regulator":
        pr = p13p[p13p["gene_symbol"] == cname]
        if not pr.empty:
            r = pr.iloc[0]
            if not supporting_datasets:
                supporting_datasets.append("Phase13_DepMap_SixPillar")
                modalities.append("observational_correlate_or_depMap")
                evidence_class = "indirect_pathway_or_correlate"
                ball_context = "LYMPHOID_DEPMAP_OBSERVATIONAL_NO_DIRECT_PERT_IN_CACHE"
            stat_strength_parts.append(
                f"Phase13_rank={int(r['phase13_rank'])}, index={_safe_float(r['phase13_index']):.4f} ({r['supporting_evidence']})"
            )
            if str(r.get("contradictory_findings") or "").strip():
                lims.append(str(r["contradictory_findings"])[:220])
            if not np.isfinite(context_bonus) or context_bonus == 0.0:
                context_bonus = 0.05 if antigen == "CD19" else 0.0

    # 4. Phase 13 drug review for untested/excluded BTK & EZH2 drugs
    if ctype == "drug" and not supporting_datasets:
        dr = p13d[p13d["compound_name"].str.upper() == cname.upper()]
        if not dr.empty:
            r = dr.iloc[0]
            cohort = str(r.get("ball_cohort_tested") or "NONE")
            supporting_datasets.append(f"Phase13_DrugAudit({cohort})")
            modalities.append("computational_target_hypothesis_only")
            evidence_class = "computational_hypothesis"
            ball_context = "GSE169152_EXCLUDED_CORRUPTED" if cname == "Ibrutinib" else "UNTESTED_NO_BALL_MATRIX"
            stat_strength_parts.append(f"Phase6_audited_score={_safe_float(r['phase6_audited_score_0_to_1']):.4f}; B-ALL tested={cohort}")
            lims.append(str(r.get("audit_finding_and_contradiction") or "No B-ALL perturbation matrix."))
            context_bonus = 0.0

    # Secondary-antigen trade-off check for Panobinostat on CD19 (remember MS4A1/CD22 UP in KOPN8, CD33 DOWN in SEM!)
    if cname == "Panobinostat" and antigen == "CD19":
        secondary_risk_note = "CD19_UNCHANGED_WHILE_KOPN8_MS4A1_CD22_UP_AND_SEM_CD33_DOWN"
    elif cname == "Dexamethasone" and antigen == "CD19":
        secondary_risk_note = "REH_GCR_CD19_CD22_DROP_N2_VST_CAUTION"
        collateral_penalty = max(collateral_penalty, 0.05)

    return {
        "supporting_datasets": ";".join(dict.fromkeys(supporting_datasets)) or "NONE",
        "evidence_modality": ";".join(dict.fromkeys(modalities)) or "NONE",
        "evidence_class": evidence_class,
        "ball_context_match": ball_context,
        "direction_of_effect": direction,
        "statistical_strength": " | ".join(stat_strength_parts) or "NONE",
        "direct_up_sig": direct_up_sig,
        "direct_down_sig": direct_down_sig,
        "direct_pos_trend": direct_pos_trend,
        "direct_insufficient": direct_insufficient,
        "direct_not_measured": direct_not_measured,
        "n_indep_ball_datasets": n_indep_ball_ds,
        "context_bonus": round(context_bonus, 4),
        "collateral_penalty": round(collateral_penalty, 4),
        "secondary_antigen_escape_note": secondary_risk_note,
        "pair_limitations": " ".join(dict.fromkeys(lims)),
    }


def run_phase19_prioritization(*, settings: AppSettings | None = None) -> dict[str, Any]:
    """Build read-only Phase 19 evidence matrix, ranked candidates, provenance, and Markdown report."""
    cfg = settings or get_settings()
    root = cfg.project_root
    dfs, input_hashes = _load_inputs(root)

    gtex_map = {str(r["gene_symbol"]).upper(): dict(r) for _, r in dfs["phase14_gtex"].iterrows()}
    hpa_map = {str(r["gene_symbol"]).upper(): dict(r) for _, r in dfs["phase5_hpa"].iterrows()}
    p13_map = {str(r["gene_symbol"]).upper(): dict(r) for _, r in dfs["phase13_pillars"].iterrows()}
    vis_map = {str(r["gene_symbol"]).upper(): dict(r) for _, r in dfs["phase15_visibility"].iterrows()}
    mod_map = {str(r["gene_symbol"]).upper(): dict(r) for _, r in dfs["phase15_modality"].iterrows()}
    p13_rank_map = {str(r["gene_symbol"]).upper(): _safe_float(r["phase13_index"]) for _, r in dfs["phase13_pillars"].iterrows()}

    # Baseline surface-protein status per antigen from existing Phase 15 modality matrix
    baseline_surface_status = {
        "CD19": "BASELINE_SUPPORTED_POST_PERT_NOT_MEASURED (MENDELEY_X6KKJP7XYV collapse -2.38 to -2.93 CLR vs flat RNA)",
        "CD22": "BASELINE_PARTIAL_POST_PERT_NOT_MEASURED (GSE302493 AbSeq + PXD016800; absent Mendeley)",
        "MS4A1": "BASELINE_SUPPORTED_POST_PERT_NOT_MEASURED (MENDELEY_X6KKJP7XYV + PXD016800)",
        "CD33": "NOT_MEASURED_IN_PROJECT_PROTEIN_CACHE",
        "CD276": "BASELINE_PARTIAL_POST_PERT_NOT_MEASURED (PXD016800; checkpoint risk)",
    }

    rows: list[dict[str, Any]] = []
    for cand in CANDIDATE_SPECS:
        safety_text, safety_pen, safety_flags = _format_safety_text(cand["target_gene"], gtex_map, hpa_map, p13_map)
        for ag in ANTIGENS:
            ev = _collect_pair_evidence(cand, ag, dfs)
            vis = vis_map.get(ag)
            in_top1k_j = bool(vis.get("gse153670_jurkat_top1000")) if vis is not None else False
            in_top1k_t = bool(vis.get("gse153670_tahoe_top1000")) if vis is not None else False
            j_rank = _safe_float(vis.get("gse153670_jurkat_rank")) if vis is not None else float("nan")
            t_rank = _safe_float(vis.get("gse153670_tahoe_rank")) if vis is not None else float("nan")
            vis_note = (
                f"GSE153670 top_k=1000 jurkat={in_top1k_j}(#{int(j_rank)})/tahoe={in_top1k_t}(#{int(t_rank)})"
                if (np.isfinite(j_rank) and np.isfinite(t_rank))
                else f"{ag} absent from Phase 15 visibility audit"
            )

            ag_safety_note, _, _ = _format_safety_text(ag, gtex_map, hpa_map, p13_map)
            combined_safety = f"Target({cand['target_gene']}): {safety_text} | Antigen({ag}): {ag_safety_note}"

            # Heuristic triage score ONLY (strictly capped <= 0.70 without post-perturbation surface proof!)
            if ev["direct_up_sig"]:
                rna_comp = 0.35
            elif ev["direct_down_sig"]:
                rna_comp = -0.20
            elif ev["direct_pos_trend"]:
                rna_comp = 0.18
            elif ev["evidence_class"] == "indirect_pathway_or_correlate" and ag == "CD19":
                p13_idx = p13_rank_map.get(cand["candidate_name"], float("nan"))
                rna_comp = round(0.18 * p13_idx, 4) if np.isfinite(p13_idx) else 0.0
            else:
                rna_comp = 0.0

            vis_comp = 0.10 if (in_top1k_j and in_top1k_t and ag in {"CD19", "CD22"}) else (0.05 if ag == "MS4A1" else 0.0)
            if ev["evidence_class"] == "computational_hypothesis" or ev["direct_not_measured"]:
                raw_score = float("nan")
                priority_score = float("nan")
            else:
                raw_score = rna_comp + ev["context_bonus"] + vis_comp - safety_pen - ev["collateral_penalty"]
                priority_score = round(float(np.clip(raw_score, 0.0, SCORE_CEILING_NO_SURFACE_PROOF)), 4)

            # Strict confidence category (NEVER HIGH without direct independent B-ALL + protein-level support!)
            has_protein_support = False  # ZERO post-perturbation protein/surface assays exist across Phase 0-18
            if ev["direct_not_measured"] or ev["direct_insufficient"] or ev["evidence_class"] == "computational_hypothesis":
                conf = "INSUFFICIENT_EVIDENCE"
            elif (ev["direct_up_sig"] or ev["direct_down_sig"]) and ev["n_indep_ball_datasets"] >= 1 and not has_protein_support:
                # MODERATE requires >=3 replicates or 2-sgRNA DESeq2 in matched B-ALL
                if ev["context_bonus"] >= 0.10:
                    conf = "MODERATE"
                else:
                    conf = "LOW"
            else:
                conf = "LOW"

            if not has_protein_support:
                assert conf != "HIGH"

            lim_all = (
                f"{ev['pair_limitations']} "
                "RNA-only / baseline-only protein status; ZERO post-perturbation total or surface protein restoration proof. "
                "CellGemma live B-ALL prediction unavailable (0/13 decoders B-ALL-matched)."
            ).strip()

            rows.append({
                "target_antigen": ag,
                "target_antigen_display": ANTIGEN_DISPLAY[ag],
                "candidate_name": cand["candidate_name"],
                "candidate_type": cand["candidate_type"],
                "drug_or_regulator_target_gene": cand["target_gene"],
                "supporting_datasets": ev["supporting_datasets"],
                "evidence_modality": ev["evidence_modality"],
                "evidence_class": ev["evidence_class"],
                "direction_of_effect": ev["direction_of_effect"],
                "statistical_strength": ev["statistical_strength"],
                "b_all_context_match": ev["ball_context_match"],
                "antigen_visibility_top1k": vis_note,
                "protein_surface_evidence_status": baseline_surface_status[ag],
                "post_perturbation_protein_proven": False,
                "post_perturbation_surface_proven": False,
                "normal_tissue_safety_concerns": combined_safety,
                "safety_flags": ";".join(safety_flags) or "none",
                "secondary_antigen_escape_note": ev["secondary_antigen_escape_note"],
                "evidence_limitations": lim_all,
                "rna_component": rna_comp,
                "context_component": ev["context_bonus"],
                "visibility_component": vis_comp,
                "safety_penalty": safety_pen,
                "collateral_penalty": ev["collateral_penalty"],
                "priority_score_0_to_0_70": priority_score,
                "score_ceiling_0_70_enforced": True,
                "confidence_category": conf,
                "clinical_efficacy_claimed": False,
                "therapeutic_recommendation": False,
            })

    mat_df = pd.DataFrame(rows)
    if int(mat_df.duplicated(subset=["target_antigen", "candidate_name"]).sum()) > 0:
        raise ValueError("Duplicate (target_antigen, candidate_name) rows detected.")

    # Ranked view: sort by confidence tier (MODERATE before LOW before INSUFFICIENT_EVIDENCE),
    # favoring UP restoration candidates over DOWN/adverse flags, then descending priority_score
    conf_ord = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "INSUFFICIENT_EVIDENCE": 3}
    dir_ord_fn = lambda d: 0 if str(d).startswith("UP_IN_") else (1 if "TREND_UP" in str(d) else (2 if "NO_SIGNIFICANT" in str(d) else (3 if "DOWN" in str(d) else 4)))
    ranked_df = mat_df.copy()
    ranked_df["_c"] = ranked_df["confidence_category"].map(conf_ord)
    ranked_df["_d"] = ranked_df["direction_of_effect"].map(dir_ord_fn)
    ranked_df["_s"] = ranked_df["priority_score_0_to_0_70"].fillna(-1.0)
    ranked_df = (
        ranked_df.sort_values(["_c", "_d", "_s", "target_antigen", "candidate_name"], ascending=[True, True, False, True, True])
        .drop(columns=["_c", "_d", "_s"])
        .reset_index(drop=True)
    )
    ranked_df.insert(0, "overall_rank", np.arange(1, len(ranked_df) + 1))

    out_dir = cfg.reports_dir / "phase19"
    out_dir.mkdir(parents=True, exist_ok=True)
    mat_csv = out_dir / "candidate_evidence_matrix.csv"
    rank_csv = out_dir / "candidate_rankings.csv"
    prov_json = out_dir / "phase19_provenance.json"
    md_path = out_dir / "phase19_candidate_prioritization.md"

    mat_df.to_csv(mat_csv, index=False)
    ranked_df.to_csv(rank_csv, index=False)

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    conf_counts = {k: int((ranked_df["confidence_category"] == k).sum()) for k in ("HIGH", "MODERATE", "LOW", "INSUFFICIENT_EVIDENCE")}
    prov_payload = {
        "generated_at_utc": now_utc,
        "python_version": platform.python_version(),
        "os": platform.platform(),
        "analysis_mode": "read_only_phase0_18_synthesis",
        "total_candidates_evaluated": len(CANDIDATE_SPECS),
        "target_antigens": list(ANTIGENS),
        "total_matrix_rows": int(len(mat_df)),
        "confidence_counts": conf_counts,
        "score_ceiling_enforced": SCORE_CEILING_NO_SURFACE_PROOF,
        "high_confidence_blocked_reason": "Zero candidates have post-perturbation total-protein and surface-protein restoration support in B-ALL.",
        "cellgemma_live_ball_status": "NOT_ELIGIBLE_FOR_BALL_PREDICTION (0/13 decoders B-ALL-matched)",
        "upstream_inputs": input_hashes,
        "scoring_formula": {
            "description": "priority_score_0_to_0_70 = clip(rna_component + context_component + visibility_component - safety_penalty - collateral_penalty, 0.0, 0.70); NaN for computational_hypothesis or NOT_MEASURED rows.",
            "note": "Heuristic triage score for future experimental prioritization ONLY; NOT a probability of biological restoration or clinical efficacy.",
        },
        "confidence_rules": {
            "HIGH": "Direct independent B-ALL evidence + post-perturbation total & surface protein support (0/95 qualify).",
            "MODERATE": "Direct statistically supported B-ALL RNA perturbation evidence (n>=3 or 2-sgRNA DESeq2), RNA-only (no protein proof).",
            "LOW": "Observational correlate, non-significant/trend RNA, or limited context.",
            "INSUFFICIENT_EVIDENCE": "NOT_MEASURED, n=2 test-sensitive VST-only, excluded corrupted dataset, or pure computational hypothesis.",
        },
    }
    prov_json.write_text(json.dumps(prov_payload, indent=2) + "\n", encoding="utf-8")
    md_path.write_text(_render_phase19_markdown(ranked_df, prov_payload), encoding="utf-8")
    return {
        "matrix_df": mat_df,
        "ranked_df": ranked_df,
        "matrix_csv": str(mat_csv),
        "rankings_csv": str(rank_csv),
        "provenance_json": str(prov_json),
        "report_md": str(md_path),
    }


def _render_phase19_markdown(ranked_df: pd.DataFrame, prov: dict[str, Any]) -> str:
    def _tbl(df: pd.DataFrame) -> str:
        cols = list(df.columns)
        lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join("---" for _ in cols) + " |"]
        for _, r in df.iterrows():
            vals = []
            for c in cols:
                v = r[c]
                vals.append("NaN" if isinstance(v, float) and not np.isfinite(v) else (f"{v:.4f}" if isinstance(v, float) else str(v)))
            lines.append("| " + " | ".join(vals) + " |")
        return "\n".join(lines)

    mod_df = ranked_df[ranked_df["confidence_category"] == "MODERATE"][
        ["overall_rank", "target_antigen_display", "candidate_name", "candidate_type", "supporting_datasets", "evidence_modality", "direction_of_effect", "priority_score_0_to_0_70", "confidence_category", "secondary_antigen_escape_note"]
    ]
    n_mod_total = int(len(mod_df))
    n_mod_up = int(mod_df["direction_of_effect"].astype(str).str.startswith("UP").sum())
    n_mod_down = int(mod_df["direction_of_effect"].astype(str).str.contains("DOWN").sum())
    top_cd19 = ranked_df[ranked_df["target_antigen"] == "CD19"].head(12)[
        ["overall_rank", "candidate_name", "candidate_type", "supporting_datasets", "evidence_class", "direction_of_effect", "priority_score_0_to_0_70", "confidence_category", "safety_flags"]
    ]
    per_ag_summary = []
    for ag in ANTIGENS:
        sub = ranked_df[ranked_df["target_antigen"] == ag]
        per_ag_summary.append({
            "target_antigen": ANTIGEN_DISPLAY[ag],
            "HIGH": int((sub["confidence_category"] == "HIGH").sum()),
            "MODERATE": int((sub["confidence_category"] == "MODERATE").sum()),
            "LOW": int((sub["confidence_category"] == "LOW").sum()),
            "INSUFFICIENT_EVIDENCE": int((sub["confidence_category"] == "INSUFFICIENT_EVIDENCE").sum()),
            "top_candidate_by_score": (
                f"{sub.sort_values('priority_score_0_to_0_70', ascending=False, na_position='last').iloc[0]['candidate_name']}"
                f" ({sub.sort_values('priority_score_0_to_0_70', ascending=False, na_position='last').iloc[0]['direction_of_effect']})"
            ),
        })

    lines = [
        "# Phase 19: Evidence-Weighted CAR-T Antigen Restoration Candidate Prioritization",
        "",
        f"- **Generated UTC:** `{prov['generated_at_utc']}`",
        f"- **Analysis Mode:** Read-only integration of existing Phase 0-18 outputs (`{prov['total_candidates_evaluated']}` candidates x `{len(ANTIGENS)}` target antigens = `{prov['total_matrix_rows']}` evaluated pairs)",
        f"- **Confidence Distribution:** `{json.dumps(prov['confidence_counts'])}`",
        f"- **Score Ceiling Enforced:** `<= {prov['score_ceiling_enforced']:.2f}` (zero post-perturbation surface-protein proof exists)",
        "- **Clinical Efficacy / Therapeutic Recommendation:** **`False`** — future wet-lab validation prioritization only.",
        "",
        "## Executive Summary",
        "",
        f"- **`HIGH` confidence candidates: `0 / {prov['total_matrix_rows']}`.** No candidate has direct, independent B-ALL perturbation evidence paired with post-perturbation total-protein and cell-surface antigen confirmation.",
        f"- **`MODERATE` confidence RNA-only evidence (`{n_mod_total}` pairs: `{n_mod_up}` `RNA_UP` + `{n_mod_down}` `RNA_DOWN`; `MODERATE` measures RNA statistical strength, not restoration direction):**",
        "  - **Potential subtype-specific `RNA_UP` hypotheses (`2` pairs — KOPN-8 microarray only, NOT CD19):** `Panobinostat -> CD22` (`+0.7361` RMA `log2`, `FDR=0.0300`, `priority_score=0.6000`) and `Panobinostat -> CD20/MS4A1` (`+2.7958` RMA `log2`, `FDR=0.00732`, `priority_score=0.5500`). `CD22` edges `CD20/MS4A1` solely because of the `visibility_component` (`0.10` vs `0.05`), not a larger RNA change. Neither raises `CD19`, neither replicates in `SEM` or `REH`, and neither has protein/surface confirmation.",
        "  - **Statistically supported `RNA_DOWN` / adverse-escape signals (`4` pairs — NOT restoration candidates; all scored `0.0000`):** `MALT1-MI2 -> CD22` (`GSE221273`, `n=12` B-ALL lines, `UNACCEPTABLE_COLLATERAL_LOSS`), `Panobinostat -> CD33` (`GSE78234` `SEM` microarray, `-0.6273` RMA `log2`, `FDR=0.0127`), `MALT1-MI2 -> CD20/MS4A1` (`GSE221273`, `n=12` B-ALL lines, `UNACCEPTABLE_COLLATERAL_LOSS`), and `ZNF217 -> CD20/MS4A1` (`GSE272398` `KOPN-8` bulk RNA-seq, both sgRNAs `-2.1212`/`-2.4552` `l2fc`, `padj <= 1.67e-06`).",
        "- **`CD19` specifically:** **Zero (`0 / 19`)** `HIGH` or `MODERATE` restoration candidates exist. Leading `LOW`-confidence triage hypotheses for future experimental testing (ranked by confidence tier first, then direction within tier, then heuristic triage score) include `5-Azacytidine` (`GSE212591`, `n=6`, `CD19 +0.0820`, `BH_FDR=0.6392`, rank `7`, score `0.4300`, non-significant minimal trend), `Decitabine` (`GSE212591`, `n=6`, `CD19 +0.2193`, `BH_FDR=0.2470`, rank `13`, score `0.3100`, **`CD276 +1.30` checkpoint warning**), `NUDT21` (`GSE191007` KO, `n=3`, `CD19 +0.6919`, `BH_FDR=0.2618`, rank `17`, score `0.1100`, **pan-essential toxicity warning**), `PAX5` (Phase 13 #1 observational correlate, rank `38`, score `0.2747`, **no direct B-ALL rescue assay**), and `EBF1` (Phase 13 #2 observational correlate, rank `40`, score `0.2025`, `21/51` GTEx non-lymphoid tissues `>=10 TPM`).",
        "",
        "## Per-Antigen Confidence Overview (Strict Separation)",
        "",
        _tbl(pd.DataFrame(per_ag_summary)),
        "",
        "## All `MODERATE` Confidence Pairs (RNA-Only; Restoration vs Downregulation Separated)",
        "",
        _tbl(mod_df),
        "",
        "## Top `CD19` Hypotheses for Future Experimental Triage (`LOW` / `INSUFFICIENT_EVIDENCE` Only)",
        "",
        _tbl(top_cd19),
        "",
        "## Strict Modality, Safety & Scientific Boundaries",
        "",
        "- **Modalities kept strictly separated:** `microarray_gpl570_rma_log2` (`GSE78234`), `rnaseq_gpl24676_deseq2_vst` (`GSE214319`), `rnaseq_gpl24676_rsem_deseq2` (`GSE272398`), existing Phase 7/14 RNA cohorts (`GSE191007`, `GSE212591`, `GSE221273`, `GSE225754`, `GSE34880`), observational correlates (DepMap), baseline-only surface-protein evidence (`MENDELEY_X6KKJP7XYV` AbSeq, `GSE302493` AbSeq, `PXD016800`), and GTEx/HPA normal-tissue safety tables are never pooled into a single effect size.",
        "- **Critical RNA-vs-surface decoupling:** In paired `MENDELEY_X6KKJP7XYV` B-ALL samples (`n=3` pairs), surface CD19 AbSeq collapses `-2.3822` to `-2.9292` CLR while mRNA stays nearly flat (`+0.0305` to `-0.1293` log1p). Thus RNA increases never prove surface restoration.",
        "- **Safety & missing-data warnings:** `PRDX1`, `SRSF3`, `NUDT21`, `SPPL3`, `CD276`, and `CD81` show broad normal-tissue expression (`GTEx`/`HPA`); `ZNF143`, `NUDT21`, and `SRSF3` carry DepMap pan-essentiality risk; `CD33` is absent from cached GTEx/HPA tables (myeloid lineage risk requires external audit).",
        "- **Untested / excluded hypotheses kept honest:** `Ibrutinib` (`GSE169152` excluded corrupted), `Tirabrutinib`, and `Tazemetostat` remain `INSUFFICIENT_EVIDENCE` with `priority_score_0_to_0_70 = NaN` (never fabricated as zero).",
        "- **CellGemma status:** `0 / 13` decoders match B-ALL; B-ALL eligibility gate remains `NOT_ELIGIBLE_FOR_BALL_PREDICTION`. No training, GPU inference, or raw downloads occurred.",
        "",
        "## Generated Artifacts & Full Matrix",
        "",
        "- `reports/phase19/candidate_rankings.csv` — all `95` ranked `(candidate, target_antigen)` pairs with transparent score components.",
        "- `reports/phase19/candidate_evidence_matrix.csv` — unranked full evidence matrix with dataset provenance, modality tags, protein/surface status, safety notes, and limitations.",
        "- `reports/phase19/phase19_provenance.json` — SHA-256 checksums for all 10 upstream input CSVs, scoring formula, and confidence rubric.",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    res = run_phase19_prioritization()
    rdf = res["ranked_df"]
    print(json.dumps({
        "matrix_rows": len(res["matrix_df"]),
        "confidence_counts": rdf["confidence_category"].value_counts().sort_index().to_dict(),
        "moderate_pairs": rdf[rdf["confidence_category"] == "MODERATE"][
            ["overall_rank", "target_antigen", "candidate_name", "direction_of_effect", "priority_score_0_to_0_70"]
        ].to_dict(orient="records"),
        "report_md": res["report_md"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
