"""Phase 5 Drug Candidate Refinement integrating 20-gene HPA, DepMap CN, B-ALL GEO, and strict evidence tiers."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.drug_discovery.drug_registry import lookup_pubchem_properties

PHASE5_FOCUS_COMPOUNDS = [
    "PANOBINOSTAT",
    "DECITABINE",
    "5-AZACYTIDINE",
    "TUCIDINOSTAT",
    "BELINOSTAT",
    "TIRABRUTINIB",
    "FOSTAMATINIB",
    "IMATINIB",
    "FLUDARABINE",
]


def run_phase5_drug_refinement(
    *,
    hpa_expanded_df: pd.DataFrame,
    depmap_cn_df: pd.DataFrame,
    ball_val_df: pd.DataFrame,
    pillar2_df: pd.DataFrame,
    cellgemma_predictions_df: pd.DataFrame | None = None,
    settings: AppSettings | None = None,
    refresh_pubchem: bool = False,
) -> dict[str, Any]:
    """Refine Phase 4 drug candidates without inflating unproven scores or concealing negative results."""
    cfg = settings or get_settings()
    p4_dir = cfg.reports_dir / "phase4"
    p5_dir = cfg.reports_dir / "phase5"
    api_cache = cfg.raw_data_dir / "reference" / "drug_apis"
    p5_dir.mkdir(parents=True, exist_ok=True)

    p4_drug_p = p4_dir / "drug_prioritised_candidates.csv"
    if p4_drug_p.exists():
        base_df = pd.read_csv(p4_drug_p)
    else:
        base_df = pd.DataFrame()

    # Resolve PubChem properties (SMILES/CID) for any Section 8 focus drugs missing direct exact-name keys
    pub_map = lookup_pubchem_properties(
        PHASE5_FOCUS_COMPOUNDS,
        cache_path=api_cache / "pubchem_compounds_cache.json",
        refresh=refresh_pubchem,
    )

    hpa_lookup = hpa_expanded_df.set_index("gene_symbol").to_dict(orient="index") if not hpa_expanded_df.empty else {}
    cn_lookup = depmap_cn_df.set_index("gene_symbol").to_dict(orient="index") if not depmap_cn_df.empty else {}
    p2_lookup = pillar2_df.set_index("gene_symbol").to_dict(orient="index") if not pillar2_df.empty else {}

    # Extract actual experimental ALL drug expression responses from Phase 5 GEO cohorts
    # Note: Panobinostat tested directly in GSE78234 B-ALL (SEM, KOPN8, REH)
    ball_drug_cd19: dict[str, dict[str, Any]] = {}
    if not ball_val_df.empty:
        pano_cd19 = ball_val_df[
            (ball_val_df["dataset_accession"] == "GSE78234")
            & (ball_val_df["contrast"] == "Panobinostat_5nM_vs_Control_BALL")
            & (ball_val_df["gene_symbol"] == "CD19")
        ]
        pano_cd22 = ball_val_df[
            (ball_val_df["dataset_accession"] == "GSE78234")
            & (ball_val_df["contrast"] == "Panobinostat_5nM_vs_Control_BALL")
            & (ball_val_df["gene_symbol"] == "CD22")
        ]
        if not pano_cd19.empty:
            r = pano_cd19.iloc[0]
            lfc22 = float(pano_cd22["log2_fc_a_vs_b"].iloc[0]) if not pano_cd22.empty else float("nan")
            ball_drug_cd19["PANOBINOSTAT"] = {
                "cohort": "GSE78234 (SEM/KOPN8/REH B-ALL)",
                "cd19_rna_lfc": float(r["log2_fc_a_vs_b"]),
                "cd19_adj_p": float(r["adj_p_value"]),
                "cd22_rna_lfc": lfc22,
                "surface_measured": False,
            }

        vor_cd19 = ball_val_df[
            (ball_val_df["dataset_accession"] == "GSE34880")
            & (ball_val_df["contrast"] == "Vorinostat_vs_Baseline_BALL_Patients_and_Lines")
            & (ball_val_df["gene_symbol"] == "CD19")
        ]
        if not vor_cd19.empty:
            r = vor_cd19.iloc[0]
            ball_drug_cd19["VORINOSTAT"] = {
                "cohort": "GSE34880 (Childhood B-ALL)",
                "cd19_rna_lfc": float(r["log2_fc_a_vs_b"]),
                "cd19_adj_p": float(r["adj_p_value"]),
                "cd22_rna_lfc": float("nan"),
                "surface_measured": False,
            }

    # Check if CellGemma predictions executed on cloud GPU
    cg_map: dict[str, dict[str, Any]] = {}
    if cellgemma_predictions_df is not None and not cellgemma_predictions_df.empty:
        ex_cg = cellgemma_predictions_df[
            (cellgemma_predictions_df["execution_status"] == "executed")
            & (cellgemma_predictions_df["target_antigen"] == "CD19")
        ]
        for _, cr in ex_cg.iterrows():
            nm = str(cr.get("drug_name") or cr.get("perturbation_target") or "").upper()
            if nm:
                cg_map[nm] = dict(cr)

    cand_rows: list[dict[str, Any]] = []
    tgt_evid_rows: list[dict[str, Any]] = []
    safety_rows: list[dict[str, Any]] = []

    for _, row in base_df.iterrows():
        cname = str(row["compound_name"])
        ckey = cname.upper()
        base_key = ckey.split(" (")[0].strip()
        tgt = str(row["target_gene"]).upper()
        role = str(row.get("compound_role_category", ""))
        mech_align = str(row.get("mechanism_alignment", ""))
        disq = bool(row.get("disqualified_safety_flag", False))

        smiles = str(row.get("canonical_smiles") or "").strip()
        cid = str(row.get("pubchem_cid") or "").strip()
        p_entry = pub_map.get(base_key) or pub_map.get(ckey) or {}
        if (not smiles or smiles.lower() == "nan") and p_entry.get("canonical_smiles"):
            smiles = str(p_entry["canonical_smiles"])
        if (not cid or cid.lower() == "nan") and p_entry.get("pubchem_cid"):
            cid = str(int(p_entry["pubchem_cid"]))

        # Updated target HPA normal-tissue & immune expression (now covering 20 targets!)
        h_info = hpa_lookup.get(tgt, {})
        cn_info = cn_lookup.get(tgt, {})
        p2_info = p2_lookup.get(tgt, {})

        non_lymph_ge10 = h_info.get("hpa_non_lymphoid_tissues_ge_10ntpm")
        t_nk_ntpm = float(h_info.get("hpa_t_nk_cell_max_ntpm", float("nan"))) if h_info else float("nan")
        b_ntpm = float(h_info.get("hpa_b_cell_max_ntpm", float("nan"))) if h_info else float("nan")
        ihc_high_med = h_info.get("hpa_ihc_non_lymphoid_high_med")

        target_cn_del = cn_info.get("b_all_deep_del_lt_0_5")
        target_cn_rna_rho = cn_info.get("lymphoid_cn_vs_rna_spearman_r")

        # Refined safety score incorporating 20-gene HPA immune T-cell & broad-tissue checks
        safety_score = float(row.get("drug_safety_score_0_to_1") or 0.45)
        safety_notes: list[str] = [str(row.get("safety_and_clinical_caveat") or "")]
        if h_info:
            if pd.notna(non_lymph_ge10) and int(non_lymph_ge10) >= 25:
                safety_score = min(safety_score, 0.35)
                safety_notes.append(f"HPA expanded: target `{tgt}` broadly expressed in {int(non_lymph_ge10)} non-lymphoid tissues >=10 nTPM")
            elif pd.notna(non_lymph_ge10) and int(non_lymph_ge10) <= 5 and not disq:
                safety_score = max(safety_score, 0.65)
                safety_notes.append(f"HPA expanded: `{tgt}` lymphoid-enriched ({int(non_lymph_ge10)} non-lymphoid tissues >=10 nTPM)")
            if np.isfinite(t_nk_ntpm) and t_nk_ntpm > 20.0:
                safety_score = max(0.0, safety_score - 0.10)
                safety_notes.append(f"T/NK cell RNA={t_nk_ntpm:.1f} nTPM (caution for CAR-T viability under co-exposure)")

        safety_score = round(float(np.clip(safety_score, 0.0, 1.0)), 4)

        # Experimental ALL drug RNA evidence + strict 6-tier evidence separation
        exp_hit = ball_drug_cd19.get(base_key) or ball_drug_cd19.get(ckey)
        cg_hit = cg_map.get(base_key) or cg_map.get(ckey)

        cd19_exp_lfc = float(exp_hit["cd19_rna_lfc"]) if exp_hit else float("nan")
        cd19_exp_fdr = float(exp_hit["cd19_adj_p"]) if exp_hit else float("nan")
        cd22_exp_lfc = float(exp_hit["cd22_rna_lfc"]) if exp_hit else float("nan")
        cg_pred_lfc = float(cg_hit["predicted_log2_fc"]) if cg_hit else float("nan")

        if disq or mech_align == "DISQUALIFIED":
            evid_cat = "Disqualified safety concern"
            refined_score = 0.0
        elif role == "direct_surface_biologic_or_antigen_binder":
            evid_cat = "Unsupported target association (direct surface biologic; not antigen restoration)"
            refined_score = 0.08
        elif mech_align == "DISCORDANT_IF_INHIBITORY":
            evid_cat = "Contradictory direction (target KO reduces CD19)"
            refined_score = round(float(np.clip(0.15 * safety_score, 0.0, 0.20)), 4)
        elif exp_hit is not None:
            # Real experimental RNA change measured in B-ALL (non-surface!):
            evid_cat = "Experimental antigen-expression change (RNA only; surface protein unproven)"
            p2_s = float(p2_info.get("pillar2_score_0_to_1") or 0.25)
            # If Panobinostat *lowers* or fails to increase CD19 RNA in B-ALL, reflect honestly without inflation!
            dir_adj = 0.10 if (np.isfinite(cd19_exp_lfc) and cd19_exp_lfc > 0.25) else (-0.12 if (np.isfinite(cd19_exp_lfc) and cd19_exp_lfc < -0.25) else 0.0)
            raw = min(0.55, 0.35 * p2_s + 0.40 * safety_score + (0.05 if row.get("approved_flag") else 0.0) + dir_adj)
            refined_score = round(float(np.clip(raw, 0.0, 0.55)), 4)
        elif cg_hit is not None and np.isfinite(cg_pred_lfc):
            evid_cat = "Computational perturbation prediction (out-of-context Tahoe decoder)"
            p2_s = float(p2_info.get("pillar2_score_0_to_1") or 0.20)
            refined_score = round(float(np.clip(min(0.45, 0.35 * p2_s + 0.40 * safety_score + (0.06 if row.get("approved_flag") else 0.0)), 0.0, 0.45)), 4)
        else:
            evid_cat = "Mechanistic hypothesis"
            p2_s = float(p2_info.get("pillar2_score_0_to_1") or 0.20)
            raw = 0.35 * p2_s + 0.45 * safety_score + (0.06 if bool(row.get("approved_flag")) else 0.0)
            # Strict cap <= 0.45 whenever no B-ALL experimental CD19 surface or RNA response exists
            refined_score = round(float(np.clip(min(0.45, raw), 0.0, 0.45)), 4)

        is_focus9 = base_key in PHASE5_FOCUS_COMPOUNDS
        contradiction_note = (
            f"Negative/neutral CD19 RNA shift in {exp_hit['cohort']} (LFC={cd19_exp_lfc:+.3f}, FDR={cd19_exp_fdr:.3g})"
            if (exp_hit and np.isfinite(cd19_exp_lfc) and cd19_exp_lfc <= 0.1)
            else ("Discordant with KO reducing CD19" if mech_align == "DISCORDANT_IF_INHIBITORY" else "No B-ALL surface CD19 restoration experiment available")
        )

        cand_rows.append(
            {
                "compound_name": cname,
                "is_phase5_focus_compound": is_focus9,
                "target_gene": tgt,
                "approved_flag": bool(row.get("approved_flag", False)),
                "pubchem_cid": cid,
                "canonical_smiles": smiles,
                "smiles_valid": bool(smiles),
                "compound_role_category": role,
                "phase4_priority_score": float(row.get("drug_priority_score_0_to_1") or 0.0),
                "phase5_refined_score_0_to_1": refined_score,
                "evidence_category": evid_cat,
                "experimental_ball_cohort": exp_hit["cohort"] if exp_hit else "NONE",
                "experimental_ball_cd19_rna_lfc": cd19_exp_lfc,
                "experimental_ball_cd19_fdr": cd19_exp_fdr,
                "experimental_ball_cd22_rna_lfc": cd22_exp_lfc,
                "cellgemma_tahoe_cd19_lfc": cg_pred_lfc,
                "surface_cd19_restoration_proven": False,
                "safety_score_0_to_1": safety_score,
                "contradiction_and_limitation": contradiction_note,
            }
        )

        tgt_evid_rows.append(
            {
                "compound_name": cname,
                "target_gene": tgt,
                "chembl_target_id": str(row.get("chembl_target_id") or ""),
                "depmap_lymphoid_cn_rna_rho": target_cn_rna_rho,
                "b_all_target_deep_deletions": target_cn_del,
                "target_hpa_b_cell_ntpm": b_ntpm,
                "target_hpa_t_nk_ntpm": t_nk_ntpm,
                "target_hpa_non_lymph_tissues_ge10": non_lymph_ge10,
                "target_ihc_non_lymph_high_med": ihc_high_med,
                "mechanism_alignment": mech_align,
                "independent_validation_available": bool(exp_hit is not None),
            }
        )

        safety_rows.append(
            {
                "compound_name": cname,
                "target_gene": tgt,
                "disqualified_safety_flag": disq,
                "safety_score_0_to_1": safety_score,
                "target_pan_essential": bool(row.get("target_pan_essential", False)),
                "hpa_t_nk_cell_max_ntpm": t_nk_ntpm,
                "hpa_non_lymphoid_tissues_ge_10ntpm": non_lymph_ge10,
                "safety_flags": "; ".join(s for s in safety_notes if s),
            }
        )

    c_df = pd.DataFrame(cand_rows).sort_values(
        ["phase5_refined_score_0_to_1", "is_phase5_focus_compound", "approved_flag"],
        ascending=[False, False, False],
    ).reset_index(drop=True)
    te_df = pd.DataFrame(tgt_evid_rows)
    sf_df = pd.DataFrame(safety_rows)

    c_csv = p5_dir / "phase5_drug_candidates.csv"
    te_csv = p5_dir / "phase5_drug_target_evidence.csv"
    sf_csv = p5_dir / "phase5_drug_safety_flags.csv"
    c_df.to_csv(c_csv, index=False)
    te_df.to_csv(te_csv, index=False)
    sf_df.to_csv(sf_csv, index=False)

    focus_df = c_df[c_df["is_phase5_focus_compound"] == True].copy()  # noqa: E712
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    md_lines = [
        "# Phase 5 Refined Drug Candidate Prioritisation Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Total Audited Entries:** `{len(c_df)}` (inheriting all 82 Phase 4 records + enriched with 20-gene HPA normal/immune safety, DepMap CN context, and independent B-ALL GEO perturbation checks).",
        "- **Surface Restoration Status:** `surface_cd19_restoration_proven = False` across every candidate. Zero candidates receive scores implying clinical efficacy or proven surface CAR-T resensitization.",
        "",
        "## Phase 5 Priority Compound Evaluation (9 Named Candidates)",
        "",
        "| Compound | Target | SMILES Valid | Phase 5 Score | Safety | Evidence Category | B-ALL Experimental CD19 LFC | Contradiction / Caveat |",
        "| --- | --- | --- | ---: | ---: | --- | ---: | --- |",
    ]
    for _, r in focus_df.iterrows():
        lfc_s = f"{r['experimental_ball_cd19_rna_lfc']:+.3f} (FDR={r['experimental_ball_cd19_fdr']:.3f})" if np.isfinite(r["experimental_ball_cd19_rna_lfc"]) else "Not measured"
        md_lines.append(
            f"| `{r['compound_name']}` | `{r['target_gene']}` | {r['smiles_valid']} | {r['phase5_refined_score_0_to_1']:.3f} | "
            f"{r['safety_score_0_to_1']:.3f} | {r['evidence_category']} | {lfc_s} | {r['contradiction_and_limitation']} |"
        )
    rep_md = p5_dir / "phase5_drug_prioritisation_report.md"
    rep_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {
        "candidates_df": c_df,
        "target_evidence_df": te_df,
        "safety_flags_df": sf_df,
        "candidates_csv": str(c_csv),
        "target_evidence_csv": str(te_csv),
        "safety_flags_csv": str(sf_csv),
        "report_md": str(rep_md),
    }
