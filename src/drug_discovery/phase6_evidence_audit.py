"""Phase 6 strict 7-tier drug evidence audit integrating GSE212591 (Decitabine/Azacitidine) & Panobinostat audit."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings

EVIDENCE_HIERARCHY_ORDER = [
    "Direct experimental CD19 surface restoration",
    "Direct experimental total-protein restoration",
    "Experimental CD19 RNA increase",
    "Computational perturbation prediction",
    "Mechanistic hypothesis",
    "Unsupported target association",
    "Disqualified safety concern",
]

TIER_RANK_MAP = {label: i + 1 for i, label in enumerate(EVIDENCE_HIERARCHY_ORDER)}


def run_phase6_drug_evidence_audit(
    *,
    expanded_ball_df: pd.DataFrame,
    cellgemma_predictions_df: pd.DataFrame | None = None,
    settings: AppSettings | None = None,
    gse169152_rejected: bool = True,
    output_csv: Path | None = None,
) -> dict[str, Any]:
    """Audit all candidates against the 7-tier evidence hierarchy, preserving negative/non-significant findings."""
    cfg = settings or get_settings()
    p5_cand_p = cfg.reports_dir / "phase5" / "phase5_drug_candidates.csv"
    out_csv = Path(output_csv) if output_csv is not None else (cfg.reports_dir / "phase6" / "phase6_drug_evidence_audit.csv")
    out_csv.parent.mkdir(parents=True, exist_ok=True)

    if p5_cand_p.exists():
        base_df = pd.read_csv(p5_cand_p)
    else:
        base_df = pd.DataFrame()

    # Map newly processed B-ALL drug contrasts (strictly checking CD19 specifically!)
    exp_drug_map: dict[str, dict[str, Any]] = {}
    if expanded_ball_df is not None and not expanded_ball_df.empty:
        fdr_col = "sample_level_adj_p_value" if "sample_level_adj_p_value" in expanded_ball_df.columns else "adj_p_value"
        specs = [
            ("PANOBINOSTAT", "GSE78234", ("Panobinostat_5nM_vs_Control_BALL", "Phase7_Panobinostat_LinePseudobulk_BALL"), "GSE78234 (SEM/KOPN8/REH B-ALL)"),
            ("VORINOSTAT", "GSE34880", ("Vorinostat_vs_Baseline_BALL_Patients_and_Lines", "Phase7_Vorinostat_PrimaryPatient_Only_BALL"), "GSE34880 (Childhood B-ALL)"),
            ("DECITABINE", "GSE212591", ("Decitabine_72h_vs_Control_KMT2A_ALL", "Phase7_Decitabine_LinePseudobulk_KMT2A_ALL"), "GSE212591 (6 KMT2A-r ALL lines)"),
            ("5-AZACYTIDINE", "GSE212591", ("Azacitidine_72h_vs_Control_KMT2A_ALL", "Phase7_Azacitidine_LinePseudobulk_KMT2A_ALL"), "GSE212591 (6 KMT2A-r ALL lines)"),
        ]
        for key, acc, cnames, clabel in specs:
            sub = expanded_ball_df[
                (expanded_ball_df["dataset_accession"] == acc)
                & (expanded_ball_df["contrast"].isin(cnames))
            ]
            r19 = sub[sub["gene_symbol"] == "CD19"]
            if not r19.empty:
                x19 = r19.iloc[0]
                sec_notes = []
                for sec in ("CD22", "MS4A1", "CD79A", "CD72", "CD276"):
                    rs = sub[sub["gene_symbol"] == sec]
                    if not rs.empty:
                        sec_notes.append(f"{sec}:LFC={rs['log2_fc_a_vs_b'].iloc[0]:+.3f}(FDR={rs[fdr_col].iloc[0]:.3f})")
                exp_drug_map[key] = {
                    "cohort": clabel,
                    "cd19_rna_lfc": float(x19["log2_fc_a_vs_b"]),
                    "cd19_p": float(x19.get("sample_level_p_value", x19.get("welch_p_value", float("nan")))),
                    "cd19_fdr": float(x19.get(fdr_col, float("nan"))),
                    "secondary_summary": "; ".join(sec_notes),
                    "surface_measured": False,
                    "total_protein_measured": False,
                }

    cg_cd19_map: dict[str, float] = {}
    if cellgemma_predictions_df is not None and not cellgemma_predictions_df.empty:
        ex = cellgemma_predictions_df[
            (cellgemma_predictions_df["execution_status"] == "executed")
            & (cellgemma_predictions_df["target_antigen"] == "CD19")
        ]
        for _, cr in ex.iterrows():
            nm = str(cr.get("drug_name") or cr.get("perturbation_target") or "").strip().upper()
            val = pd.to_numeric(cr.get("predicted_log2_fc"), errors="coerce")
            if nm and np.isfinite(val):
                cg_cd19_map[nm] = float(val)

    audit_rows: list[dict[str, Any]] = []
    for _, r in base_df.iterrows():
        cname = str(r["compound_name"])
        ckey = cname.strip().upper()
        base_key = ckey.split(" (")[0].strip()
        tgt = str(r.get("target_gene", "")).upper()
        role = str(r.get("compound_role_category", ""))
        p5_cat = str(r.get("evidence_category", ""))
        p5_score = float(r.get("phase5_refined_score_0_to_1", 0.0))
        safety = float(r.get("safety_score_0_to_1", 0.45))

        # Fix Phase 5 literal "nan" SMILES leakage cleanly
        raw_sm = str(r.get("canonical_smiles") or "").strip()
        clean_sm = "" if raw_sm.lower() in {"nan", "none", ""} else raw_sm
        smiles_valid = bool(clean_sm)

        raw_cid = str(r.get("pubchem_cid") or "").strip()
        clean_cid = "" if raw_cid.lower() in {"nan", "none", ""} else raw_cid

        exp = exp_drug_map.get(base_key) or exp_drug_map.get(ckey)
        cg_pred = cg_cd19_map.get(base_key) or cg_cd19_map.get(ckey)

        cd19_lfc = float(exp["cd19_rna_lfc"]) if exp else float("nan")
        cd19_fdr = float(exp["cd19_fdr"]) if exp else float("nan")
        cd19_sig_up = bool(exp and np.isfinite(cd19_lfc) and np.isfinite(cd19_fdr) and cd19_lfc > 0.25 and cd19_fdr < 0.05)

        disq = ("disqualified" in p5_cat.lower()) or ("toxicant" in role.lower())
        is_direct_biologic = role == "direct_surface_biologic_or_antigen_binder"
        is_discordant_ko = "contradictory" in p5_cat.lower()

        if disq:
            tier_label = "Disqualified safety concern"
            p6_score = 0.0
        elif is_direct_biologic or is_discordant_ko:
            tier_label = "Unsupported target association"
            p6_score = round(float(min(0.15, p5_score)), 4)
        elif exp is not None and exp.get("surface_measured") and cd19_sig_up:
            tier_label = "Direct experimental CD19 surface restoration"
            p6_score = round(float(min(0.85, max(p5_score, 0.65))), 4)
        elif exp is not None and exp.get("total_protein_measured") and cd19_sig_up:
            tier_label = "Direct experimental total-protein restoration"
            p6_score = round(float(min(0.75, max(p5_score, 0.55))), 4)
        elif cd19_sig_up:
            # Strict rule: positive significant CD19 RNA increase only (never non-significant or other antigen!)
            tier_label = "Experimental CD19 RNA increase"
            p6_score = round(float(min(0.55, max(p5_score, 0.42))), 4)
        elif cg_pred is not None and np.isfinite(cg_pred):
            tier_label = "Computational perturbation prediction"
            p6_score = round(float(min(0.42, p5_score)), 4)
        else:
            tier_label = "Mechanistic hypothesis"
            if exp is not None:
                # Explicitly penalize negative or non-significant B-ALL CD19 RNA evidence vs unverified hypotheses
                neg_pen = -0.06 if (np.isfinite(cd19_lfc) and cd19_lfc < -0.05) else 0.0
                p6_score = round(float(np.clip(min(0.42, p5_score + neg_pen), 0.0, 0.42)), 4)
            else:
                p6_score = round(float(min(0.42, p5_score)), 4)

        if exp is not None:
            if not cd19_sig_up:
                audit_finding = (
                    f"AUDITED NON-SIGNIFICANT/NEGATIVE CD19 RNA IN {exp['cohort']}: "
                    f"CD19 LFC={cd19_lfc:+.3f}, FDR={cd19_fdr:.4f} (does NOT qualify for Experimental CD19 RNA increase; "
                    f"secondary: {exp['secondary_summary']})"
                )
            else:
                audit_finding = (
                    f"SIGNIFICANT CD19 RNA INCREASE ONLY IN {exp['cohort']} (LFC={cd19_lfc:+.3f}, FDR={cd19_fdr:.4f}; "
                    f"surface restoration UNPROVEN; secondary: {exp['secondary_summary']})"
                )
        elif tgt == "BTK" and gse169152_rejected:
            audit_finding = "BTK hypothesis unverified experimentally: GSE169152 Ibrutinib B-ALL matrix excluded due to 98.8% corrupted decimals; no surface assay."
        elif disq:
            audit_finding = "Disqualified toxicant/hazard."
        else:
            audit_finding = "No experimental B-ALL CD19 drug perturbation or surface assay available."

        audit_rows.append(
            {
                "compound_name": cname,
                "is_focus_compound": bool(r.get("is_phase5_focus_compound", False)),
                "target_gene": tgt,
                "approved_flag": bool(r.get("approved_flag", False)),
                "pubchem_cid": clean_cid,
                "canonical_smiles": clean_sm,
                "smiles_valid": smiles_valid,
                "phase5_category": p5_cat,
                "phase6_evidence_tier_rank": TIER_RANK_MAP[tier_label],
                "phase6_evidence_tier": tier_label,
                "phase5_score_0_to_1": round(p5_score, 4),
                "phase6_audited_score_0_to_1": p6_score,
                "safety_score_0_to_1": safety,
                "ball_cohort_tested": exp["cohort"] if exp else "NONE",
                "ball_cd19_rna_lfc": cd19_lfc,
                "ball_cd19_fdr": cd19_fdr,
                "ball_cd19_significant_increase": cd19_sig_up,
                "cellgemma_cd19_predicted_lfc": cg_pred if cg_pred is not None else float("nan"),
                "surface_cd19_restoration_proven": False,
                "audit_finding_and_contradiction": audit_finding,
            }
        )

    adf = pd.DataFrame(audit_rows).sort_values(
        ["phase6_evidence_tier_rank", "phase6_audited_score_0_to_1", "is_focus_compound"],
        ascending=[True, False, False],
    ).reset_index(drop=True)
    adf.to_csv(out_csv, index=False)
    return {"audit_df": adf, "audit_csv": str(out_csv)}
