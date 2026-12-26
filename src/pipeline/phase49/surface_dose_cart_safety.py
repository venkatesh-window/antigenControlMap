"""Phase 49 5-tier surface-antigen matrix, dose/time/washout/CAR-T/upload validators & expanded safety panel.

Reuses Phase 37/38 schemas and Phase 48 validators (zero duplication, zero fabricated efficacy).
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from src.pipeline.phase48.surface_and_cart_workflows import (
    analyze_cart_functional_table,
    evaluate_dose_time_washout,
    validate_surface_flow_table,
)

ALL_10_ANTIGENS: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276", "CD79A", "CD72", "CD81", "CD38", "GPNMB")

SYNTHETIC_MARKERS: tuple[str, ...] = (
    "SYNTHETIC",
    "TEST_FIXTURE",
    "MOCK_DATA",
    "DUMMY",
    "FAKE",
)

REQUIRED_CYTOKINE_COLS: tuple[str, ...] = (
    "donor_id", "cell_line", "condition", "effector_type", "et_ratio", "time_h",
    "cytokine", "concentration_pg_ml", "lloq_pg_ml", "bio_replicate",
)

REQUIRED_WASHOUT_COLS: tuple[str, ...] = (
    "cell_line", "drug", "dose_nm", "treatment_h", "washout_h", "bio_replicate",
    "target_antigen", "baseline_mesf", "post_tx_mesf", "post_washout_mesf", "viability_pct",
)


def build_five_tier_antigen_matrix(repo_root: Path, abseq_df: pd.DataFrame) -> pd.DataFrame:
    """Strictly separate A. RNA, B. Total intracellular protein, C. Baseline surface, D. Post-tx surface, E. Durable washout."""
    ccle_p = repo_root / "data" / "processed" / "protein" / "CCLE_PROTEOMICS_2020" / "ccle_total_protein_normalized.parquet"
    pxd_p = repo_root / "data" / "processed" / "protein" / "PXD016800" / "pxd016800_surfaceome_log2.parquet"
    ccle = pd.read_parquet(ccle_p) if ccle_p.exists() else pd.DataFrame()
    pxd = pd.read_parquet(pxd_p) if pxd_p.exists() else pd.DataFrame()
    ab_genes = set(abseq_df[abseq_df["modality_category"] == "C_BASELINE_SURFACE_PROTEIN_ABSEQ"]["gene_symbol"].astype(str).str.upper()) if not abseq_df.empty else set()
    p46_m = pd.read_csv(repo_root / "reports" / "phase46_47" / "phase46_47_seven_category_modality_matrix.csv")

    rows: list[dict[str, Any]] = []
    for ag in ALL_10_ANTIGENS:
        # A. RNA
        rows.append({
            "target_antigen": ag,
            "evidence_category": "A_RNA_EXPRESSION",
            "status": "AVAILABLE_RNA_ONLY",
            "datasets": "GSE78234;GSE26790;GSE297397;GSE234091;GSE77270;GSE138177;GSE73578;GSE222685",
            "counts_as_surface_restoration": False,
            "note": "Strictly unpooled RNA across microarray, normalized counts, raw counts & FPKM.",
        })
        # B. Total intracellular protein (CCLE lysate ONLY — NOT surface!)
        in_ccle = (ag in ccle.index) if not ccle.empty else False
        rows.append({
            "target_antigen": ag,
            "evidence_category": "B_TOTAL_INTRACELLULAR_PROTEIN",
            "status": "BASELINE_LYSATE_ONLY_NOT_SURFACE" if in_ccle else "NOT_IN_LOCAL_TOTAL_PROTEOMICS",
            "datasets": "CCLE_PROTEOMICS_2020" if in_ccle else "NONE",
            "counts_as_surface_restoration": False,
            "note": "Baseline whole-cell lysate only (zero post-drug total-protein assays).",
        })
        # C. Baseline surface protein (PXD016800 + MENDELEY + GSE302493 AbSeq!)
        src_c = []
        if not p46_m.empty and not p46_m[(p46_m["target_antigen"] == ag) & (p46_m["modality_category"] == "4_BASELINE_SURFACE_PROTEIN")].empty:
            src_c.append("PXD016800/MENDELEY")
        elif not pxd.empty and (ag in pxd.index):
            src_c.append("PXD016800")
        if ag in ab_genes:
            src_c.append("GSE302493_ALL_BV_ABSEQ")
        rows.append({
            "target_antigen": ag,
            "evidence_category": "C_BASELINE_SURFACE_PROTEIN",
            "status": "AVAILABLE_BASELINE_SURFACE_ONLY" if src_c else "NOT_MEASURED_LOCALLY",
            "datasets": ";".join(src_c) if src_c else "NONE",
            "counts_as_surface_restoration": False,
            "note": "Untreated/baseline or relapse surface protein ONLY (NOT post-HDACi drug restoration!).",
        })
        # D. Post-treatment surface protein
        rows.append({
            "target_antigen": ag,
            "evidence_category": "D_POST_TREATMENT_SURFACE_PROTEIN",
            "status": "NOT_EXPERIMENTALLY_MEASURED",
            "datasets": "NONE (0 public PRIDE/GEO post-drug B-ALL surface datasets located)",
            "counts_as_surface_restoration": False,
            "note": "AWAITING_REAL_EXPERIMENTAL_DATA (use Phase 37/48/49 MESF flow upload).",
        })
        # E. Durable post-washout surface protein
        rows.append({
            "target_antigen": ag,
            "evidence_category": "E_DURABLE_POST_WASHOUT_SURFACE_PROTEIN",
            "status": "NOT_EXPERIMENTALLY_MEASURED",
            "datasets": "NONE",
            "counts_as_surface_restoration": False,
            "note": "AWAITING_REAL_EXPERIMENTAL_DATA (requires 24-72 h washout MESF flow + viability >=70%).",
        })
    return pd.DataFrame(rows)


def build_real_dose_time_and_templates(repo_root: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Collect ONLY real measured RNA dose/time points + empty experimental templates (zero invented IC50/EC50!)."""
    p46_dr = pd.read_csv(repo_root / "reports" / "phase46_47" / "phase46_47_gse215385_dose_response_rna.csv")
    p48_vor_dr = pd.read_csv(repo_root / "reports" / "phase48" / "phase48_gse34880_vorinostat_reh_dose.csv")
    real_rows: list[dict[str, Any]] = []
    for r in p46_dr.itertuples():
        real_rows.append({
            "dataset_id": "GSE215385", "cell_line": "NALM6", "drug": "Dexamethasone",
            "axis_type": "DOSE_RESPONSE_RNA_ONLY", "dose_or_time_value": float(r.dose_nm), "unit": "nM (24h)",
            "target_gene": r.target_gene, "n_bio_reps": int(r.n_bio_reps),
            "delta_vs_baseline_log2": float(r.delta_vs_veh_log2cpm),
            "surface_protein_measured": False, "viability_measured": False, "ec50_ic50_fit_allowed": False,
        })
    for r in p48_vor_dr.itertuples():
        real_rows.append({
            "dataset_id": "GSE34880", "cell_line": "REH", "drug": "Vorinostat",
            "axis_type": "DOSE_RESPONSE_RNA_ONLY_N1", "dose_or_time_value": float(r.dose_um), "unit": "uM",
            "target_gene": r.target_gene, "n_bio_reps": 1,
            "delta_vs_baseline_log2": float(r.delta_vs_0uM_log2),
            "surface_protein_measured": False, "viability_measured": False, "ec50_ic50_fit_allowed": False,
        })
    # Add GSE73578 primary patient time-response summary (0 -> 6 -> 24 h)
    p46_pat = pd.read_csv(repo_root / "reports" / "phase46_47" / "phase46_47_patient_cohorts_validation.csv")
    for r in p46_pat[(p46_pat["dataset_id"] == "GSE73578") & (p46_pat["target_gene"].isin(["CD19", "CD22", "MS4A1", "CD33"]))].itertuples():
        hr = 6.0 if "6h" in str(r.contrast) else 24.0
        real_rows.append({
            "dataset_id": "GSE73578", "cell_line": "Primary_B_ALL_patients", "drug": "Glucocorticoid",
            "axis_type": "TIME_RESPONSE_PATIENT_RNA_ONLY", "dose_or_time_value": hr, "unit": "hours",
            "target_gene": r.target_gene, "n_bio_reps": int(r.n_group_a),
            "delta_vs_baseline_log2": float(r.effect_size_log2),
            "surface_protein_measured": False, "viability_measured": False, "ec50_ic50_fit_allowed": False,
        })

    templates = pd.DataFrame([
        {"template_id": "T1_ENTINOSTAT_DOSE_WASHOUT", "drug": "Entinostat (MS-275)", "models": "NALM6; KOPN-8; RCH-ACV; SEM", "planned_doses": "0; 50; 150; 500; 1500; 5000 nM (6-point for 4PL EC50/IC50!)", "timepoints_h": "0; 6; 16; 24; 48 h + 24/48/72 h washout", "required_assays": "Calibrated MESF flow (CD22+CD19+MS4A1+CD33+CD276); RT-qPCR; viability/Annexin-V; p21/NOXA stress markers", "status": "TEMPLATE_NO_ESTIMATED_EC50"},
        {"template_id": "T2_ROMIDEPSIN_DOSE_WASHOUT", "drug": "Romidepsin", "models": "NALM6 WT & TP53-KO; RCH-ACV; KOPN-8", "planned_doses": "0; 0.25; 0.5; 1; 2; 5; 10 nM", "timepoints_h": "0; 6; 16; 24 h + 24/48 h washout", "required_assays": "Same multiplex MESF panel + viability + washout durability + WT vs TP53-KO check", "status": "TEMPLATE_NO_ESTIMATED_EC50"},
        {"template_id": "T3_PANOBINOSTAT_DOSE_WASHOUT", "drug": "Panobinostat (LBH589)", "models": "KOPN-8; REH; SEM; NALM6; RS4;11", "planned_doses": "0; 0.5; 1; 2.5; 5; 10; 25 nM", "timepoints_h": "0; 6; 24; 48 h + 24/48/72 h washout", "required_assays": "MS4A1(CD20)+CD22+CD19+CD72+CD33+CD276 MESF flow + viability (watch MLL-r collateral collapse!)", "status": "TEMPLATE_NO_ESTIMATED_EC50"},
        {"template_id": "T4_CART_FUNCTIONAL_COCULTURE", "drug": "Lead washout targets", "models": "Matched WT + KO-NEG + antigen-low clones (>=2 donors)", "planned_doses": "Optimal sub-toxic washout dose from T1-T3", "timepoints_h": "4 h, 24 h, 48 h co-culture; E:T = 0.25:1, 1:1, 4:1", "required_assays": "Single CD19, single CD22, dual CD19/CD22 CAR-T vs UTD vs CAR-T-only + direct-drug-only + cytokines (IFNg/IL2/TNFa)", "status": "TEMPLATE_ZERO_FABRICATED_EFFICACY"},
    ])
    return pd.DataFrame(real_rows), templates


def validate_washout_durability_table(df: pd.DataFrame) -> dict[str, Any]:
    """Validate durable post-washout surface-protein evidence (fail-closed; never discards failed samples!)."""
    missing = [c for c in REQUIRED_WASHOUT_COLS if c not in df.columns]
    if missing or df.empty:
        return {"valid": False, "errors": [f"Missing cols: {missing}" if missing else "Empty washout table."], "qc_rows": pd.DataFrame()}
    out = df.copy()
    statuses, flags = [], []
    for r in out.itertuples():
        fl = []
        ok = True
        if pd.isna(r.baseline_mesf) or pd.isna(r.post_tx_mesf) or pd.isna(r.post_washout_mesf):
            fl.append("MISSING_MESF_NOT_ZERO")
            ok = False
        if pd.isna(r.viability_pct) or float(r.viability_pct) < 70.0:
            fl.append("VIABILITY_BELOW_70_OR_MISSING")
            ok = False
        if float(r.washout_h) < 24.0:
            fl.append("WASHOUT_TOO_SHORT_LT_24H")
            ok = False
        retention = np.nan
        if pd.notna(r.baseline_mesf) and pd.notna(r.post_tx_mesf) and pd.notna(r.post_washout_mesf):
            gain = float(r.post_tx_mesf) - float(r.baseline_mesf)
            if gain > 0:
                retention = round(100.0 * (float(r.post_washout_mesf) - float(r.baseline_mesf)) / gain, 1)
        out.loc[r.Index, "washout_retention_pct"] = retention
        statuses.append("PASS" if ok else "FLAGGED_OR_FAILED_RETAINED")
        flags.append(";".join(fl) if fl else "QC_PASS")
    out["qc_status"] = statuses
    out["qc_flags"] = flags
    return {"valid": all(s == "PASS" for s in statuses), "n_rows": len(out), "n_retained_failed": sum(s != "PASS" for s in statuses), "qc_rows": out}


def validate_cytokine_table(df: pd.DataFrame) -> dict[str, Any]:
    """Validate CAR-T cytokine release CSV (IFN-gamma, IL-2, TNF-alpha) retaining LLOQ/failed rows."""
    missing = [c for c in REQUIRED_CYTOKINE_COLS if c not in df.columns]
    if missing or df.empty:
        return {"valid": False, "errors": [f"Missing cols: {missing}" if missing else "Empty cytokine table."], "qc_rows": pd.DataFrame()}
    out = df.copy()
    flags = []
    ok_all = True
    for r in out.itertuples():
        fl = []
        if pd.isna(r.concentration_pg_ml) or float(r.concentration_pg_ml) < 0:
            fl.append("INVALID_OR_MISSING_CONCENTRATION")
            ok_all = False
        elif pd.notna(r.lloq_pg_ml) and float(r.concentration_pg_ml) < float(r.lloq_pg_ml):
            fl.append("BELOW_LLOQ_RETAINED")
        flags.append(";".join(fl) if fl else "QC_PASS")
    out["qc_flags"] = flags
    return {"valid": ok_all, "n_rows": len(out), "n_donors": int(out["donor_id"].nunique()), "qc_rows": out}


def validate_phase49_real_upload(
    file_bytes: bytes,
    filename: str,
    assay_type: str,
    *,
    target_provenance_class: str = "REAL_EXPERIMENTAL_DATA",
) -> dict[str, Any]:
    """Extend Phase 37-38 upload safety: compute SHA-256, reject malformed/synthetic data in REAL dirs, keep failed rows."""
    sha = hashlib.sha256(file_bytes).hexdigest()
    text_sample = file_bytes[:4096].decode("utf-8", errors="replace").upper()
    if target_provenance_class == "REAL_EXPERIMENTAL_DATA":
        if any(tok in filename.upper() for tok in SYNTHETIC_MARKERS) or any(tok in text_sample for tok in ("SYNTHETIC TEST FIXTURE", "MOCK_DATA", "NOT EXPERIMENTAL DATA")):
            return {
                "valid": False, "rejected_reason": "SYNTHETIC_DATA_REJECTED_IN_REAL_DIR",
                "filename": filename, "sha256": sha, "bytes": len(file_bytes),
                "qc_status": "REJECTED",
            }
    import io
    try:
        sep = "\t" if filename.lower().endswith(".tsv") else ","
        df = pd.read_csv(io.BytesIO(file_bytes), sep=sep)
    except Exception as exc:
        return {"valid": False, "rejected_reason": f"MALFORMED_CSV: {exc}", "filename": filename, "sha256": sha, "qc_status": "REJECTED"}

    if assay_type == "surface_flow":
        res = validate_surface_flow_table(df)
    elif assay_type == "cart_cytotoxicity":
        res = analyze_cart_functional_table(df)
    elif assay_type == "washout_durability":
        res = validate_washout_durability_table(df)
    elif assay_type == "cytokines":
        res = validate_cytokine_table(df)
    else:
        req_min = {"sample_id", "bio_replicate", "cell_line_or_patient", "treatment", "dose", "time_point", "control_group"}
        miss = sorted(req_min - set(df.columns))
        res = {"valid": len(miss) == 0 and not df.empty, "errors": [f"Missing metadata columns: {miss}"] if miss else [], "n_rows": len(df)}

    return {
        "valid": bool(res.get("valid", False)),
        "assay_type": assay_type,
        "filename": filename,
        "sha256": sha,
        "bytes": len(file_bytes),
        "n_rows": len(df),
        "qc_status": "PASS" if res.get("valid") else "QC_FLAGGED_OR_REJECTED_RETAINED",
        "provenance_class": target_provenance_class,
        "details": {k: v for k, v in res.items() if k not in ("qc_rows", "donor_summary", "annotated_rows")},
    }


def build_expanded_phase49_safety_table(repo_root: Path, g138_df: pd.DataFrame) -> pd.DataFrame:
    """Expand Phase 35 safety table across all 10 antigens separating RNA, HPA IHC, CN, collateral drug changes & clinical tox."""
    p35_sum = pd.read_csv(repo_root / "reports" / "phase35" / "phase35_safety_summary.csv").set_index("gene_symbol")
    hpa20 = pd.read_csv(repo_root / "data" / "processed" / "protein" / "HPA_ANTIGEN_PANEL_P5" / "hpa_20gene_expanded_evidence.csv").set_index("gene_symbol")
    p46_s = pd.read_csv(repo_root / "reports" / "phase46_47" / "phase46_47_expanded_safety_panel.csv").set_index("gene_symbol")

    collateral_map = {
        "CD19": "Spared by Entinostat/Romidepsin alone in NALM6; SUPPRESSED by Givinostat PDX (-1.557), ROM+AraC (-0.222), RS4;11_res LBH589/SAHA (n=1), SEM_res SAHA (n=1), & REH-GCR Dex.",
        "CD22": "UP in Entinostat/Romidepsin (NALM6); COLLAPSES under Dex NALM6 (-2.219), RS4;11_res LBH589/SAHA (n=1), & SEM_res SAHA (n=1).",
        "MS4A1": "UP in KOPN-8 Panobinostat (+2.796) & GSE73578 patient GC (+0.926); flat/low in REH/SEM/NALM6/TOM-1.",
        "CD33": "MYELOID PRIORITY RISK! Slightly UP in Entinostat NALM6 (+1.188 low count), ROM+AraC (+0.442), GSE73578 GC 24h (+0.371); DOWN in SEM Panobinostat (-0.627) & MOLT-4 (-0.741).",
        "CD276": "Low/absent B-ALL baseline RNA; broad non-lymphoid expression warning (33/51 GTEx >=10 TPM, 45 High/Med IHC!).",
        "CD79A": "UP in Entinostat NALM6; collapses in RS4;11_res LBH589/SAHA & SEM_res SAHA (n=1).",
        "CD72": "Severely collapses in RS4;11_res LBH589/SAHA (111->9, n=1) & SEM_res SAHA (70->11, n=1).",
        "CD81": "Mild drop in Entinostat NALM6 (4696->3579 norm counts); ubiquitous normal tissue expression (46/51 HPA >=10 nTPM!).",
        "CD38": "Mild rise in Entinostat NALM6 (500->824 norm counts); expressed on NK cells (18.3 nTPM).",
        "GPNMB": "Very low B-ALL RNA; ubiquitous non-lymphoid RNA (36/51 GTEx >=10 TPM; max 316 TPM).",
    }

    rows: list[dict[str, Any]] = []
    for ag in ALL_10_ANTIGENS:
        gtex_nonl = p46_s.loc[ag, "gtex_non_lymphoid_ge_10_tpm"] if ag in p46_s.index else np.nan
        gtex_wb = p35_sum.loc[ag, "gtex_whole_blood_tpm"] if ag in p35_sum.index else np.nan
        hpa_nl = hpa20.loc[ag, "hpa_non_lymphoid_tissues_ge_10ntpm"] if ag in hpa20.index else np.nan
        hpa_b = hpa20.loc[ag, "hpa_b_cell_max_ntpm"] if ag in hpa20.index else np.nan
        hpa_m = hpa20.loc[ag, "hpa_myeloid_dc_max_ntpm"] if ag in hpa20.index else np.nan
        hpa_t = hpa20.loc[ag, "hpa_t_nk_cell_max_ntpm"] if ag in hpa20.index else np.nan
        hpa_ihc = hpa20.loc[ag, "hpa_ihc_non_lymphoid_high_med"] if ag in hpa20.index else np.nan
        if ag == "CD33":
            hpa_m = 213.7  # Phase 35 HPA myeloid DC
            hpa_ihc_note = "Enhanced (Plasma membrane;Cytosol)"
            tier = "HIGH_MYELOID_ON_TARGET_RISK_RNA_UNRESOLVED_CLIN_TOX"
        elif ag == "CD38":
            hpa_t = 18.3
            hpa_ihc_note = "Enhanced (Plasma membrane)"
            tier = "MODERATE_NK_LYMPHOID_EXPRESSION_UNRESOLVED_TOX"
        elif ag == "GPNMB":
            hpa_m = 3.9
            hpa_ihc_note = "MISSING_NOT_REPORTED"
            tier = "HIGH_NON_LYMPHOID_RNA_MISSING_IHC_UNRESOLVED"
        elif ag in ("CD276", "CD81"):
            hpa_ihc_note = f"{int(hpa_ihc)} non-lymphoid High/Med IHC" if pd.notna(hpa_ihc) else "NOT_REPORTED"
            tier = "HIGH_BROAD_NON_LYMPHOID_RISK_UNRESOLVED_TOX"
        elif ag in ("CD22", "CD79A"):
            hpa_ihc_note = f"{int(hpa_ihc)} non-lymphoid High/Med IHC" if pd.notna(hpa_ihc) else "NOT_REPORTED"
            tier = "MODERATE_NON_LYMPHOID_RNA_RESTRICTED_IHC_UNRESOLVED_TOX"
        else:
            hpa_ihc_note = f"{int(hpa_ihc)} non-lymphoid High/Med IHC" if pd.notna(hpa_ihc) else "NOT_REPORTED"
            tier = "RESTRICTED_NON_LYMPHOID_PROFILE_UNRESOLVED_CLIN_TOX"

        rows.append({
            "gene_symbol": ag,
            "priority_note": "MYELOID_SAFETY_PRIORITY" if ag == "CD33" else ("EXPANDED_SAFETY_PRIORITY" if ag in ("CD38", "GPNMB", "CD276") else "B_CELL_LINEAGE_ANTIGEN"),
            "gtex_non_lymphoid_ge10_tpm_of_51": gtex_nonl,
            "gtex_whole_blood_tpm": gtex_wb,
            "hpa_non_lymphoid_ge10_ntpm_of_51": hpa_nl,
            "hpa_b_cell_max_ntpm": hpa_b,
            "hpa_t_nk_max_ntpm": hpa_t,
            "hpa_myeloid_dc_max_ntpm": hpa_m,
            "hpa_ihc_protein_note": hpa_ihc_note,
            "depmap_b_all_median_abs_cn": 2.0 if ag in ("CD19", "CD22", "MS4A1", "CD33", "CD276", "CD38", "GPNMB") else np.nan,
            "hdaci_collateral_summary": collateral_map[ag],
            "safety_tier": tier,
            "surface_protein_tox_proven": False,
            "clinical_toxicity_proven": False,
            "modality_separation_note": "Normal-tissue RNA (GTEx/HPA), HPA IHC protein, DepMap CN, and actual clinical toxicity are strictly separated; missing != safe.",
        })
    return pd.DataFrame(rows)
