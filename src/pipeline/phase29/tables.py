"""Strictly separated evidence tables for Phase 29 (RNA, Protein, CellGemma QC, ChEMBL, Safety)."""

from __future__ import annotations

import json
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from src.pipeline.phase29.harmonize import (
    UNRESOLVED_COMPOUNDS,
    harmonize_cell_line,
    harmonize_compound_name,
    harmonize_gene_symbol,
)
from src.pipeline.phase29.inventory import (
    ALL_10_ANTIGENS,
    CORE_5_ANTIGENS,
    EXPECTED_MODEL_ID,
    EXPECTED_REVISION,
    POST_TREATMENT_NOT_MEASURED,
    PRIORITY_REGULATORS,
)


def _fmt(val: Any) -> Any:
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return ""
    return val


def build_rna_evidence_table(
    *,
    p27_deseq2_df: pd.DataFrame,
    p18_ext_df: pd.DataFrame,
    p27_cropseq_5ag_df: pd.DataFrame,
    p27_cropseq_17_df: pd.DataFrame,
    p27_drug_rna_sep_df: pd.DataFrame,
    gse153697_df: pd.DataFrame,
    gse176418_df: pd.DataFrame,
    ikaros_df: pd.DataFrame,
) -> list[dict[str, Any]]:
    """Build strictly modality-separated RNA evidence without double-counting GSE214319."""
    rows: list[dict[str, Any]] = []

    # 1. Phase 27 GSE214319 PyDESeq2 raw counts — PRIMARY for GSE214319
    for r in p27_deseq2_df.itertuples():
        cl = harmonize_cell_line(str(r.cell_line))
        g, _ = harmonize_gene_symbol(str(r.target_antigen))
        rows.append(
            {
                "dataset_id": "GSE214319",
                "source_phase": "phase27",
                "is_primary_for_dataset": True,
                "modality_platform": str(r.modality),
                "measurement_class": "RNA_BULK_RAW_COUNTS_DESEQ2",
                "perturbation": "Dexamethasone_48h_vs_Vehicle",
                "perturbation_type": "drug_treatment",
                "compound_or_target_norm": "DEXAMETHASONE",
                "cell_line_raw": str(r.cell_line),
                "canonical_cell_line": cl["canonical_cell_line"],
                "assay_context": f"{cl['canonical_cell_line']}_BULK_RNASEQ",
                "is_b_all": bool(cl["is_b_all"]),
                "target_gene": g,
                "effect_size": _fmt(r.log2FoldChange),
                "effect_unit": "deseq2_log2fc",
                "adjusted_p_value": _fmt(r.padj),
                "n_treated": int(r.n_treated),
                "n_control": int(r.n_control),
                "n_biological_replicates_per_arm": min(int(r.n_treated), int(r.n_control)),
                "evidence_label": str(r.evidence_label),
                "surface_protein_status": "NOT_MEASURED",
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "uncertainty_flags": "FLAG_SMALL_N_DISPERSION_SENSITIVE" + (";FLAG_REH_WT_MEAN_FIT_JACCARD_0_0041" if str(r.cell_line) == "REH-WT" else ""),
                "source_file": "reports/phase27/stage_b_gse214319_target_antigens_deseq2.csv",
            }
        )

    # 2. Phase 18 external evidence (GSE214319 VST kept ONLY as orthogonal non-primary check!)
    for r in p18_ext_df.itertuples():
        ds = str(r.dataset_id)
        is_primary = ds != "GSE214319"
        cl = harmonize_cell_line(str(r.cell_line))
        g, _ = harmonize_gene_symbol(str(r.gene_symbol))
        p_raw = str(r.perturbation)
        comp_or_t = "DEXAMETHASONE" if ds == "GSE214319" else ("PANOBINOSTAT" if ds == "GSE78234" else "ZNF217_KO")
        p_type = "genetic_ko" if ds == "GSE272398" else "drug_treatment"
        mclass = "RNA_MICROARRAY_RMA" if "microarray" in str(r.modality_platform_group) else (
            "RNA_BULK_VST_ORTHOGONAL_CHECK" if not is_primary else "RNA_BULK_RSEM_DESEQ2"
        )
        uflags = []
        if not is_primary:
            uflags.append("FLAG_ORTHOGONAL_NON_PRIMARY_DUPLICATE_DATASET_GSE214319")
        if not bool(cl["is_b_all"]):
            uflags.append("FLAG_NON_B_ALL_COMPARATOR")
        if min(int(r.n_treated), int(r.n_control)) <= 2:
            uflags.append("FLAG_SMALL_N_EXPLORATORY")
        rows.append(
            {
                "dataset_id": ds,
                "source_phase": "phase18",
                "is_primary_for_dataset": is_primary,
                "modality_platform": str(r.modality_platform_group),
                "measurement_class": mclass,
                "perturbation": p_raw,
                "perturbation_type": p_type,
                "compound_or_target_norm": comp_or_t,
                "cell_line_raw": str(r.cell_line),
                "canonical_cell_line": cl["canonical_cell_line"],
                "assay_context": f"{cl['canonical_cell_line']}_{mclass}",
                "is_b_all": bool(cl["is_b_all"]),
                "target_gene": g,
                "effect_size": _fmt(r.effect_size),
                "effect_unit": str(r.effect_size_unit),
                "adjusted_p_value": _fmt(r.adjusted_p_value),
                "n_treated": int(r.n_treated),
                "n_control": int(r.n_control),
                "n_biological_replicates_per_arm": min(int(r.n_treated), int(r.n_control)),
                "evidence_label": str(r.evidence_label),
                "surface_protein_status": "NOT_MEASURED",
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "uncertainty_flags": ";".join(uflags) if uflags else "NONE",
                "source_file": "reports/phase18/ball_external_evidence.csv",
            }
        )

    # 3. E-MTAB-13204 NALM6 noNK CROP-seq pseudobulk (n_biological_replicates=1 ALWAYS)
    qc_note_by_target = {
        str(r.library_target_symbol).strip().upper(): str(r.qc_note)
        for r in p27_cropseq_17_df.itertuples()
    }
    for r in p27_cropseq_5ag_df.itertuples():
        lib_sym = str(r.library_target_symbol).strip().upper()
        hgnc_sym, _ = harmonize_gene_symbol(str(r.resolved_hgnc_symbol))
        g, _ = harmonize_gene_symbol(str(r.target_antigen))
        qnote = qc_note_by_target.get(lib_sym, "")
        uflags = ["FLAG_SINGLE_POOLED_LANE_N1", "FLAG_SGRNAS_NOT_BIO_REPLICATES", "FLAG_DESCRIPTIVE_NO_PVALUE"]
        if qnote and qnote != "ok":
            uflags.append(f"FLAG_CROPSEQ_{qnote.upper()}")
        rows.append(
            {
                "dataset_id": "E-MTAB-13204_syn53165493",
                "source_phase": "phase27",
                "is_primary_for_dataset": True,
                "modality_platform": str(r.modality),
                "measurement_class": "RNA_SINGLE_CELL_PSEUDOBULK_DESCRIPTIVE",
                "perturbation": f"KO_{lib_sym}_vs_NT_noNK",
                "perturbation_type": "crispr_cropseq_ko",
                "compound_or_target_norm": hgnc_sym,
                "cell_line_raw": "NALM6_noNK",
                "canonical_cell_line": "NALM6",
                "assay_context": "NALM6_CROPSEQ_noNK_SINGLE_LANE",
                "is_b_all": True,
                "target_gene": g,
                "effect_size": _fmt(r.delta_log1p_cp10k),
                "effect_unit": "delta_log1p_cp10k",
                "adjusted_p_value": "",
                "n_treated": 1,
                "n_control": 1,
                "n_biological_replicates_per_arm": 1,
                "evidence_label": "DESCRIPTIVE_PSEUDOBULK_ONLY",
                "surface_protein_status": "NOT_MEASURED",
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "uncertainty_flags": ";".join(uflags),
                "source_file": "reports/phase27/stage_c_nalm6_cropseq_5antigens.csv",
            }
        )

    # 4. Legacy direction-only drug-RNA cohorts (GSE212591, GSE34880, GSE221273)
    legacy = p27_drug_rna_sep_df[
        p27_drug_rna_sep_df["modality"] == "existing_phase7_14_bulk_or_pseudobulk_rna"
    ]
    for r in legacy.itertuples():
        g, _ = harmonize_gene_symbol(str(r.target_antigen))
        cname = harmonize_compound_name(str(r.compound_name_norm))
        rows.append(
            {
                "dataset_id": str(r.dataset_id),
                "source_phase": "phase19_via_phase27",
                "is_primary_for_dataset": True,
                "modality_platform": str(r.modality),
                "measurement_class": "RNA_DIRECTION_ONLY_REUSED",
                "perturbation": f"{cname}_vs_Control_reused_panel",
                "perturbation_type": "drug_treatment",
                "compound_or_target_norm": cname,
                "cell_line_raw": str(r.cell_line),
                "canonical_cell_line": str(r.cell_line),
                "assay_context": "REUSED_PHASE7_14_BALL_PANEL",
                "is_b_all": bool(r.is_b_all),
                "target_gene": g,
                "effect_size": "",
                "effect_unit": "reused_phase19_direction_only",
                "adjusted_p_value": "",
                "n_treated": 0,
                "n_control": 0,
                "n_biological_replicates_per_arm": 0,
                "evidence_label": str(r.evidence_label),
                "surface_protein_status": "NOT_MEASURED",
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "uncertainty_flags": "FLAG_DIRECTION_ONLY_REUSED_SOURCE;FLAG_MISSING_EFFECT_SIZE_AND_PADJ"
                + (";FLAG_CHEMBL_ID_UNRESOLVED" if cname in UNRESOLVED_COMPOUNDS else ""),
                "source_file": "reports/phase27/stage_e_drug_rna_evidence_separated.csv",
            }
        )

    # 5. Clinical / adaptation / chromatin-RNA contextual datasets (filtered to 10-antigen + key regulators)
    ctx_genes = set(ALL_10_ANTIGENS) | {"PAX5", "EBF1", "IKZF1", "SPPL3", "ZNF143", "NUDT21", "SRSF3"}
    g153 = gse153697_df[gse153697_df["gene_symbol"].astype(str).str.upper().isin(ALL_10_ANTIGENS)]
    for r in g153.itertuples():
        g, _ = harmonize_gene_symbol(str(r.gene_symbol))
        rows.append(
            {
                "dataset_id": "GSE153697",
                "source_phase": "phase14",
                "is_primary_for_dataset": True,
                "modality_platform": "scrna_clinical_single_patient",
                "measurement_class": "RNA_CLINICAL_ESCAPE_DESCRIPTIVE_N1",
                "perturbation": str(r.contrast),
                "perturbation_type": "clinical_cart_relapse_observation",
                "compound_or_target_norm": "POST_CART_RELAPSE",
                "cell_line_raw": "Primary_BALL_Patient_n1",
                "canonical_cell_line": "Primary_BALL_Patient_n1",
                "assay_context": "PRIMARY_PATIENT_SCRNA_N1",
                "is_b_all": True,
                "target_gene": g,
                "effect_size": _fmt(r.approx_log2fc),
                "effect_unit": "approx_log2fc_scrna",
                "adjusted_p_value": "",
                "n_treated": 1,
                "n_control": 1,
                "n_biological_replicates_per_arm": 1,
                "evidence_label": "DESCRIPTIVE_SINGLE_PATIENT_ONLY",
                "surface_protein_status": "NOT_MEASURED",
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "uncertainty_flags": "FLAG_SINGLE_PATIENT_N1;FLAG_DESCRIPTIVE_NO_COHORT_INFERENCE",
                "source_file": "reports/phase14/gse153697_subclone_contrasts.csv",
            }
        )

    g176 = gse176418_df[gse176418_df["gene_symbol"].astype(str).str.upper().isin(ctx_genes)]
    for r in g176.itertuples():
        g, _ = harmonize_gene_symbol(str(r.gene_symbol))
        rows.append(
            {
                "dataset_id": "GSE176418",
                "source_phase": "phase14",
                "is_primary_for_dataset": True,
                "modality_platform": str(r.modality),
                "measurement_class": "RNA_CART_EXPOSURE_SCRNA_DESCRIPTIVE",
                "perturbation": "CAR_T_exposed_vs_Control_NALM6",
                "perturbation_type": "cart_pressure_observation",
                "compound_or_target_norm": "CART_EXPOSURE",
                "cell_line_raw": "NALM6",
                "canonical_cell_line": "NALM6",
                "assay_context": "NALM6_SMARTSEQ2_CART_EXPOSURE",
                "is_b_all": True,
                "target_gene": g,
                "effect_size": _fmt(r.approx_log2fc_cart_vs_ctrl),
                "effect_unit": "approx_log2fc_scrna",
                "adjusted_p_value": "",
                "n_treated": 1,
                "n_control": 1,
                "n_biological_replicates_per_arm": 1,
                "evidence_label": "DESCRIPTIVE_CELL_LINE_ADAPTATION",
                "surface_protein_status": "NOT_MEASURED",
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "uncertainty_flags": "FLAG_SINGLE_CELL_LINE;FLAG_CELL_LEVEL_DESCRIPTIVE",
                "source_file": "reports/phase14/gse176418_rna_atac_programs.csv",
            }
        )

    ik = ikaros_df[ikaros_df["gene_symbol"].astype(str).str.upper().isin(ctx_genes)]
    for r in ik.itertuples():
        g, _ = harmonize_gene_symbol(str(r.gene_symbol))
        fdr = r.rna_pooled_fdr
        lfc = r.rna_shIKZF1_pooled_log2fc
        label = (
            "RNA_UP" if (pd.notna(fdr) and float(fdr) < 0.05 and pd.notna(lfc) and float(lfc) > 0)
            else ("RNA_DOWN" if (pd.notna(fdr) and float(fdr) < 0.05 and pd.notna(lfc) and float(lfc) < 0)
            else "RNA_NO_SIGNIFICANT_CHANGE")
        )
        rows.append(
            {
                "dataset_id": "GSE225754_GSE225755",
                "source_phase": "phase14",
                "is_primary_for_dataset": True,
                "modality_platform": "bulk_rnaseq_pooled_shIKZF1_paired_with_atac",
                "measurement_class": "RNA_BULK_SHRNA_WITH_ATAC_CONTEXT",
                "perturbation": "shIKZF1_vs_WT_BALL_lines",
                "perturbation_type": "genetic_kd",
                "compound_or_target_norm": "IKZF1_KD",
                "cell_line_raw": "NALM6_REH_SUPB15_pooled",
                "canonical_cell_line": "B_ALL_MULTI_LINE",
                "assay_context": "BALL_MULTI_LINE_SHIKZF1",
                "is_b_all": True,
                "target_gene": g,
                "effect_size": _fmt(lfc),
                "effect_unit": "pooled_log2fc_rna",
                "adjusted_p_value": _fmt(fdr),
                "n_treated": 3,
                "n_control": 3,
                "n_biological_replicates_per_arm": 3,
                "evidence_label": label,
                "surface_protein_status": "NOT_MEASURED",
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "uncertainty_flags": "FLAG_LINE_PSEUDOBULK_N3;FLAG_NO_POST_KD_SURFACE_IN_THIS_TABLE",
                "source_file": "reports/phase14/ikaros_2025_rna_atac_integration.csv",
            }
        )

    return rows


def build_surface_and_total_protein_table(
    *,
    mendeley_df: pd.DataFrame,
    mendeley_pairs_df: pd.DataFrame,
    pxd_df: pd.DataFrame,
    pxd_meta_df: pd.DataFrame,
    ccle_df: pd.DataFrame,
    ccle_meta_df: pd.DataFrame,
) -> list[dict[str, Any]]:
    """Strictly separate baseline surface protein, baseline total lysate protein, and missing post-treatment assays."""
    rows: list[dict[str, Any]] = []

    # 1. Baseline paired AbSeq (surface) from Mendeley (CD19, MS4A1, CD38 only)
    for r in mendeley_df.itertuples():
        g, _ = harmonize_gene_symbol(str(r.gene_symbol))
        is_bm = bool(r.is_healthy_bm_bridge)
        rows.append(
            {
                "dataset_id": "MENDELEY_X6KKJP7XYV",
                "protein_measurement_tier": "SURFACE_PROTEIN_BASELINE_ONLY",
                "modality_platform": "bd_rhapsody_citeseq_abseq_clr",
                "sample_or_group": f"{r.cartridge}:{r.sample_name}",
                "canonical_cell_line_or_type": "BM17492_healthy_bridge" if is_bm else str(r.sample_name),
                "is_b_all": not is_bm,
                "is_healthy_reference": is_bm,
                "gene_symbol": g,
                "abseq_epitope_or_scope": str(r.abseq_epitope),
                "n_units": int(r.n_singlet_cells),
                "unit_type": "single_cells_not_independent_patients",
                "baseline_abundance_value": round(float(r.abseq_mean_clr), 4),
                "baseline_abundance_unit": "abseq_mean_clr",
                "baseline_pct_positive": round(float(r.abseq_pct_pos), 2),
                "paired_rna_mean_log1p": round(float(r.rna_mean_log1p), 4),
                "paired_rna_vs_abseq_spearman_rho": round(float(r.sc_rna_vs_abseq_spearman_rho), 4),
                "is_post_treatment_restoration_assay": False,
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "interpretation_rule": "baseline_surface_only_never_post_treatment_rescue",
                "source_file": "reports/phase14/mendeley_citeseq_paired_concordance.csv",
            }
        )

    # 2. Paired diagnosis vs relapse observational collapse (CD19 — proves RNA != surface!)
    for r in mendeley_pairs_df.itertuples():
        rows.append(
            {
                "dataset_id": "MENDELEY_X6KKJP7XYV_PRE_VS_RELAPSE",
                "protein_measurement_tier": "SURFACE_PROTEIN_RELAPSE_OBSERVATION_NO_DRUG_RESCUE",
                "modality_platform": "bd_rhapsody_citeseq_abseq_clr",
                "sample_or_group": str(r.patient_pair),
                "canonical_cell_line_or_type": str(r.patient_pair),
                "is_b_all": True,
                "is_healthy_reference": False,
                "gene_symbol": "CD19",
                "abseq_epitope_or_scope": "CD19|CD19|AHS0161|pAbO (pre->relapse delta)",
                "n_units": int(r.n_cells_pre) + int(r.n_cells_relapse),
                "unit_type": "paired_patient_n1_cells_pre_plus_relapse",
                "baseline_abundance_value": round(float(r.delta_abseq_CD19_mean_clr), 4),
                "baseline_abundance_unit": "delta_abseq_mean_clr_relapse_minus_pre",
                "baseline_pct_positive": "",
                "paired_rna_mean_log1p": round(float(r.delta_rna_CD19_mean_log1p), 4),
                "paired_rna_vs_abseq_spearman_rho": "",
                "is_post_treatment_restoration_assay": False,
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "interpretation_rule": "proves_rna_decoupling_surface_collapse_not_restoration",
                "source_file": "reports/phase14/mendeley_pre_vs_relapse_pairs.csv",
            }
        )

    # 3. Baseline PXD016800 biotin-enrichment surfaceome LC-MS/MS (per canonical cell line)
    pxd_upper = pxd_df.copy()
    pxd_upper.index = pxd_upper.index.astype(str).str.strip().str.upper()
    for cell_raw, grp in pxd_meta_df.groupby("cell_line_or_type"):
        cl = harmonize_cell_line(str(cell_raw))
        sample_cols = [c for c in grp["sample_id"].tolist() if c in pxd_upper.columns]
        if not sample_cols:
            continue
        for g in ALL_10_ANTIGENS:
            if g not in pxd_upper.index:
                val: Any = ""
                n_det = 0
                note = "absent_in_pxd016800_surfaceome_matrix"
            else:
                vals = pd.to_numeric(pxd_upper.loc[g, sample_cols], errors="coerce")
                n_det = int(vals.notna().sum())
                val = round(float(vals.mean()), 4) if n_det > 0 else ""
                note = "baseline_biotin_enriched_surfaceome_lcms"
            rows.append(
                {
                    "dataset_id": "PXD016800",
                    "protein_measurement_tier": "SURFACE_PROTEIN_BASELINE_ONLY",
                    "modality_platform": "lcms_surfaceome_biotin_log2",
                    "sample_or_group": f"{cell_raw} (n_det={n_det}/{len(sample_cols)})",
                    "canonical_cell_line_or_type": cl["canonical_cell_line"],
                    "is_b_all": bool(cl["is_b_all"]),
                    "is_healthy_reference": bool(cl["is_healthy_control"]),
                    "gene_symbol": g,
                    "abseq_epitope_or_scope": note,
                    "n_units": len(sample_cols),
                    "unit_type": "lcms_replicate_injections",
                    "baseline_abundance_value": val,
                    "baseline_abundance_unit": "log2_lfq_surfaceome",
                    "baseline_pct_positive": "",
                    "paired_rna_mean_log1p": "",
                    "paired_rna_vs_abseq_spearman_rho": "",
                    "is_post_treatment_restoration_assay": False,
                    "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                    "interpretation_rule": "baseline_surface_only_never_post_treatment_rescue",
                    "source_file": "data/processed/protein/PXD016800/pxd016800_surfaceome_log2.parquet",
                }
            )

    # 4. Baseline CCLE total whole-cell lysate proteomics (NEVER labeled surface protein!)
    ccle_upper = ccle_df.copy()
    ccle_upper.index = ccle_upper.index.astype(str).str.strip().str.upper()
    ball_ccle = ccle_meta_df[
        ccle_meta_df["stripped_cell_line"].astype(str).str.upper().isin({"REH", "NALM6", "SEM"})
    ]
    for r in ball_ccle.itertuples():
        sid = str(r.sample_id)
        if sid not in ccle_upper.columns:
            continue
        cl = harmonize_cell_line(str(r.stripped_cell_line))
        for g in ALL_10_ANTIGENS:
            raw_v = ccle_upper.loc[g, sid] if g in ccle_upper.index else np.nan
            val = round(float(raw_v), 4) if pd.notna(raw_v) else ""
            rows.append(
                {
                    "dataset_id": "CCLE_PROTEOMICS_2020",
                    "protein_measurement_tier": "TOTAL_LYSATE_BASELINE_ONLY_NOT_SURFACE",
                    "modality_platform": "lcms_total_lysate_proteomics",
                    "sample_or_group": sid,
                    "canonical_cell_line_or_type": cl["canonical_cell_line"],
                    "is_b_all": True,
                    "is_healthy_reference": False,
                    "gene_symbol": g,
                    "abseq_epitope_or_scope": "total_whole_cell_lysate_NOT_surface_protein",
                    "n_units": 1,
                    "unit_type": "baseline_cell_line_lysate_profile",
                    "baseline_abundance_value": val,
                    "baseline_abundance_unit": "normalized_total_lysate_abundance",
                    "baseline_pct_positive": "",
                    "paired_rna_mean_log1p": "",
                    "paired_rna_vs_abseq_spearman_rho": "",
                    "is_post_treatment_restoration_assay": False,
                    "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                    "interpretation_rule": "total_lysate_only_never_label_as_surface_protein",
                    "source_file": "data/processed/protein/CCLE_PROTEOMICS_2020/ccle_total_protein_normalized.parquet",
                }
            )

    # 5. Explicit incomplete archive marker (GSE302493) + explicit missing post-treatment assays (all 10 antigens)
    for g in ("CD22", "CD81"):
        rows.append(
            {
                "dataset_id": "GSE302493",
                "protein_measurement_tier": "AVAILABLE_INCOMPLETE_RAW_ARCHIVE_ONLY",
                "modality_platform": "abseq_raw_archive_unprocessed_in_p29",
                "sample_or_group": "raw_archive_only",
                "canonical_cell_line_or_type": "B_ALL_cohort_raw_archive",
                "is_b_all": True,
                "is_healthy_reference": False,
                "gene_symbol": g,
                "abseq_epitope_or_scope": "raw gz present locally; standalone processed concordance CSV missing",
                "n_units": 0,
                "unit_type": "unprocessed_in_phase29",
                "baseline_abundance_value": "",
                "baseline_abundance_unit": "",
                "baseline_pct_positive": "",
                "paired_rna_mean_log1p": "",
                "paired_rna_vs_abseq_spearman_rho": "",
                "is_post_treatment_restoration_assay": False,
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "interpretation_rule": "incomplete_raw_archive_not_scored",
                "source_file": "data/raw/geo/phase6/GSE302493_Matrix_all_samples.csv.gz",
            }
        )

    for g in ALL_10_ANTIGENS:
        rows.append(
            {
                "dataset_id": "POST_TREATMENT_SURFACE_RESTORATION",
                "protein_measurement_tier": "NOT_EXPERIMENTALLY_MEASURED",
                "modality_platform": "flow_cytometry_or_post_tx_abseq_missing",
                "sample_or_group": "ALL_PERTURBATIONS",
                "canonical_cell_line_or_type": "B_ALL_ALL_MODELS",
                "is_b_all": True,
                "is_healthy_reference": False,
                "gene_symbol": g,
                "abseq_epitope_or_scope": "post_treatment_mfi_and_pct_positive_absent",
                "n_units": 0,
                "unit_type": "none",
                "baseline_abundance_value": "",
                "baseline_abundance_unit": "",
                "baseline_pct_positive": "",
                "paired_rna_mean_log1p": "",
                "paired_rna_vs_abseq_spearman_rho": "",
                "is_post_treatment_restoration_assay": True,
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "interpretation_rule": "blocks_HIGH_confidence_until_experimentally_measured",
                "source_file": "NOT_MEASURED::post_treatment_flow_or_abseq",
            }
        )
    return rows


def build_cellgemma_technical_emissions_table(
    *,
    p28_target_qc_df: pd.DataFrame,
    p28_gene_freq_df: pd.DataFrame,
    p28_trunc_df: pd.DataFrame,
    p26_vis_df: pd.DataFrame,
    stage_c_targets_df: pd.DataFrame,
    chembl_targets_df: pd.DataFrame,
    downloads_zip: Path,
) -> list[dict[str, Any]]:
    """Link Phase 28 QC-flagged Stage 1 token emissions to priority/Stage C/ChEMBL genes (weight=0.0)."""
    # Also confirm raw ZIP JSONL exists and matches record count read-only
    with zipfile.ZipFile(downloads_zip, "r") as zf:
        n_zip_rows = sum(
            1 for ln in zf.read("phase27_stage1_outputs.jsonl").decode("utf-8").splitlines() if ln.strip()
        )
    if n_zip_rows != len(p28_target_qc_df):
        raise ValueError(f"Mismatch between raw ZIP rows ({n_zip_rows}) and Phase 28 target QC ({len(p28_target_qc_df)}).")

    trunc_map = {
        str(r.library_target_symbol).strip().upper(): str(r.truncation_status)
        for r in p28_trunc_df.itertuples()
    }
    vis_map = {
        str(r.gene).strip().upper(): (
            int(r.rank_tok_matched_source) if pd.notna(r.rank_tok_matched_source) else "",
            bool(r.visible_top1000_tok_source),
        )
        for r in p26_vis_df.itertuples()
    }
    stage_c_set = {str(g).strip().upper() for g in stage_c_targets_df["gene_symbol"].tolist()}
    chembl_ok_set = {
        str(r.gene_symbol).strip().upper()
        for r in chembl_targets_df.itertuples()
        if str(r.target_status) == "RESOLVED"
    }
    tracked_genes = set(ALL_10_ANTIGENS) | set(PRIORITY_REGULATORS) | stage_c_set

    rows: list[dict[str, Any]] = []
    # 1. Per-(target, emitted_gene) rows for tracked genes
    for r in p28_target_qc_df.sort_values("fold_index").itertuples():
        lib_sym = str(r.library_target_symbol).strip().upper()
        hgnc_sym, _ = harmonize_gene_symbol(str(r.resolved_hgnc_symbol))
        up_set = {g for g in str(r.unique_up_genes_semicolon if pd.notna(r.unique_up_genes_semicolon) else "").split(";") if g}
        dn_set = {g for g in str(r.unique_down_genes_semicolon if pd.notna(r.unique_down_genes_semicolon) else "").split(";") if g}
        ov_set = {g for g in str(r.within_target_overlap_genes if pd.notna(r.within_target_overlap_genes) else "").split(";") if g}
        for g in sorted((up_set | dn_set) & tracked_genes):
            in_u = g in up_set
            in_d = g in dn_set
            direction = "BOTH_UP_AND_DOWN_SELF_OVERLAP" if (in_u and in_d) else ("EMITTED_UP_TOKEN" if in_u else "EMITTED_DOWN_TOKEN")
            v_rank, v_in = vis_map.get(g, ("", ""))
            rows.append(
                {
                    "perturbation_target_library": lib_sym,
                    "perturbation_target_hgnc": hgnc_sym,
                    "emitted_gene": g,
                    "emission_direction": direction,
                    "in_core5_antigens": g in CORE_5_ANTIGENS,
                    "in_extended10_antigens": g in ALL_10_ANTIGENS,
                    "in_stage_c_28_targets": g in stage_c_set,
                    "has_resolved_chembl_target": g in chembl_ok_set,
                    "emitted_gene_rank_tok_source": v_rank,
                    "emitted_gene_visible_top1000": v_in,
                    "model_id": EXPECTED_MODEL_ID,
                    "model_revision": EXPECTED_REVISION,
                    "b_all_decoder_matched": False,
                    "nk_coculture_cells_included": int(r.nk_coculture_cells_included),
                    "generated_token_count": int(r.generated_token_count),
                    "max_new_tokens": int(r.max_new_tokens),
                    "potentially_truncated": bool(r.potentially_truncated),
                    "truncation_status": trunc_map.get(lib_sym, ""),
                    "zero_down_early_stop": (not bool(r.potentially_truncated) and int(r.raw_parsed_down_count) == 0),
                    "target_duplicate_excess_total": int(r.duplicate_excess_total),
                    "target_parsing_dropped_tokens": int(r.parsing_dropped_token_count),
                    "within_target_self_overlap_pair": (g in ov_set),
                    "phase28_qc_tier": str(r.qc_tier),
                    "phase28_qc_flags": str(r.qc_flags),
                    "cellgemma_weight": 0.0,
                    "interpretation_scope": "technical_stage1_decoder_emission_not_biological_evidence",
                    "source_file": "reports/phase28/phase28_target_qc.csv",
                }
            )

    # 2. Explicit NOT_EMITTED anchor rows for every tracked gene with 0/17 emissions (e.g. CD19, CD33, CD276)
    gf_map = {str(r.gene).strip().upper(): r for r in p28_gene_freq_df.itertuples()}
    for g in sorted(tracked_genes):
        if g not in gf_map:
            v_rank, v_in = vis_map.get(g, ("", ""))
            rows.append(
                {
                    "perturbation_target_library": "NONE_OF_17_TARGETS",
                    "perturbation_target_hgnc": "NONE_OF_17_TARGETS",
                    "emitted_gene": g,
                    "emission_direction": "NOT_EMITTED_0_OF_17",
                    "in_core5_antigens": g in CORE_5_ANTIGENS,
                    "in_extended10_antigens": g in ALL_10_ANTIGENS,
                    "in_stage_c_28_targets": g in stage_c_set,
                    "has_resolved_chembl_target": g in chembl_ok_set,
                    "emitted_gene_rank_tok_source": v_rank,
                    "emitted_gene_visible_top1000": v_in,
                    "model_id": EXPECTED_MODEL_ID,
                    "model_revision": EXPECTED_REVISION,
                    "b_all_decoder_matched": False,
                    "nk_coculture_cells_included": 0,
                    "generated_token_count": "",
                    "max_new_tokens": "",
                    "potentially_truncated": False,
                    "truncation_status": "N_A_NOT_EMITTED",
                    "zero_down_early_stop": False,
                    "target_duplicate_excess_total": 0,
                    "target_parsing_dropped_tokens": 0,
                    "within_target_self_overlap_pair": False,
                    "phase28_qc_tier": "NOT_EMITTED_IN_ANY_TARGET",
                    "phase28_qc_flags": "OUT_OF_TOP1K_WINDOW" if v_in is False else "NOT_EMITTED",
                    "cellgemma_weight": 0.0,
                    "interpretation_scope": "technical_stage1_decoder_emission_not_biological_evidence",
                    "source_file": "reports/phase28/phase28_gene_frequency.csv",
                }
            )
    return rows


def build_chembl_drug_target_table(
    *,
    stage_d_targets_df: pd.DataFrame,
    stage_d_compounds_df: pd.DataFrame,
    stage_d_bio_df: pd.DataFrame,
    stage_d_mech_df: pd.DataFrame,
    cohort_chembl_df: pd.DataFrame,
    cohort_bio_df: pd.DataFrame,
) -> list[dict[str, Any]]:
    """Combine local Phase 27 ChEMBL target, compound, mechanism, and bioactivity evidence (zero API calls)."""
    rows: list[dict[str, Any]] = []

    comp_idx = stage_d_compounds_df.drop_duplicates("molecule_chembl_id").set_index("molecule_chembl_id")
    t_idx = stage_d_targets_df.drop_duplicates("gene_symbol").set_index("gene_symbol")

    # 1. Cohort drugs (6 total; Malt1-Mi2 strictly unresolved!)
    cb_grp = cohort_bio_df.groupby("cohort_candidate_name")
    for r in cohort_chembl_df.itertuples():
        raw_name = str(r.cohort_candidate_name)
        norm_name = harmonize_compound_name(raw_name)
        cid = str(r.molecule_chembl_id) if (pd.notna(r.molecule_chembl_id) and str(r.molecule_chembl_id).strip()) else ""
        resolved = bool(cid)
        fuzzy_rej = "REJECTED_FUZZY" in str(r.chembl_match_type)
        n_bio = int(len(cb_grp.get_group(raw_name))) if raw_name in cb_grp.groups else int(r.n_human_pchembl_activities)
        rows.append(
            {
                "record_origin": "phase27_addendum_cohort_drug",
                "compound_name": raw_name,
                "compound_name_norm": norm_name,
                "molecule_chembl_id": cid if resolved else "UNRESOLVED_CHEMBL_ID",
                "chembl_id_resolved": resolved,
                "fuzzy_match_rejected": fuzzy_rej,
                "standard_inchi_key": _fmt(r.standard_inchi_key),
                "pubchem_cid": str(int(r.pubchem_cid)) if pd.notna(r.pubchem_cid) else "",
                "max_phase": _fmt(r.max_phase),
                "molecule_type": _fmt(r.molecule_type),
                "ro5_violations": _fmt(r.ro5_violations),
                "linked_target_gene": "COHORT_DRUG_MULTI_TARGET",
                "target_chembl_id": _fmt(r.mechanism_target_chembl_ids),
                "mechanisms_of_action": str(r.mechanisms_of_action) if pd.notna(r.mechanisms_of_action) else "NOT_LISTED_IN_CHEMBL",
                "n_human_pchembl_records": n_bio,
                "best_pchembl": _fmt(r.best_human_pchembl),
                "best_bioactivity_summary": str(r.best_bioactivity_summary),
                "drug_rna_datasets": str(r.drug_rna_datasets),
                "evidence_scope": "biochemical_potency_or_mechanism_not_ball_cellular_efficacy",
                "source_file": "reports/phase27/phase27_cohort_chembl_evidence.csv",
            }
        )

    # 2. Dynamically discovered Stage D (compound, target_gene) links
    pairs_seen: set[tuple[str, str]] = set()
    bio_grp = stage_d_bio_df.groupby(["molecule_chembl_id", "target_gene_symbol"])
    mech_grp = stage_d_mech_df.groupby(["molecule_chembl_id", "target_gene_symbol"])

    for (cid, tg) in sorted(set(bio_grp.groups.keys()) | set(mech_grp.groups.keys())):
        tg_h, _ = harmonize_gene_symbol(str(tg))
        if (cid, tg_h) in pairs_seen:
            continue
        pairs_seen.add((cid, tg_h))
        cmeta = comp_idx.loc[cid] if cid in comp_idx.index else None
        tmeta = t_idx.loc[tg] if tg in t_idx.index else None
        bsub = bio_grp.get_group((cid, tg)) if (cid, tg) in bio_grp.groups else pd.DataFrame()
        msub = mech_grp.get_group((cid, tg)) if (cid, tg) in mech_grp.groups else pd.DataFrame()
        best_p = float(bsub["pchembl_value"].max()) if (not bsub.empty and bsub["pchembl_value"].notna().any()) else np.nan
        best_sum = ""
        if not bsub.empty and pd.notna(best_p):
            br = bsub.sort_values("pchembl_value", ascending=False).iloc[0]
            best_sum = f"{br['standard_type']} {br['standard_relation']} {br['standard_value']} {br['standard_units']} (pChEMBL={best_p:.2f})"
        moa_str = "; ".join(sorted({str(x) for x in msub["mechanism_of_action"].dropna().tolist()})) if not msub.empty else "NOT_LISTED_IN_STAGE_D_MECH"
        pref = str(cmeta["pref_name"]) if (cmeta is not None and pd.notna(cmeta["pref_name"])) else str(cid)
        rows.append(
            {
                "record_origin": "phase27_stage_d_target_discovery",
                "compound_name": pref,
                "compound_name_norm": harmonize_compound_name(pref),
                "molecule_chembl_id": str(cid),
                "chembl_id_resolved": True,
                "fuzzy_match_rejected": False,
                "standard_inchi_key": str(cmeta["standard_inchi_key"]) if (cmeta is not None and pd.notna(cmeta["standard_inchi_key"])) else "",
                "pubchem_cid": str(int(cmeta["pubchem_cid"])) if (cmeta is not None and pd.notna(cmeta["pubchem_cid"])) else "",
                "max_phase": _fmt(cmeta["max_phase"]) if cmeta is not None else "",
                "molecule_type": str(cmeta["molecule_type"]) if (cmeta is not None and pd.notna(cmeta["molecule_type"])) else "",
                "ro5_violations": _fmt(cmeta["ro5_violations"]) if cmeta is not None else "",
                "linked_target_gene": tg_h,
                "target_chembl_id": str(tmeta["chembl_target_id"]) if (tmeta is not None and pd.notna(tmeta["chembl_target_id"])) else "",
                "mechanisms_of_action": moa_str,
                "n_human_pchembl_records": int(len(bsub)),
                "best_pchembl": round(best_p, 2) if pd.notna(best_p) else "",
                "best_bioactivity_summary": best_sum if best_sum else "MECHANISM_RECORD_ONLY_NO_PCHEMBL",
                "drug_rna_datasets": "",
                "evidence_scope": "biochemical_potency_or_mechanism_not_ball_cellular_efficacy",
                "source_file": "reports/phase27/stage_d_chembl_bioactivities.csv;stage_d_chembl_mechanisms.csv",
            }
        )
    return rows


def build_cohort_safety_context_table(
    *,
    gtex_df: pd.DataFrame,
    hpa_df: pd.DataFrame,
    cn_df: pd.DataFrame,
    stage_c_targets_df: pd.DataFrame,
) -> list[dict[str, Any]]:
    """Join GTEx v8, HPA P5, and DepMap CN baseline safety context with explicit missing markers."""
    g_idx = gtex_df.drop_duplicates("gene_symbol").set_index("gene_symbol")
    h_idx = hpa_df.drop_duplicates("gene_symbol").set_index("gene_symbol")
    c_idx = cn_df.drop_duplicates("gene_symbol").set_index("gene_symbol")
    genes = sorted(set(ALL_10_ANTIGENS) | set(PRIORITY_REGULATORS) | set(stage_c_targets_df["gene_symbol"].astype(str).str.upper()))

    rows: list[dict[str, Any]] = []
    for g in genes:
        in_gtex = g in g_idx.index
        in_hpa = g in h_idx.index
        in_cn = g in c_idx.index
        g_ge10 = int(g_idx.loc[g, "gtex_non_lymphoid_ge_10_tpm"]) if in_gtex else ""
        g_max = float(g_idx.loc[g, "gtex_max_non_lymphoid_tpm"]) if in_gtex else ""
        g_top = str(g_idx.loc[g, "gtex_top_non_lymphoid_tissue"]) if in_gtex else ""
        h_ge10 = int(h_idx.loc[g, "hpa_non_lymphoid_tissues_ge_10ntpm"]) if in_hpa else ""
        h_spec = str(h_idx.loc[g, "rna_tissue_specificity"]) if in_hpa else ""
        h_warn = str(h_idx.loc[g, "computational_safety_warnings"]) if in_hpa else "MISSING_FROM_LOCAL_SAFETY_PANEL"
        b_all_cn = float(c_idx.loc[g, "b_all_median_abs_cn"]) if in_cn else ""
        b_all_del = float(c_idx.loc[g, "b_all_deep_del_lt_0_5"]) if in_cn else ""

        if not in_gtex and not in_hpa:
            safety_tier = "MISSING_FROM_LOCAL_SAFETY_PANEL"
        elif (isinstance(g_ge10, int) and g_ge10 >= 20) or (isinstance(h_ge10, int) and h_ge10 >= 15):
            safety_tier = "UBIQUITOUS_NON_LYMPHOID_CAUTION"
        elif (isinstance(g_ge10, int) and g_ge10 >= 5) or (isinstance(h_ge10, int) and h_ge10 >= 5):
            safety_tier = "MODERATE_NON_LYMPHOID_EXPRESSION"
        else:
            safety_tier = "RESTRICTED_NON_LYMPHOID_PROFILE"

        rows.append(
            {
                "gene_symbol": g,
                "in_gtex_v8_panel": in_gtex,
                "gtex_non_lymphoid_ge_10_tpm": g_ge10,
                "gtex_max_non_lymphoid_tpm": g_max,
                "gtex_top_non_lymphoid_tissue": g_top,
                "in_hpa_p5_panel": in_hpa,
                "hpa_non_lymphoid_ge_10_ntpm": h_ge10,
                "hpa_rna_tissue_specificity": h_spec,
                "hpa_safety_note": h_warn,
                "in_depmap_cn_panel": in_cn,
                "depmap_b_all_median_abs_cn": b_all_cn,
                "depmap_b_all_deep_del_lt_0_5": b_all_del,
                "safety_profile_tier": safety_tier,
                "safety_scope": "baseline_normal_tissue_or_genomic_indicator_only",
            }
        )
    return rows


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))
