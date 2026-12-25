"""Target-antigen-specific non-pooled evidence integration for Phase 29."""

from __future__ import annotations

from typing import Any

import pandas as pd

from src.pipeline.phase29.inventory import (
    ALL_10_ANTIGENS,
    CORE_5_ANTIGENS,
    POST_TREATMENT_NOT_MEASURED,
)


def build_antigen_evidence_summary(
    *,
    rna_df: pd.DataFrame,
    protein_df: pd.DataFrame,
    cellgemma_df: pd.DataFrame,
    chembl_targets_df: pd.DataFrame,
    safety_df: pd.DataFrame,
    visibility_df: pd.DataFrame,
) -> list[dict[str, Any]]:
    """Build side-by-side non-pooled evidence dossiers for Core-5 and Extended-5 antigens."""
    ct_idx = chembl_targets_df.drop_duplicates("gene_symbol").set_index("gene_symbol")
    sf_idx = safety_df.drop_duplicates("gene_symbol").set_index("gene_symbol")
    vis_idx = visibility_df.drop_duplicates("gene").set_index("gene")

    rows: list[dict[str, Any]] = []
    for ag in ALL_10_ANTIGENS:
        # Primary B-ALL RNA only (strictly exclude non-primary VST duplicate and Jurkat!)
        r_ag = rna_df[
            (rna_df["target_gene"] == ag)
            & (rna_df["is_primary_for_dataset"] == True)  # noqa: E712
            & (rna_df["is_b_all"] == True)  # noqa: E712
        ]
        r_py = r_ag[r_ag["modality_platform"] == "rnaseq_gpl24676_ncbi_raw_counts_pydeseq2"]
        r_rma = r_ag[r_ag["modality_platform"] == "microarray_gpl570_rma_log2"]
        r_rsem = r_ag[r_ag["modality_platform"] == "rnaseq_gpl24676_rsem_deseq2"]
        r_crop = r_ag[r_ag["modality_platform"] == "scrna_10x_cropseq_nalm6_noNK_log1p_cp10k"]
        r_leg = r_ag[r_ag["modality_platform"] == "existing_phase7_14_bulk_or_pseudobulk_rna"]

        def _summary_str(sub: pd.DataFrame, prefix: str) -> str:
            if sub.empty:
                return "NOT_TESTED"
            parts = []
            for x in sub.itertuples():
                parts.append(f"{x.canonical_cell_line}:{x.evidence_label}")
            return f"{prefix}[{'; '.join(parts)}]"

        dex_summary = _summary_str(r_py, "Dex_PyDESeq2_n2")
        pano_summary = _summary_str(r_rma, "Pano_RMA_n4")
        znf_summary = _summary_str(r_rsem, "ZNF217KO_RSEM_n3")
        crop_summary = (
            f"17_targets_descriptive_n1(min_d={r_crop['effect_size'].astype(float).min():.4f},max_d={r_crop['effect_size'].astype(float).max():.4f})"
            if not r_crop.empty
            else "NOT_TESTED"
        )
        leg_summary = _summary_str(r_leg, "LegacyDirOnly") if not r_leg.empty else "NOT_TESTED"

        # Baseline surface protein (strictly separate from total lysate and post-treatment!)
        mend_ag = protein_df[
            (protein_df["dataset_id"] == "MENDELEY_X6KKJP7XYV")
            & (protein_df["gene_symbol"] == ag)
            & (protein_df["is_b_all"] == True)  # noqa: E712
        ]
        if mend_ag.empty:
            mend_str = "NOT_IN_MENDELEY_ABSEQ_PANEL"
            mend_rho = ""
        else:
            rhos = mend_ag["paired_rna_vs_abseq_spearman_rho"].astype(float)
            mend_str = f"BASELINE_ABSEQ_PRESENT(n_samples={len(mend_ag)},rho_min={rhos.min():.3f},rho_max={rhos.max():.3f})"
            mend_rho = f"{rhos.min():.3f} to {rhos.max():.3f}"

        pxd_ag = protein_df[
            (protein_df["dataset_id"] == "PXD016800")
            & (protein_df["gene_symbol"] == ag)
            & (protein_df["is_b_all"] == True)  # noqa: E712
            & (protein_df["baseline_abundance_value"].astype(str) != "")
        ]
        pxd_str = (
            f"BASELINE_SURFACEOME_PRESENT(n_ball_lines={len(pxd_ag)})"
            if not pxd_ag.empty
            else "ABSENT_OR_NOT_DETECTED_IN_PXD016800"
        )

        ccle_ag = protein_df[
            (protein_df["dataset_id"] == "CCLE_PROTEOMICS_2020")
            & (protein_df["gene_symbol"] == ag)
            & (protein_df["baseline_abundance_value"].astype(str) != "")
        ]
        ccle_str = (
            f"BASELINE_TOTAL_LYSATE_ONLY(n_ball_lines={len(ccle_ag)})"
            if not ccle_ag.empty
            else "ABSENT_OR_NOT_DETECTED_IN_CCLE_LYSATE"
        )

        # CellGemma Stage 1 technical mentions (weight=0.0!)
        cg_ag = cellgemma_df[
            (cellgemma_df["emitted_gene"] == ag)
            & (cellgemma_df["perturbation_target_library"] != "NONE_OF_17_TARGETS")
        ]
        n_up = int((cg_ag["emission_direction"] == "EMITTED_UP_TOKEN").sum())
        n_dn = int((cg_ag["emission_direction"] == "EMITTED_DOWN_TOKEN").sum())
        n_both = int((cg_ag["emission_direction"] == "BOTH_UP_AND_DOWN_SELF_OVERLAP").sum())
        n_trunc = int(cg_ag["potentially_truncated"].astype(bool).sum()) if not cg_ag.empty else 0

        v_rank = str(int(vis_idx.loc[ag, "rank_tok_matched_source"])) if (ag in vis_idx.index and pd.notna(vis_idx.loc[ag, "rank_tok_matched_source"])) else "NOT_AUDITED"
        v_top1k = str(bool(vis_idx.loc[ag, "visible_top1000_tok_source"])) if ag in vis_idx.index else "NOT_AUDITED"

        ch_id = str(ct_idx.loc[ag, "chembl_target_id"]) if (ag in ct_idx.index and pd.notna(ct_idx.loc[ag, "chembl_target_id"])) else ""
        ch_n_bio = int(ct_idx.loc[ag, "n_high_confidence_exact_records"]) if ag in ct_idx.index else 0
        ch_n_mech = int(ct_idx.loc[ag, "n_mechanism_records"]) if ag in ct_idx.index else 0

        sf_tier = str(sf_idx.loc[ag, "safety_profile_tier"]) if ag in sf_idx.index else "MISSING_FROM_LOCAL_SAFETY_PANEL"
        g_ge10 = sf_idx.loc[ag, "gtex_non_lymphoid_ge_10_tpm"] if ag in sf_idx.index else ""
        cn_med = sf_idx.loc[ag, "depmap_b_all_median_abs_cn"] if ag in sf_idx.index else ""

        rows.append(
            {
                "target_antigen": ag,
                "panel_group": "CORE_5" if ag in CORE_5_ANTIGENS else "EXTENDED_5",
                "gse214319_dex_pydeseq2_summary": dex_summary,
                "gse78234_panobinostat_rma_summary": pano_summary,
                "gse272398_znf217ko_rsem_summary": znf_summary,
                "emtab13204_cropseq_nonk_n1_summary": crop_summary,
                "legacy_phase19_dir_only_summary": leg_summary,
                "baseline_mendeley_abseq_status": mend_str,
                "baseline_mendeley_rna_abseq_rho_range": mend_rho,
                "baseline_pxd016800_surfaceome_status": pxd_str,
                "baseline_ccle_total_lysate_not_surface": ccle_str,
                "gse302493_raw_archive_note": "RAW_ARCHIVE_ONLY_UNPROCESSED_IN_P29" if ag in ("CD22", "CD81") else "NOT_REFERENCED",
                "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                "cellgemma_tok_matched_rank": v_rank,
                "cellgemma_visible_top1000": v_top1k,
                "cellgemma_ooc_targets_up": n_up,
                "cellgemma_ooc_targets_down": n_dn,
                "cellgemma_ooc_targets_both_self_overlap": n_both,
                "cellgemma_ooc_mentions_from_truncated_targets": n_trunc,
                "cellgemma_weight": 0.0,
                "b_all_decoder_matched": False,
                "chembl_target_id": ch_id,
                "chembl_direct_pchembl_records": ch_n_bio,
                "chembl_mechanism_records": ch_n_mech,
                "safety_profile_tier": sf_tier,
                "gtex_non_lymphoid_ge_10_tpm": g_ge10,
                "depmap_b_all_median_abs_cn": cn_med,
                "pooled_cross_modality_effect_computed": False,
                "car_t_efficacy_claimed": False,
            }
        )
    return rows
