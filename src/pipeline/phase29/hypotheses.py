"""Drug-to-target-to-antigen hypothesis graph construction (direct RNA + indirect ChEMBL paths)."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from src.pipeline.phase29.harmonize import UNRESOLVED_COMPOUNDS, harmonize_compound_name
from src.pipeline.phase29.inventory import CORE_5_ANTIGENS, POST_TREATMENT_NOT_MEASURED


def build_drug_target_antigen_hypotheses(
    *,
    rna_df: pd.DataFrame,
    chembl_df: pd.DataFrame,
    cellgemma_df: pd.DataFrame,
    secondary_risk_df: pd.DataFrame,
    safety_df: pd.DataFrame,
    p18_ext_df: pd.DataFrame | None = None,
) -> list[dict[str, Any]]:
    """Build strictly separated direct drug-RNA and indirect ChEMBL-target-antigen hypotheses."""
    sf_idx = safety_df.drop_duplicates("gene_symbol").set_index("gene_symbol")

    # Precompute Phase 28 technical mention counts per antigen (strictly weight=0.0!)
    cg_counts: dict[str, str] = {}
    for ag in CORE_5_ANTIGENS:
        sub = cellgemma_df[
            (cellgemma_df["emitted_gene"] == ag)
            & (cellgemma_df["perturbation_target_library"] != "NONE_OF_17_TARGETS")
        ]
        if sub.empty:
            cg_counts[ag] = "0/17_NOT_EMITTED"
        else:
            nu = int((sub["emission_direction"] == "EMITTED_UP_TOKEN").sum())
            nd = int((sub["emission_direction"] == "EMITTED_DOWN_TOKEN").sum())
            nt = int(sub["potentially_truncated"].astype(bool).sum())
            cg_counts[ag] = f"UP={nu}/17;DN={nd}/17;from_trunc={nt};OOC_0/13_weight=0"

    # Precompute Phase 18 Welch FDR lookup for GSE78234 B-ALL rows (paired vs Welch robustness)
    p18_welch_map: dict[tuple[str, str, str], float] = {}
    if p18_ext_df is not None and not p18_ext_df.empty:
        for wr in p18_ext_df.itertuples():
            if str(wr.dataset_id) == "GSE78234" and bool(wr.is_b_all_context) and pd.notna(wr.adjusted_p_value_welch):
                p18_welch_map[(str(wr.dataset_id), str(wr.gene_symbol).strip().upper(), str(wr.canonical_cell_line))] = float(
                    wr.adjusted_p_value_welch
                )

    # Secondary-antigen collateral risk lookup by drug name norm
    risk_map: dict[str, dict[str, Any]] = {}
    for r in secondary_risk_df.itertuples():
        ctr = str(r.contrast).upper()
        for cname in ("PANOBINOSTAT", "DECITABINE", "AZACITIDINE", "VORINOSTAT", "MALT1-MI2"):
            key_tok = cname.replace("-", "_")
            if key_tok in ctr or cname in ctr:
                risk_map[cname] = {
                    "score": float(r.secondary_antigen_risk_score_0_to_1) if pd.notna(r.secondary_antigen_risk_score_0_to_1) else 0.0,
                    "class": str(r.risk_classification),
                    "collateral": str(r.sig_collateral_loss_antigens),
                    "checkpoint": str(r.checkpoint_induction_flags),
                }

    rows: list[dict[str, Any]] = []

    # 1. DIRECT DRUG-RNA HYPOTHESES: 6 cohort drugs x 5 Core antigens = 30 pairs
    cohort_ch = chembl_df[chembl_df["record_origin"] == "phase27_addendum_cohort_drug"].copy()
    for cr in cohort_ch.itertuples():
        cname_raw = str(cr.compound_name)
        cname_norm = str(cr.compound_name_norm)
        chembl_id = str(cr.molecule_chembl_id)
        id_resolved = bool(cr.chembl_id_resolved)
        fuzzy_rej = bool(cr.fuzzy_match_rejected)
        r_info = risk_map.get(cname_norm, {"score": 0.0, "class": "NOT_IN_PHASE14_RISK_TABLE", "collateral": "unknown", "checkpoint": "none"})

        for ag in CORE_5_ANTIGENS:
            # Strictly primary B-ALL drug-RNA rows only (NO GSE214319 VST dup, NO Jurkat!)
            rsub = rna_df[
                (rna_df["is_primary_for_dataset"] == True)  # noqa: E712
                & (rna_df["is_b_all"] == True)  # noqa: E712
                & (rna_df["perturbation_type"] == "drug_treatment")
                & (rna_df["compound_or_target_norm"] == cname_norm)
                & (rna_df["target_gene"] == ag)
            ]
            labels = rsub["evidence_label"].astype(str).tolist()
            ds_list = sorted(set(rsub["dataset_id"].astype(str).tolist()))
            mod_list = sorted(set(rsub["modality_platform"].astype(str).tolist()))
            max_n = int(rsub["n_biological_replicates_per_arm"].max()) if not rsub.empty else 0
            n_up_lines = int((rsub["evidence_label"] == "RNA_UP").sum())
            n_dn_lines = int((rsub["evidence_label"] == "RNA_DOWN").sum())
            n_up_n3 = int(((rsub["evidence_label"] == "RNA_UP") & (rsub["n_biological_replicates_per_arm"] >= 3)).sum())
            up_sub = rsub[rsub["evidence_label"] == "RNA_UP"]
            n_up_indep_datasets = int(up_sub["dataset_id"].nunique()) if not up_sub.empty else 0
            up_lines = sorted(set(up_sub["canonical_cell_line"].astype(str).tolist()))
            max_n = int(rsub["n_biological_replicates_per_arm"].max()) if not rsub.empty else 0
            is_dir_only = bool((rsub["measurement_class"] == "RNA_DIRECTION_ONLY_REUSED").any()) if not rsub.empty else False
            has_small_n = bool((rsub["n_biological_replicates_per_arm"].isin([1, 2])).any()) if not rsub.empty else False
            line_detail = "; ".join(f"{x.canonical_cell_line}:{x.evidence_label}(n={int(x.n_biological_replicates_per_arm)})" for x in rsub.itertuples())

            # Fail-closed check: does the same drug significantly downregulate CD19 or CD22 in the same B-ALL dataset?
            same_ds_cd19_cd22_down = False
            same_ds_down_detail: list[str] = []
            if ds_list:
                other_down = rna_df[
                    (rna_df["is_primary_for_dataset"] == True)  # noqa: E712
                    & (rna_df["is_b_all"] == True)  # noqa: E712
                    & (rna_df["perturbation_type"] == "drug_treatment")
                    & (rna_df["compound_or_target_norm"] == cname_norm)
                    & (rna_df["dataset_id"].isin(ds_list))
                    & (rna_df["target_gene"].isin(["CD19", "CD22"]))
                    & (rna_df["evidence_label"] == "RNA_DOWN")
                ]
                if not other_down.empty:
                    same_ds_cd19_cd22_down = True
                    same_ds_down_detail = sorted(
                        {f"{x.dataset_id}:{x.canonical_cell_line}:{x.target_gene}_RNA_DOWN" for x in other_down.itertuples()}
                    )

            # Check paired-vs-Welch robustness for KOPN-8 GSE78234 hits
            welch_fdr_val: Any = ""
            paired_only_welch_ns = False
            if ds_list == ["GSE78234"] and up_lines == ["KOPN-8"]:
                wv = p18_welch_map.get(("GSE78234", ag, "KOPN-8"))
                if wv is not None:
                    welch_fdr_val = round(wv, 4)
                    paired_only_welch_ns = wv >= 0.05

            ag_safety_tier = str(sf_idx.loc[ag, "safety_profile_tier"]) if ag in sf_idx.index else "MISSING_FROM_LOCAL_SAFETY_PANEL"

            # Collect uncertainty flags explicitly
            uflags: list[str] = [
                "FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN",
                "FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED",
                "FLAG_CELLGEMMA_OOC_0_OF_13",
            ]
            if not id_resolved or cname_norm in UNRESOLVED_COMPOUNDS:
                uflags.append("FLAG_CHEMBL_ID_UNRESOLVED")
            if is_dir_only:
                uflags.append("FLAG_DIRECTION_ONLY_REUSED_SOURCE")
            if has_small_n:
                uflags.append("FLAG_SMALL_N_DISPERSION_SENSITIVE")
            if n_up_lines >= 2 and n_up_indep_datasets < 2 and n_up_n3 == 0:
                uflags.append("FLAG_SINGLE_DATASET_N2_SUBLINES_NOT_INDEPENDENT")
            if up_lines == ["KOPN-8"]:
                uflags.append("FLAG_SINGLE_LINE_KOPN8_ONLY")
            if paired_only_welch_ns:
                uflags.append("FLAG_PAIRED_ONLY_WELCH_FDR_0_176" if abs(float(welch_fdr_val) - 0.176) < 0.002 else f"FLAG_PAIRED_ONLY_WELCH_FDR_{str(welch_fdr_val).replace('.', '_')}")
            if str(r_info["class"]) == "NOT_IN_PHASE14_RISK_TABLE":
                uflags.append("NOT_IN_PHASE14_RISK_TABLE")
            if same_ds_cd19_cd22_down:
                uflags.append("FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN")
            if float(r_info["score"]) >= 0.8:
                uflags.append("FLAG_COLLATERAL_ANTIGEN_LOSS")
            if ag == "CD276" and ("RNA_UP" in labels or "TREND_UP_NS" in labels):
                uflags.append("FLAG_CHECKPOINT_CD276_UP")
            if ag_safety_tier == "UBIQUITOUS_NON_LYMPHOID_CAUTION":
                uflags.append("FLAG_UBIQUITOUS_SAFETY_RISK")
            if ag_safety_tier == "MISSING_FROM_LOCAL_SAFETY_PANEL":
                uflags.append("MISSING_FROM_LOCAL_SAFETY_PANEL")
            if "NONE" not in cg_counts[ag] and "0/17" not in cg_counts[ag]:
                uflags.append("FLAG_CELLGEMMA_QC_FLAGGED_TARGETS")

            rows.append(
                {
                    "hypothesis_id": f"DIRECT::{cname_norm}::{ag}",
                    "hypothesis_path_type": "DIRECT_DRUG_TO_ANTIGEN_RNA",
                    "compound_name": cname_raw,
                    "compound_name_norm": cname_norm,
                    "molecule_chembl_id": chembl_id,
                    "chembl_id_resolved": id_resolved,
                    "fuzzy_match_rejected": fuzzy_rej,
                    "max_phase": cr.max_phase,
                    "linked_intermediate_target": str(cr.linked_target_gene),
                    "target_antigen": ag,
                    "supporting_rna_datasets": ";".join(ds_list),
                    "rna_modalities_present": ";".join(mod_list),
                    "per_line_rna_summary": line_detail if line_detail else "NOT_TESTED",
                    "n_b_all_rna_up_lines": n_up_lines,
                    "n_b_all_rna_down_lines": n_dn_lines,
                    "n_b_all_rna_up_n_ge3": n_up_n3,
                    "n_independent_rna_up_datasets": n_up_indep_datasets,
                    "welch_fdr_kopn8": welch_fdr_val,
                    "same_dataset_cd19_or_cd22_down": same_ds_cd19_cd22_down,
                    "same_dataset_cd19_or_cd22_down_detail": ";".join(same_ds_down_detail) if same_ds_down_detail else "none",
                    "max_replicates_per_arm": max_n,
                    "is_direction_only_source": is_dir_only,
                    "best_human_pchembl": cr.best_pchembl,
                    "n_human_pchembl_records": int(cr.n_human_pchembl_records),
                    "mechanisms_of_action": str(cr.mechanisms_of_action),
                    "collateral_risk_score": float(r_info["score"]),
                    "collateral_risk_class": str(r_info["class"]),
                    "collateral_antigens_flagged": str(r_info["collateral"]),
                    "checkpoint_flags": str(r_info["checkpoint"]),
                    "antigen_safety_tier": ag_safety_tier,
                    "cellgemma_ooc_annotation": cg_counts[ag],
                    "cellgemma_weight": 0.0,
                    "b_all_decoder_matched": False,
                    "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                    "uncertainty_flags": ";".join(sorted(set(uflags))),
                }
            )

    # 2. INDIRECT MECHANISTIC HYPOTHESES: Stage D discovered compounds -> ChEMBL target -> Core-5 antigen
    disc_ch = chembl_df[chembl_df["record_origin"] == "phase27_stage_d_target_discovery"].copy()
    cohort_cids = set(cohort_ch[cohort_ch["chembl_id_resolved"] == True]["molecule_chembl_id"].astype(str).tolist())  # noqa: E712
    # Keep target-direct hits on Core-5 antigens + regulator-linked compounds (deduplicated per compound x target x antigen)
    for dr in disc_ch.itertuples():
        cid = str(dr.molecule_chembl_id)
        tg = str(dr.linked_target_gene)
        # Direct target-antigen match if tg is in CORE_5, else map to CD19/CD22/MS4A1 as exploratory mechanistic link
        target_ags = (tg,) if tg in CORE_5_ANTIGENS else ("CD19",)
        for ag in target_ags:
            if cid in cohort_cids and tg in CORE_5_ANTIGENS:
                continue
            uflags = [
                "FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN",
                "FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED",
                "FLAG_CELLGEMMA_OOC_0_OF_13",
                "FLAG_BIOCHEMICAL_ONLY_NO_BALL_DRUG_RNA",
            ]
            ag_s_tier = str(sf_idx.loc[ag, "safety_profile_tier"]) if ag in sf_idx.index else "MISSING_FROM_LOCAL_SAFETY_PANEL"
            if tg in sf_idx.index and str(sf_idx.loc[tg, "safety_profile_tier"]) == "UBIQUITOUS_NON_LYMPHOID_CAUTION":
                uflags.append("FLAG_UBIQUITOUS_TARGET_SAFETY_RISK")
            if ag_s_tier == "UBIQUITOUS_NON_LYMPHOID_CAUTION":
                uflags.append("FLAG_UBIQUITOUS_SAFETY_RISK")
            if ag_s_tier == "MISSING_FROM_LOCAL_SAFETY_PANEL":
                uflags.append("MISSING_FROM_LOCAL_SAFETY_PANEL")
            if pd.isna(dr.best_pchembl) or str(dr.best_pchembl) == "":
                uflags.append("FLAG_MECHANISM_ONLY_NO_PCHEMBL")
            if tg in ("HLA-DRB1", "HLA-DRB5"):
                uflags.append("FLAG_PATHWAY_LEADING_EDGE_NOT_PROVEN_ANTIGEN_REGULATOR")

            rows.append(
                {
                    "hypothesis_id": f"INDIRECT::{cid}::{tg}::{ag}",
                    "hypothesis_path_type": "INDIRECT_CHEMBL_TARGET_TO_ANTIGEN_HYPOTHESIS",
                    "compound_name": str(dr.compound_name),
                    "compound_name_norm": harmonize_compound_name(str(dr.compound_name)),
                    "molecule_chembl_id": cid,
                    "chembl_id_resolved": True,
                    "fuzzy_match_rejected": False,
                    "max_phase": dr.max_phase,
                    "linked_intermediate_target": tg,
                    "target_antigen": ag,
                    "supporting_rna_datasets": "",
                    "rna_modalities_present": "",
                    "per_line_rna_summary": "NO_BALL_DRUG_RNA_TESTED",
                    "n_b_all_rna_up_lines": 0,
                    "n_b_all_rna_down_lines": 0,
                    "n_b_all_rna_up_n_ge3": 0,
                    "n_independent_rna_up_datasets": 0,
                    "welch_fdr_kopn8": "",
                    "same_dataset_cd19_or_cd22_down": False,
                    "same_dataset_cd19_or_cd22_down_detail": "none",
                    "max_replicates_per_arm": 0,
                    "is_direction_only_source": False,
                    "best_human_pchembl": dr.best_pchembl if (pd.notna(dr.best_pchembl) and str(dr.best_pchembl) != "") else np.nan,
                    "n_human_pchembl_records": int(dr.n_human_pchembl_records),
                    "mechanisms_of_action": str(dr.mechanisms_of_action),
                    "collateral_risk_score": 0.0,
                    "collateral_risk_class": "NOT_TESTED_IN_BALL_RNA",
                    "collateral_antigens_flagged": "unknown",
                    "checkpoint_flags": "unknown",
                    "antigen_safety_tier": ag_s_tier,
                    "cellgemma_ooc_annotation": cg_counts[ag],
                    "cellgemma_weight": 0.0,
                    "b_all_decoder_matched": False,
                    "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
                    "uncertainty_flags": ";".join(sorted(set(uflags))),
                }
            )
    return rows
