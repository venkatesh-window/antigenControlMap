"""Compare executed or attempted CellGemma predictions against Phase 3 experimental baselines."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings


def compare_predictions_with_phase3_baselines(
    cellgemma_df: pd.DataFrame,
    *,
    settings: AppSettings | None = None,
) -> pd.DataFrame:
    """Align CellGemma perturbation outputs against Phase 3 GSE191007 KO and GSE153670/GSE153697 baselines."""
    cfg = settings or get_settings()
    pert_p = cfg.reports_dir / "phase3" / "gse191007_perturbation_effects.csv"
    reg_p = cfg.reports_dir / "phase3" / "regulator_candidates.csv"

    pert_df = pd.read_csv(pert_p) if pert_p.exists() else pd.DataFrame()
    reg_df = pd.read_csv(reg_p) if reg_p.exists() else pd.DataFrame()

    rows: list[dict[str, Any]] = []
    if cellgemma_df.empty:
        return pd.DataFrame()

    for _, crow in cellgemma_df.iterrows():
        target = str(crow.get("perturbation_target", "")).upper()
        ag = str(crow.get("target_antigen", "CD19")).upper()
        status = str(crow.get("execution_status", ""))
        cg_lfc = crow.get("predicted_log2_fc")

        exp_lfc = float("nan")
        exp_p = float("nan")
        exp_source = "No direct Phase 3 B-ALL experimental perturbation"

        if not pert_df.empty:
            m = pert_df[
                (pert_df["perturbation_target"].astype(str).str.upper() == target)
                & (pert_df["target_antigen"].astype(str).str.upper() == ag)
                & (pert_df["cell_context"] == "ALL_CELL_LINES")
            ]
            if not m.empty:
                exp_lfc = float(m["log2_fc_a_vs_b"].iloc[0])
                exp_p = float(m["welch_p_value"].iloc[0])
                exp_source = "GSE191007 pooled B-cell CRISPR KO (RNA log2CPM)"

        reg_corr = float("nan")
        if not reg_df.empty and target in set(reg_df["gene_symbol"].astype(str).str.upper()):
            rr = reg_df[reg_df["gene_symbol"].astype(str).str.upper() == target].iloc[0]
            reg_corr = float(rr["depmap_lymphoid_cd19_spearman_r"])

        concordance = "not_executed_no_inference"
        if status == "executed" and pd.notna(cg_lfc) and np.isfinite(float(cg_lfc)) and np.isfinite(exp_lfc):
            if np.sign(float(cg_lfc)) == np.sign(exp_lfc):
                concordance = "directional_agreement_with_b_all_experiment"
            else:
                concordance = "directional_conflict_context_mismatch_flagged"
        elif status == "executed":
            concordance = "model_only_no_matched_b_all_ko_control"

        rows.append(
            {
                "perturbation_id": crow.get("perturbation_id"),
                "perturbation_target": target,
                "perturbation_type": crow.get("perturbation_type"),
                "target_antigen": ag,
                "decoder_used": crow.get("decoder"),
                "b_all_context_match": crow.get("b_all_context_match"),
                "execution_status": status,
                "cellgemma_predicted_lfc": cg_lfc,
                "cellgemma_uncertainty_std": crow.get("uncertainty_std"),
                "mean_global_baseline_lfc": crow.get("mean_global_baseline_lfc"),
                "phase3_experimental_lfc": exp_lfc,
                "phase3_experimental_p": exp_p,
                "phase3_depmap_lymphoid_r": reg_corr,
                "experimental_reference_source": exp_source,
                "baseline_concordance_status": concordance,
            }
        )

    return pd.DataFrame(rows)
