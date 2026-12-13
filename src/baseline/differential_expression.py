"""Replicate-aware differential expression between CD19-low and CD19-high or treatment groups."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from config.settings import AppSettings, get_settings
from src.baseline.statistical_utils import benjamini_hochberg_fdr, hedges_g, mean_diff_ci_welch


def compute_differential_expression_matrix(
    expr_df: pd.DataFrame,
    *,
    group_a_cols: list[str],
    group_b_cols: list[str],
    group_a_label: str,
    group_b_label: str,
    min_mean_expr: float = 0.25,
) -> pd.DataFrame:
    """Compute vectorized gene-wise log2FC (A - B), Welch t-test, Hedges' g, 95% CI, and BH-FDR.

    Strictly operates on biological replicates (bulk samples or donor/hash pseudobulks) — never
    treating single cells from the same patient as independent replicates.
    """
    cols_a = [c for c in group_a_cols if c in expr_df.columns]
    cols_b = [c for c in group_b_cols if c in expr_df.columns]
    if not cols_a or not cols_b:
        raise ValueError(f"Empty sample group: {group_a_label}={len(cols_a)}, {group_b_label}={len(cols_b)}")

    mat_a = expr_df[cols_a].to_numpy(dtype="float64")
    mat_b = expr_df[cols_b].to_numpy(dtype="float64")
    n_a_col = np.sum(np.isfinite(mat_a), axis=1)
    n_b_col = np.sum(np.isfinite(mat_b), axis=1)

    mean_a = np.nanmean(mat_a, axis=1)
    mean_b = np.nanmean(mat_b, axis=1)
    log2fc = mean_a - mean_b

    # Filter extremely unexpressed noise before hypothesis testing
    expressed_mask = (np.nanmax(np.hstack([mat_a, mat_b]), axis=1) >= min_mean_expr) & (n_a_col >= 1) & (n_b_col >= 1)

    pvals = np.full(len(expr_df), np.nan, dtype="float64")
    g_vals = np.full(len(expr_df), np.nan, dtype="float64")
    ci_lows = np.full(len(expr_df), np.nan, dtype="float64")
    ci_highs = np.full(len(expr_df), np.nan, dtype="float64")

    if len(cols_a) >= 2 and len(cols_b) >= 2:
        t_res = stats.ttest_ind(mat_a[expressed_mask], mat_b[expressed_mask], axis=1, equal_var=False, nan_policy="omit")
        pvals[expressed_mask] = np.where(np.isfinite(t_res.pvalue), t_res.pvalue, np.nan)
        for idx in np.where(expressed_mask)[0]:
            g_vals[idx] = hedges_g(mat_a[idx], mat_b[idx])
            ci_l, ci_h = mean_diff_ci_welch(mat_a[idx], mat_b[idx])
            ci_lows[idx] = ci_l
            ci_highs[idx] = ci_h
        stat_note = f"Welch t-test + BH FDR ({group_a_label} n={len(cols_a)} vs {group_b_label} n={len(cols_b)})"
    else:
        stat_note = (
            f"Descriptive log2FC only ({group_a_label} n={len(cols_a)} vs {group_b_label} n={len(cols_b)}); "
            "p-values omitted because n<2 replicates in at least one group."
        )

    padj = benjamini_hochberg_fdr(pvals)

    out = pd.DataFrame(
        {
            "gene_symbol": expr_df.index.astype(str),
            "group_a_label": group_a_label,
            "group_b_label": group_b_label,
            "n_group_a": n_a_col.astype(int),
            "n_group_b": n_b_col.astype(int),
            "mean_group_a": mean_a,
            "mean_group_b": mean_b,
            "log2_fc": log2fc,
            "hedges_g": g_vals,
            "ci95_low": ci_lows,
            "ci95_high": ci_highs,
            "p_value": pvals,
            "adj_p_value": padj,
            "statistical_method": stat_note,
        }
    )
    return out.sort_values(
        by=["adj_p_value", "p_value", "log2_fc"],
        ascending=[True, True, False],
        na_position="last",
    ).reset_index(drop=True)


def run_all_differential_expression(settings: AppSettings | None = None) -> dict[str, Any]:
    """Run all baseline DE contrasts on valid Phase 2 processed datasets and export CSVs."""
    cfg = settings or get_settings()
    de_dir = cfg.reports_dir / "phase3" / "de_tables"
    de_dir.mkdir(parents=True, exist_ok=True)
    ag_dir = cfg.processed_data_dir / "antigen_states"
    summaries: list[dict[str, Any]] = []

    def _run_and_save(
        name: str,
        accession: str,
        expr_path: Path,
        group_a_cols: list[str],
        group_b_cols: list[str],
        group_a_label: str,
        group_b_label: str,
    ) -> None:
        if not expr_path.exists():
            return
        expr_df = pd.read_parquet(expr_path)
        expr_df.columns = [str(c) for c in expr_df.columns]
        de_df = compute_differential_expression_matrix(
            expr_df,
            group_a_cols=group_a_cols,
            group_b_cols=group_b_cols,
            group_a_label=group_a_label,
            group_b_label=group_b_label,
        )
        out_csv = de_dir / f"{name}.csv"
        de_df.to_csv(out_csv, index=False)
        sig_05 = int((de_df["adj_p_value"] < 0.05).sum())
        nom_05 = int((de_df["p_value"] < 0.05).sum())
        cd19_row = de_df[de_df["gene_symbol"] == "CD19"]
        cd19_lfc = float(cd19_row["log2_fc"].iloc[0]) if not cd19_row.empty else float("nan")
        cd19_padj = float(cd19_row["adj_p_value"].iloc[0]) if not cd19_row.empty else float("nan")
        summaries.append(
            {
                "contrast_id": name,
                "dataset_accession": accession,
                "group_a": group_a_label,
                "group_b": group_b_label,
                "n_a": len(group_a_cols),
                "n_b": len(group_b_cols),
                "genes_tested": int(len(de_df)),
                "nominal_p_lt_0_05": nom_05,
                "fdr_lt_0_05": sig_05,
                "cd19_log2_fc": cd19_lfc,
                "cd19_adj_p_value": cd19_padj,
                "statistical_method": str(de_df["statistical_method"].iloc[0]),
                "csv_path": str(out_csv),
            }
        )

    # 1. GSE153670: CD19-low vs CD19-high quartiles AND NR vs CR
    p153_ag = ag_dir / "GSE153670_antigen_states.csv"
    p153_expr = cfg.processed_data_dir / "expression" / "GSE153670" / "normalized_expression.parquet"
    if p153_ag.exists() and p153_expr.exists():
        st = pd.read_csv(p153_ag)
        low_ids = st[st["cd19_quantitative_state"] == "antigen_low"]["sample_id"].astype(str).tolist()
        high_ids = st[st["cd19_quantitative_state"] == "antigen_high"]["sample_id"].astype(str).tolist()
        _run_and_save("GSE153670_cd19_low_vs_high", "GSE153670", p153_expr, low_ids, high_ids, "CD19_low", "CD19_high")

        nr_ids = st[st["response_group"] == "NR"]["sample_id"].astype(str).tolist()
        cr_ids = st[st["response_group"] == "CR"]["sample_id"].astype(str).tolist()
        _run_and_save("GSE153670_nr_vs_cr", "GSE153670", p153_expr, nr_ids, cr_ids, "NR", "CR")

    # 2. GSE191007: sgNUDT21 vs sgROSA, sgZNF143 vs sgROSA, and CD19-low vs CD19-high
    p191_ag = ag_dir / "GSE191007_antigen_states.csv"
    p191_expr = cfg.processed_data_dir / "expression" / "GSE191007" / "normalized_expression.parquet"
    if p191_ag.exists() and p191_expr.exists():
        st = pd.read_csv(p191_ag)
        rosa_ids = st[st["perturbation_target"] == "ROSA26 (control)"]["sample_id"].astype(str).tolist()
        nudt_ids = st[st["perturbation_target"] == "NUDT21"]["sample_id"].astype(str).tolist()
        znf_ids = st[st["perturbation_target"] == "ZNF143"]["sample_id"].astype(str).tolist()
        _run_and_save("GSE191007_sgNUDT21_vs_sgROSA", "GSE191007", p191_expr, nudt_ids, rosa_ids, "sgNUDT21", "sgROSA")
        _run_and_save("GSE191007_sgZNF143_vs_sgROSA", "GSE191007", p191_expr, znf_ids, rosa_ids, "sgZNF143", "sgROSA")

        # BCP-ALL only
        ball = st[st["cancer_type"] == "BCP-ALL"]
        _run_and_save(
            "GSE191007_BCPALL_sgNUDT21_vs_sgROSA",
            "GSE191007",
            p191_expr,
            ball[ball["perturbation_target"] == "NUDT21"]["sample_id"].astype(str).tolist(),
            ball[ball["perturbation_target"] == "ROSA26 (control)"]["sample_id"].astype(str).tolist(),
            "BCPALL_sgNUDT21",
            "BCPALL_sgROSA",
        )
        _run_and_save(
            "GSE191007_BCPALL_sgZNF143_vs_sgROSA",
            "GSE191007",
            p191_expr,
            ball[ball["perturbation_target"] == "ZNF143"]["sample_id"].astype(str).tolist(),
            ball[ball["perturbation_target"] == "ROSA26 (control)"]["sample_id"].astype(str).tolist(),
            "BCPALL_sgZNF143",
            "BCPALL_sgROSA",
        )

    # 3. GSE153697: T1/T2 CD19neg vs CD19pos pseudobulk (n=2 vs 2 hash subpopulations from 1 patient)
    p153697_ag = ag_dir / "GSE153697_antigen_states.csv"
    p153697_expr = cfg.processed_data_dir / "single_cell" / "GSE153697" / "GSE153697_pseudobulk_log2cpm.parquet"
    if p153697_ag.exists() and p153697_expr.exists():
        st = pd.read_csv(p153697_ag)
        neg_ids = st[st["sorted_cd19_status"] == "CD19neg"]["sample_id"].astype(str).tolist()
        pos_ids = st[st["sorted_cd19_status"] == "CD19pos"]["sample_id"].astype(str).tolist()
        _run_and_save("GSE153697_pseudobulk_cd19neg_vs_cd19pos", "GSE153697", p153697_expr, neg_ids, pos_ids, "CD19neg_hash", "CD19pos_hash")

    # 4. GSE255306: Resistant REH vs Parental REH (n=1 vs 1 descriptive only)
    p255_ag = ag_dir / "GSE255306_antigen_states.csv"
    p255_expr = cfg.processed_data_dir / "expression" / "GSE255306" / "normalized_expression.parquet"
    if p255_ag.exists() and p255_expr.exists():
        st = pd.read_csv(p255_ag)
        res_ids = st[st["response_group"] == "resistant_CD19low_CD22low"]["sample_id"].astype(str).tolist()
        par_ids = st[st["response_group"] == "parental_CD19high"]["sample_id"].astype(str).tolist()
        _run_and_save("GSE255306_resistant_vs_parental_REH", "GSE255306", p255_expr, res_ids, par_ids, "REH_Resistant", "REH_Parental")

    # 5. DepMap 24Q4: Lymphoid CD19-low vs CD19-high cell lines
    pdm_ag = ag_dir / "DEPMAP_24Q4_PUBLIC_antigen_states.csv"
    pdm_expr = cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "normalized_expression.parquet"
    if pdm_ag.exists() and pdm_expr.exists():
        st = pd.read_csv(pdm_ag, low_memory=False)
        lymph = st[st["is_lymphoid_lineage"] == True].dropna(subset=["CD19_expr"]).copy()  # noqa: E712
        if len(lymph) >= 8:
            q25, q75 = lymph["CD19_expr"].quantile(0.25), lymph["CD19_expr"].quantile(0.75)
            low_ids = lymph[lymph["CD19_expr"] <= q25]["sample_id"].astype(str).tolist()
            high_ids = lymph[lymph["CD19_expr"] >= q75]["sample_id"].astype(str).tolist()
            _run_and_save("DEPMAP_lymphoid_cd19_low_vs_high", "DEPMAP_24Q4_PUBLIC", pdm_expr, low_ids, high_ids, "Lymphoid_CD19_low", "Lymphoid_CD19_high")

    summary_df = pd.DataFrame(summaries)
    summary_csv = de_dir / "de_contrasts_summary.csv"
    summary_df.to_csv(summary_csv, index=False)
    return {"summary_csv": str(summary_csv), "contrasts": summaries}
