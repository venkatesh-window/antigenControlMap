"""Genome-wide CD19 correlation analysis and RNA-to-protein concordance (associational only)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from config.settings import AppSettings, get_settings
from src.baseline.statistical_utils import benjamini_hochberg_fdr, correlation_with_ci


def correlate_genes_with_target(
    expr_df: pd.DataFrame,
    *,
    target_gene: str = "CD19",
    sample_subset: list[str] | None = None,
    min_std: float = 0.05,
) -> pd.DataFrame:
    """Compute Spearman correlations of all genes against target_gene (statistical association only)."""
    cols = [c for c in (sample_subset or list(expr_df.columns)) if c in expr_df.columns]
    if target_gene not in expr_df.index:
        raise KeyError(f"Target gene {target_gene!r} not found in expression matrix.")
    sub = expr_df[cols].copy()
    target_vec = sub.loc[target_gene].to_numpy(dtype="float64")
    if np.sum(np.isfinite(target_vec)) < 4:
        raise ValueError(f"Insufficient finite samples for {target_gene} correlation.")

    # Filter constant genes to avoid undefined Spearman coefficients
    stds = sub.std(axis=1, skipna=True)
    candidates = sub[stds >= min_std].copy()
    if target_gene not in candidates.index:
        candidates = pd.concat([candidates, sub.loc[[target_gene]]])

    mat = candidates.to_numpy(dtype="float64")
    all_finite = bool(np.isfinite(mat).all() and np.isfinite(target_vec).all())
    rows: list[dict[str, Any]] = []

    if all_finite and len(target_vec) >= 4:
        # Vectorized exact Spearman via rankdata + Pearson + Student-t p-value (~500x faster than Python loop)
        n = len(target_vec)
        ranked_mat = stats.rankdata(mat, axis=1)
        ranked_target = stats.rankdata(target_vec)
        rm = ranked_mat - ranked_mat.mean(axis=1, keepdims=True)
        rt = ranked_target - ranked_target.mean()
        denom = np.sqrt(np.sum(rm * rm, axis=1)) * float(np.sqrt(np.sum(rt * rt)))
        r_vals = np.where(denom > 0.0, (rm @ rt) / denom, np.nan)
        r_clip = np.clip(r_vals, -0.999999999999, 0.999999999999)
        t_vals = r_clip * np.sqrt((n - 2) / (1.0 - r_clip * r_clip))
        p_vals = np.where(np.abs(r_vals) >= 1.0 - 1e-12, 0.0, 2.0 * stats.t.sf(np.abs(t_vals), df=n - 2))
        for gene, r_val, p_val in zip(candidates.index, r_vals, p_vals):
            if np.isfinite(r_val):
                rows.append(
                    {
                        "gene_symbol": str(gene),
                        "n_samples": n,
                        "spearman_r": float(r_val),
                        "p_value": float(p_val),
                        "interpretation": "Statistical association only (non-causal)",
                    }
                )
    else:
        for gene, row in candidates.iterrows():
            vec = row.to_numpy(dtype="float64")
            mask = np.isfinite(vec) & np.isfinite(target_vec)
            n = int(mask.sum())
            if n < 4:
                continue
            r_res = stats.spearmanr(vec[mask], target_vec[mask])
            r_val = float(r_res.statistic)
            p_val = float(r_res.pvalue)
            if np.isfinite(r_val):
                rows.append(
                    {
                        "gene_symbol": str(gene),
                        "n_samples": n,
                        "spearman_r": r_val,
                        "p_value": p_val,
                        "interpretation": "Statistical association only (non-causal)",
                    }
                )

    out = pd.DataFrame(rows)
    if not out.empty:
        out["adj_p_value"] = benjamini_hochberg_fdr(out["p_value"].to_numpy())
        out = out.sort_values(by=["adj_p_value", "p_value", "spearman_r"], ascending=[True, True, False]).reset_index(drop=True)
    return out


def compute_rna_to_protein_concordance(settings: AppSettings | None = None) -> pd.DataFrame:
    """Assess CD19 and secondary antigen RNA-to-TOTAL-protein concordance (DepMap RNA vs CCLE TMT).

    Explicitly warns that CCLE TMT-MS3 measures total whole-cell protein, not surface epitope density.
    """
    cfg = settings or get_settings()
    dm_expr_p = cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "normalized_expression.parquet"
    dm_meta_p = cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "sample_metadata.csv"
    ccle_prot_p = cfg.processed_data_dir / "protein" / "CCLE_PROTEOMICS_2020" / "ccle_total_protein_normalized.parquet"
    ccle_meta_p = cfg.processed_data_dir / "protein" / "CCLE_PROTEOMICS_2020" / "ccle_protein_sample_metadata.csv"

    if not all(p.exists() for p in (dm_expr_p, dm_meta_p, ccle_prot_p, ccle_meta_p)):
        return pd.DataFrame()

    dm_expr = pd.read_parquet(dm_expr_p)
    dm_meta = pd.read_csv(dm_meta_p, low_memory=False)
    ccle_prot = pd.read_parquet(ccle_prot_p)
    ccle_meta = pd.read_csv(ccle_meta_p, low_memory=False)

    # Match via stripped uppercase cell line name (unique matches)
    dm_meta["key"] = dm_meta["cell_line_name"].astype(str).str.upper().str.replace(r"[^A-Z0-9]", "", regex=True)
    ccle_meta["key"] = ccle_meta["stripped_cell_line"].astype(str).str.upper().str.replace(r"[^A-Z0-9]", "", regex=True)
    dm_unique = dm_meta.drop_duplicates("key").set_index("key")["sample_id"]
    ccle_unique = ccle_meta.drop_duplicates("key").set_index("key")["sample_id"]
    common_keys = sorted(set(dm_unique.index) & set(ccle_unique.index))

    rows: list[dict[str, Any]] = []
    for ag in ("CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "NUDT21", "ZNF143", "PAX5", "SRSF3", "SPPL3"):
        if ag not in dm_expr.index or ag not in ccle_prot.index:
            rows.append(
                {
                    "gene_symbol": ag,
                    "n_matched_cell_lines": 0,
                    "spearman_r": float("nan"),
                    "p_value": float("nan"),
                    "ci95_low": float("nan"),
                    "ci95_high": float("nan"),
                    "protein_scope": "TOTAL_CELL_LYSATE_TMT_MS3 (not surface)",
                    "note": "Gene missing from RNA or CCLE proteomics matrix.",
                }
            )
            continue
        rna_vals = [dm_expr.at[ag, dm_unique[k]] for k in common_keys]
        prot_vals = [ccle_prot.at[ag, ccle_unique[k]] for k in common_keys]
        corr = correlation_with_ci(rna_vals, prot_vals, method="spearman")
        rows.append(
            {
                "gene_symbol": ag,
                "n_matched_cell_lines": corr["n"],
                "spearman_r": corr["r"],
                "p_value": corr["p_value"],
                "ci95_low": corr["ci95_low"],
                "ci95_high": corr["ci95_high"],
                "protein_scope": "TOTAL_CELL_LYSATE_TMT_MS3 (not surface)",
                "note": "Matched via stripped cell-line name between DepMap 24Q4 RNA and CCLE 2020 total proteome.",
            }
        )
    return pd.DataFrame(rows)


def run_all_correlations(settings: AppSettings | None = None) -> dict[str, Any]:
    """Run genome-wide CD19 correlations on GSE153670, GSE191007, and DepMap lymphoid lines."""
    cfg = settings or get_settings()
    corr_dir = cfg.reports_dir / "phase3" / "correlations"
    corr_dir.mkdir(parents=True, exist_ok=True)
    outputs: dict[str, Any] = {}

    datasets = [
        ("GSE153670", cfg.processed_data_dir / "expression" / "GSE153670" / "normalized_expression.parquet", None),
        ("GSE191007", cfg.processed_data_dir / "expression" / "GSE191007" / "normalized_expression.parquet", None),
    ]
    for acc, path, subset in datasets:
        if path.exists():
            df = pd.read_parquet(path)
            res = correlate_genes_with_target(df, target_gene="CD19", sample_subset=subset)
            out_csv = corr_dir / f"{acc}_cd19_spearman_correlations.csv"
            res.to_csv(out_csv, index=False)
            outputs[acc] = {"csv": str(out_csv), "n_genes_tested": int(len(res)), "fdr_lt_0_05": int((res["adj_p_value"] < 0.05).sum()) if not res.empty else 0}

    # DepMap lymphoid cell lines
    dm_expr_p = cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "normalized_expression.parquet"
    dm_meta_p = cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "sample_metadata.csv"
    if dm_expr_p.exists() and dm_meta_p.exists():
        dm_df = pd.read_parquet(dm_expr_p)
        dm_meta = pd.read_csv(dm_meta_p, low_memory=False)
        lymph_ids = dm_meta[dm_meta["is_lymphoid_lineage"] == True]["sample_id"].astype(str).tolist()  # noqa: E712
        if len(lymph_ids) >= 10:
            res_dm = correlate_genes_with_target(dm_df, target_gene="CD19", sample_subset=lymph_ids)
            out_csv = corr_dir / "DEPMAP_lymphoid_cd19_spearman_correlations.csv"
            res_dm.to_csv(out_csv, index=False)
            outputs["DEPMAP_lymphoid"] = {
                "csv": str(out_csv),
                "n_genes_tested": int(len(res_dm)),
                "fdr_lt_0_05": int((res_dm["adj_p_value"] < 0.05).sum()) if not res_dm.empty else 0,
            }

    # RNA-to-Total-Protein concordance
    r2p = compute_rna_to_protein_concordance(cfg)
    if not r2p.empty:
        r2p_csv = corr_dir / "depmap_rna_vs_ccle_total_protein_concordance.csv"
        r2p.to_csv(r2p_csv, index=False)
        outputs["rna_to_total_protein"] = str(r2p_csv)

    return outputs
