"""Assay-specific normalization preventing invalid cross-modality transformations."""

from __future__ import annotations

from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc


def normalize_bulk_counts(
    counts_df: pd.DataFrame,
    *,
    scale_factor: float = 1e6,
    pseudocount: float = 1.0,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Compute library-size normalized log2(CPM + 1) from raw bulk RNA-seq counts (genes x samples).

    Preserves missing values (NaN) rather than replacing them with zeros.
    """
    if (counts_df.min(skipna=True) < 0).any():
        raise ValueError("Bulk raw counts contain negative values; cannot apply CPM library-size normalization.")

    lib_sizes = counts_df.sum(axis=0, skipna=True)
    valid_cols = lib_sizes > 0
    if not valid_cols.all():
        zero_cols = lib_sizes[~valid_cols].index.tolist()
        raise ValueError(f"Samples with zero total library counts detected: {zero_cols}")

    cpm = counts_df.div(lib_sizes, axis=1) * scale_factor
    log_norm = np.log2(cpm + pseudocount)

    provenance = {
        "normalization_method": f"log2(CPM + {pseudocount}) with scale_factor={scale_factor}",
        "raw_counts_preserved": True,
        "sample_count": int(counts_df.shape[1]),
        "gene_count": int(counts_df.shape[0]),
        "median_library_size": float(lib_sizes.median()),
    }
    return log_norm, provenance


def normalize_single_cell_anndata(
    adata: ad.AnnData,
    *,
    target_sum: float = 1e4,
) -> tuple[ad.AnnData, dict[str, Any]]:
    """Normalize raw single-cell counts to CP10k + log1p while preserving layers['raw_counts']."""
    proc = adata.copy()
    if "raw_counts" not in proc.layers:
        proc.layers["raw_counts"] = proc.X.copy()
    sc.pp.normalize_total(proc, target_sum=target_sum)
    sc.pp.log1p(proc)
    proc.uns["normalization_method"] = f"scanpy normalize_total(target_sum={target_sum}) + log1p"
    provenance = {
        "normalization_method": proc.uns["normalization_method"],
        "n_cells": int(proc.n_obs),
        "n_genes": int(proc.n_vars),
        "raw_counts_layer_preserved": True,
    }
    return proc, provenance


def compute_pseudobulk_from_anndata(
    adata: ad.AnnData,
    *,
    group_col: str,
    layer: str = "raw_counts",
    min_cells_per_group: int = 10,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Aggregate raw single-cell counts into donor/sample pseudobulk sums and log2(CPM+1).

    Prevents treating thousands of single cells from one donor as independent biological replicates.
    """
    if group_col not in adata.obs.columns:
        raise KeyError(f"Grouping column {group_col!r} missing from adata.obs.")

    X = adata.layers[layer] if layer in adata.layers else adata.X
    groups = adata.obs[group_col].astype(str)
    unique_groups = sorted(groups.unique())

    raw_sum_cols: dict[str, np.ndarray] = {}
    meta_rows: list[dict[str, Any]] = []

    for grp in unique_groups:
        mask = (groups == grp).to_numpy()
        n_cells = int(mask.sum())
        if n_cells < min_cells_per_group:
            continue
        sub = X[mask]
        col_sum = np.asarray(sub.sum(axis=0)).ravel().astype("float64")
        raw_sum_cols[grp] = col_sum
        meta_rows.append(
            {
                "pseudobulk_id": grp,
                "group_col": group_col,
                "n_cells": n_cells,
                "total_counts": float(col_sum.sum()),
            }
        )

    if not raw_sum_cols:
        raise ValueError(
            f"No pseudobulk groups met min_cells_per_group={min_cells_per_group} for {group_col!r}."
        )

    raw_pb = pd.DataFrame(raw_sum_cols, index=adata.var_names)
    norm_pb, norm_prov = normalize_bulk_counts(raw_pb)
    pb_meta = pd.DataFrame(meta_rows)
    provenance = {
        "pseudobulk_group_col": group_col,
        "min_cells_per_group": min_cells_per_group,
        "n_pseudobulk_groups": len(raw_sum_cols),
        **norm_prov,
    }
    return raw_pb, norm_pb, pb_meta, provenance


def normalize_adt_clr(adt_df: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Apply centered log-ratio (CLR) normalization separately to CITE-seq / Abseq ADT counts.

    adt_df is cells x antibody_features. Missing entries remain NaN.
    """
    vals = adt_df.to_numpy(dtype="float64")
    # CLR across features per cell with +1 pseudocount
    log_p = np.log1p(vals)
    cell_means = np.nanmean(log_p, axis=1, keepdims=True)
    clr = log_p - cell_means
    out = pd.DataFrame(clr, index=adt_df.index, columns=adt_df.columns)
    return out, {
        "normalization_method": "Centered log-ratio (CLR, log1p per cell minus geometric mean) on ADT only",
        "n_cells": int(adt_df.shape[0]),
        "n_surface_antibodies": int(adt_df.shape[1]),
    }
