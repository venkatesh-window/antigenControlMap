"""Quality control checks for bulk, single-cell, CITE-seq, proteomics, and perturbation matrices."""

from __future__ import annotations

from typing import Any

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc


def qc_bulk_expression(
    df: pd.DataFrame,
    *,
    dataset_accession: str,
    min_detected_genes_per_sample: int = 1000,
) -> dict[str, Any]:
    """Compute QC diagnostics for a genes x samples bulk matrix without coercing NaNs."""
    n_genes, n_samples = df.shape
    missing_cells = int(df.isna().sum().sum())
    total_cells = int(n_genes * n_samples) if n_genes and n_samples else 0
    detected_per_sample = (df > 0).sum(axis=0)
    low_detect_samples = detected_per_sample[detected_per_sample < min_detected_genes_per_sample].index.tolist()

    cd19_present = "CD19" in df.index
    cd19_non_missing = int(df.loc["CD19"].notna().sum()) if cd19_present else 0

    return {
        "dataset_accession": dataset_accession,
        "assay": "bulk_rna",
        "n_genes": int(n_genes),
        "n_samples": int(n_samples),
        "missing_values_count": missing_cells,
        "missing_fraction": round(missing_cells / total_cells, 6) if total_cells else 0.0,
        "duplicate_genes": int(df.index.duplicated().sum()),
        "duplicate_samples": int(df.columns.duplicated().sum()),
        "median_detected_genes": float(detected_per_sample.median()) if n_samples else 0.0,
        "low_detection_samples": low_detect_samples,
        "cd19_present": cd19_present,
        "cd19_non_missing_samples": cd19_non_missing,
        "qc_passed": bool(n_samples > 0 and n_genes > 100 and not low_detect_samples),
    }


def qc_single_cell_anndata(
    adata: ad.AnnData,
    *,
    dataset_accession: str,
    min_genes_per_cell: int = 200,
    min_cells_per_gene: int = 3,
    max_pct_mt: float = 20.0,
    apply_filter: bool = True,
) -> tuple[ad.AnnData, dict[str, Any]]:
    """Run Scanpy single-cell QC metrics and optional filtering preserving raw_counts layer."""
    proc = adata.copy()
    if "raw_counts" not in proc.layers:
        proc.layers["raw_counts"] = proc.X.copy()

    n_cells_before, n_genes_before = proc.n_obs, proc.n_vars
    proc.var["mt"] = proc.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(proc, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    if apply_filter:
        sc.pp.filter_cells(proc, min_genes=min_genes_per_cell)
        proc = proc[proc.obs["pct_counts_mt"] <= max_pct_mt].copy()
        sc.pp.filter_genes(proc, min_cells=min_cells_per_gene)

    cd19_present = "CD19" in proc.var_names
    cd19_nonzero_cells = 0
    if cd19_present:
        idx = list(proc.var_names).index("CD19")
        col = proc.X[:, idx]
        arr = col.toarray().ravel() if hasattr(col, "toarray") else np.asarray(col).ravel()
        cd19_nonzero_cells = int((arr > 0).sum())

    metrics = {
        "dataset_accession": dataset_accession,
        "assay": "single_cell_rna",
        "n_cells_before_qc": int(n_cells_before),
        "n_genes_before_qc": int(n_genes_before),
        "n_cells_after_qc": int(proc.n_obs),
        "n_genes_after_qc": int(proc.n_vars),
        "median_genes_per_cell": float(proc.obs["n_genes_by_counts"].median()) if proc.n_obs else 0.0,
        "median_pct_mt": float(proc.obs["pct_counts_mt"].median()) if proc.n_obs else 0.0,
        "cd19_present": cd19_present,
        "cd19_expressing_cells": cd19_nonzero_cells,
        "qc_passed": bool(proc.n_obs > 0 and proc.n_vars > 100),
    }
    return proc, metrics


def qc_proteomics_matrix(
    df: pd.DataFrame,
    *,
    dataset_accession: str,
    protein_modality: str,
) -> dict[str, Any]:
    """Audit proteomics quantification completeness while distinguishing total vs. surface protein."""
    n_proteins, n_samples = df.shape
    missing_vals = int(df.isna().sum().sum())
    total_vals = int(n_proteins * n_samples) if n_proteins and n_samples else 0

    cd19_present = "CD19" in df.index
    cd19_detected = int(df.loc["CD19"].notna().sum()) if cd19_present else 0

    return {
        "dataset_accession": dataset_accession,
        "assay": protein_modality,
        "n_proteins": int(n_proteins),
        "n_samples": int(n_samples),
        "missing_values_count": missing_vals,
        "missing_fraction": round(missing_vals / total_vals, 6) if total_vals else 0.0,
        "cd19_present": cd19_present,
        "cd19_detected_samples": cd19_detected,
        "qc_passed": bool(n_proteins > 50 and n_samples > 0),
    }
