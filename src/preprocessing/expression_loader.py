"""Assay-agnostic file loader preserving raw numeric values and missingness across formats."""

from __future__ import annotations

import gzip
import tarfile
from pathlib import Path
from typing import Any

import anndata as ad
import pandas as pd
import scanpy as sc
from scipy import io as scipy_io
from scipy import sparse


def extract_tar_archive(tar_path: Path, extract_dir: Path) -> list[Path]:
    """Safely extract a raw .tar/.tar.gz archive into a staging folder without altering the tarball."""
    if not tar_path.exists():
        raise FileNotFoundError(f"Tar archive not found: {tar_path}")
    extract_dir.mkdir(parents=True, exist_ok=True)
    extracted: list[Path] = []
    with tarfile.open(tar_path, "r:*") as tf:
        base_resolved = extract_dir.resolve()
        for member in tf.getmembers():
            if not member.isfile():
                continue
            target_path = (extract_dir / member.name).resolve()
            if not str(target_path).startswith(str(base_resolved)):
                raise ValueError(f"Unsafe path traversal blocked in archive {tar_path}: {member.name}")
            if not target_path.exists():
                tf.extract(member, path=extract_dir, filter="data")
            extracted.append(target_path)
    return extracted


def load_tabular_matrix(
    path: Path,
    *,
    sep: str | None = None,
    index_col: int | str | None = 0,
    sheet_name: str | int = 0,
    **kwargs: Any,
) -> pd.DataFrame:
    """Load CSV, TSV, TXT, XLSX, or Parquet matrix while strictly preserving missing values."""
    if not path.exists():
        raise FileNotFoundError(f"Tabular dataset file not found: {path}")

    lower_name = path.name.lower()
    if lower_name.endswith((".parquet", ".pq")):
        return pd.read_parquet(path, **kwargs)
    if lower_name.endswith((".xlsx", ".xls")):
        return pd.read_excel(path, sheet_name=sheet_name, index_col=index_col, engine="openpyxl", **kwargs)

    if sep is None:
        if ".tsv" in lower_name or lower_name.endswith((".txt", ".txt.gz")):
            # Probe first line to distinguish tab vs comma in .txt files
            opener = gzip.open if lower_name.endswith(".gz") else open
            with opener(path, "rt", encoding="utf-8", errors="replace") as handle:  # type: ignore[call-overload]
                first_line = handle.readline()
            sep = "\t" if "\t" in first_line else ","
        else:
            sep = ","

    return pd.read_csv(
        path,
        sep=sep,
        index_col=index_col,
        low_memory=False,
        keep_default_na=True,
        **kwargs,
    )


def load_10x_h5_anndata(path: Path, *, sample_id: str | None = None) -> ad.AnnData:
    """Load a 10x Genomics filtered feature-barcode .h5 file into AnnData preserving raw counts."""
    if not path.exists():
        raise FileNotFoundError(f"10x H5 file not found: {path}")
    adata = sc.read_10x_h5(str(path))
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    if sample_id:
        adata.obs["sample_id"] = sample_id
        adata.obs_names = [f"{sample_id}_{bc}" for bc in adata.obs_names]
    adata.layers["raw_counts"] = adata.X.copy()
    return adata


def load_h5ad_anndata(path: Path) -> ad.AnnData:
    """Load an .h5ad AnnData archive."""
    if not path.exists():
        raise FileNotFoundError(f"H5AD file not found: {path}")
    return ad.read_h5ad(path)


def load_mtx_anndata(
    mtx_path: Path,
    *,
    barcodes_path: Path,
    features_path: Path,
    genes_are_rows: bool = True,
) -> ad.AnnData:
    """Load Matrix Market (.mtx/.mtx.gz) counts alongside barcodes and feature tables."""
    for req in (mtx_path, barcodes_path, features_path):
        if not req.exists():
            raise FileNotFoundError(f"MTX component not found: {req}")

    mat = scipy_io.mmread(str(mtx_path))
    if not sparse.issparse(mat):
        mat = sparse.csr_matrix(mat)
    else:
        mat = mat.tocsr()

    barcodes = pd.read_csv(barcodes_path, sep="\t", header=None)
    features = pd.read_csv(features_path, sep="\t", header=None)
    if genes_are_rows:
        mat = mat.T.tocsr()

    obs_names = barcodes.iloc[:, 0].astype(str).tolist()
    var_names = features.iloc[:, 1].astype(str).tolist() if features.shape[1] >= 2 else features.iloc[:, 0].astype(str).tolist()
    adata = ad.AnnData(X=mat)
    adata.obs_names = obs_names
    adata.var_names = var_names
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    adata.layers["raw_counts"] = adata.X.copy()
    return adata


def load_dense_counts_to_anndata(
    matrix_path: Path,
    *,
    metadata_path: Path | None = None,
    genes_as_rows: bool = True,
    sep: str = "\t",
) -> ad.AnnData:
    """Load a dense gene-by-cell or cell-by-gene TSV/CSV matrix into AnnData with raw_counts layer."""
    df = load_tabular_matrix(matrix_path, sep=sep, index_col=0)
    if genes_as_rows:
        df = df.T
    # Preserve float/sparse without coercing NaN to 0
    if df.isna().any().any():
        raise ValueError(
            f"Matrix {matrix_path} contains missing (NaN) entries; refuse to silently coerce missing counts to zero."
        )
    X_sparse = sparse.csr_matrix(df.to_numpy(dtype="float32"))
    adata = ad.AnnData(X=X_sparse)
    adata.obs_names = df.index.astype(str).tolist()
    adata.var_names = df.columns.astype(str).tolist()
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    adata.layers["raw_counts"] = adata.X.copy()

    if metadata_path is not None and metadata_path.exists():
        meta = load_tabular_matrix(metadata_path, index_col=0)
        aligned = meta.reindex(adata.obs_names)
        for col in aligned.columns:
            adata.obs[col] = aligned[col].values

    return adata
