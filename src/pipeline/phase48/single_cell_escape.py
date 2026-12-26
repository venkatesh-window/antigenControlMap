"""Phase 48 single-cell antigen-distribution & escape heterogeneity analysis.

Quantifies negative fractions, double-negative subpopulations, CV, and Gini heterogeneity
in real single-cell matrices (GSE153697) alongside Mendeley pre/relapse RNA-AbSeq decoupling
and GSE255306 adaptive immunotoxin resistance -- never averages away antigen-negative clones.
"""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ESCAPE_GENES: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276", "PAX5", "EBF1", "IKZF1")


def _gini(x: np.ndarray) -> float:
    arr = np.asarray(x, dtype=float)
    arr = arr[np.isfinite(arr) & (arr >= 0.0)]
    if arr.size == 0 or float(np.sum(arr)) == 0.0:
        return 0.0
    arr = np.sort(arr)
    n = arr.size
    idx = np.arange(1, n + 1, dtype=float)
    return float((2.0 * np.sum(idx * arr) / (n * np.sum(arr))) - (n + 1.0) / n)


def analyze_gse153697_single_cell_escape(repo_root: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Compute real cell-level antigen-negative & double-negative subpopulation fractions in GSE153697."""
    mat_p = repo_root / "data" / "raw" / "geo" / "GSE153697" / "GSE153697_filtered_normalized_expression_matrix.tsv.gz"
    meta_p = repo_root / "data" / "raw" / "geo" / "GSE153697" / "GSE153697_filtered_metadata_matrix.tsv.gz"
    if not (mat_p.exists() and meta_p.exists()):
        return pd.DataFrame(), pd.DataFrame(), {"status": "FILE_MISSING"}

    meta = pd.read_csv(meta_p, sep="\t")
    # Identify barcode and population columns dynamically
    b_col = meta.columns[0]
    pop_col = next((c for c in meta.columns if any(k in c.lower() for k in ("pop", "group", "type", "cluster", "sample"))), meta.columns[1])

    want = set(ESCAPE_GENES)
    gene_vals: dict[str, np.ndarray] = {}
    cols: list[str] = []
    with gzip.open(mat_p, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = fh.readline().rstrip("\n\r").split("\t")
        # Handle leading gene column name or empty
        cols = [c.strip('"') for c in hdr[1:]] if len(hdr) > 10 else [c.strip('"') for c in hdr]
        for line in fh:
            first_tab = line.find("\t")
            if first_tab < 0:
                continue
            g = line[:first_tab].strip('"').strip().upper()
            if g in want:
                vals = np.fromstring(line[first_tab + 1:], sep="\t", dtype=float)
                if vals.size == len(cols):
                    gene_vals[g] = vals
                elif vals.size == len(hdr):
                    gene_vals[g] = vals[1:]

    if not gene_vals:
        return pd.DataFrame(), pd.DataFrame(), {"status": "NO_GENES_FOUND"}

    # Align metadata rows to matrix columns
    meta_idx = meta.set_index(meta[b_col].astype(str).str.strip('"'))
    common_cells = [c for c in cols if c in meta_idx.index]
    if not common_cells:
        # Try replacing '.' / '-' mismatch
        norm_map = {k.replace(".", "-"): k for k in meta_idx.index}
        pairs = [(c, norm_map[c.replace(".", "-")]) for c in cols if c.replace(".", "-") in norm_map]
        col_pos = [cols.index(a) for a, _ in pairs]
        pops = meta_idx.loc[[b for _, b in pairs], pop_col].astype(str).to_numpy()
    else:
        col_pos = [cols.index(c) for c in common_cells]
        pops = meta_idx.loc[common_cells, pop_col].astype(str).to_numpy()

    sub_df = pd.DataFrame({g: gene_vals[g][col_pos] for g in ESCAPE_GENES if g in gene_vals})
    sub_df["population"] = pops

    dist_rows: list[dict[str, Any]] = []
    co_rows: list[dict[str, Any]] = []
    for pop_name, gdf in sub_df.groupby("population"):
        n_c = len(gdf)
        for g in ESCAPE_GENES:
            if g not in gdf.columns:
                continue
            v = gdf[g].to_numpy(dtype=float)
            pos = v > 0.0
            mean_v = float(np.mean(v))
            sd_v = float(np.std(v, ddof=1)) if n_c > 1 else 0.0
            dist_rows.append({
                "dataset_id": "GSE153697",
                "population": str(pop_name),
                "n_cells": n_c,
                "gene_symbol": g,
                "pct_positive_gt0": round(100.0 * float(np.mean(pos)), 2),
                "pct_negative_eq0": round(100.0 * float(np.mean(~pos)), 2),
                "mean_norm_expr": round(mean_v, 4),
                "median_norm_expr": round(float(np.median(v)), 4),
                "q75_norm_expr": round(float(np.percentile(v, 75)), 4),
                "cv": round(sd_v / mean_v, 4) if mean_v > 0 else np.nan,
                "gini": round(_gini(v), 4),
                "caveat": "n=1 patient only (scRNA-seq dropout inflates %==0; NOT surface protein!).",
            })
        if "CD19" in gdf.columns and "CD22" in gdf.columns and "MS4A1" in gdf.columns:
            c19 = gdf["CD19"].to_numpy() > 0.0
            c22 = gdf["CD22"].to_numpy() > 0.0
            c20 = gdf["MS4A1"].to_numpy() > 0.0
            co_rows.append({
                "dataset_id": "GSE153697",
                "population": str(pop_name),
                "n_cells": n_c,
                "pct_cd19_neg_cd22_neg": round(100.0 * float(np.mean((~c19) & (~c22))), 2),
                "pct_cd19_neg_cd22_pos": round(100.0 * float(np.mean((~c19) & c22)), 2),
                "pct_cd19_neg_ms4a1_pos": round(100.0 * float(np.mean((~c19) & c20)), 2),
                "pct_triple_neg_19_22_20": round(100.0 * float(np.mean((~c19) & (~c22) & (~c20))), 2),
                "pct_all_three_pos": round(100.0 * float(np.mean(c19 & c22 & c20)), 2),
                "caveat": "n=1 patient RNA only; scRNA dropout exaggerates triple-negative counts.",
            })

    return pd.DataFrame(dist_rows), pd.DataFrame(co_rows), {
        "status": "OK",
        "n_cells_aligned": int(len(sub_df)),
        "populations": sub_df["population"].value_counts().to_dict(),
        "patient_count": 1,
    }


def load_mendeley_and_gse255306_escape_summary(repo_root: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load real pre/relapse RNA-vs-AbSeq decoupling & REH immunotoxin-resistance contrast."""
    m_p = repo_root / "reports" / "phase14" / "mendeley_pre_vs_relapse_pairs.csv"
    m_df = pd.read_csv(m_p) if m_p.exists() else pd.DataFrame()

    g255_e = repo_root / "data" / "processed" / "expression" / "GSE255306" / "normalized_expression.parquet"
    g255_rows: list[dict[str, Any]] = []
    if g255_e.exists():
        e = pd.read_parquet(g255_e)
        res_col = [c for c in e.columns if "Resistant" in c][0]
        par_col = [c for c in e.columns if "Parental" in c][0]
        for g in ESCAPE_GENES:
            if g in e.index:
                vr = float(e.loc[g, res_col])
                vp = float(e.loc[g, par_col])
                g255_rows.append({
                    "dataset_id": "GSE255306",
                    "model": "REH_CD19_immunotoxin_resistant_vs_parental",
                    "target_gene": g,
                    "parental_log2": round(vp, 4),
                    "resistant_log2": round(vr, 4),
                    "delta_resistant_minus_parental": round(vr - vp, 4),
                    "n_bio_reps_per_arm": 1,
                    "statistical_test": "NONE_N1_VS_1_EXPLORATORY_ONLY",
                })
    return m_df, pd.DataFrame(g255_rows)
