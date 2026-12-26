"""Phase 49 expanded single-cell antigen escape & baseline AbSeq surface-protein heterogeneity.

Fixes Phase 48's population-column selection on GSE153697 by reporting BOTH real FACS-sorted
hash.ID populations (T1-CD19pos, T1-CD19neg, T2-CD19pos, T2-CD19neg) AND seurat_clusters (0-5),
plus real adult B-ALL PDLTC BD AbSeq single-cell surface protein (GSE302493 ALL-BV).
"""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

SC_PANEL: tuple[str, ...] = (
    "CD19", "CD22", "MS4A1", "CD33", "CD276",
    "CD79A", "CD79B", "CD72", "CD81", "CD38",
    "PAX5", "EBF1", "IKZF1", "ARID5B", "MYB", "MKI67", "CD34", "PROM1", "MME",
)


def _gini(x: np.ndarray) -> float:
    arr = np.asarray(x, dtype=float)
    arr = arr[np.isfinite(arr) & (arr >= 0.0)]
    if arr.size == 0 or float(np.sum(arr)) == 0.0:
        return 0.0
    arr = np.sort(arr)
    n = arr.size
    return float((2.0 * np.sum(np.arange(1, n + 1, dtype=float) * arr) / (n * np.sum(arr))) - (n + 1.0) / n)


def analyze_gse153697_expanded(repo_root: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Quantify escape, co-expression & identity/progenitor states across hash.ID AND clusters (n=1 patient!)."""
    mat_p = repo_root / "data" / "raw" / "geo" / "GSE153697" / "GSE153697_filtered_normalized_expression_matrix.tsv.gz"
    meta_p = repo_root / "data" / "raw" / "geo" / "GSE153697" / "GSE153697_filtered_metadata_matrix.tsv.gz"
    if not (mat_p.exists() and meta_p.exists()):
        return pd.DataFrame(), pd.DataFrame(), {"status": "FILE_MISSING"}

    meta = pd.read_csv(meta_p, sep="\t")
    want = set(SC_PANEL)
    gene_vals: dict[str, np.ndarray] = {}
    with gzip.open(mat_p, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = [c.strip('"') for c in fh.readline().rstrip("\n\r").split("\t")]
        cols = hdr[1:]
        for line in fh:
            tab = line.find("\t")
            if tab < 0:
                continue
            g = line[:tab].strip('"').strip().upper()
            if g in want:
                vals = np.fromstring(line[tab + 1:], sep="\t", dtype=float)
                if vals.size == len(cols):
                    gene_vals[g] = vals
                elif vals.size == len(hdr):
                    gene_vals[g] = vals[1:]

    meta_idx = meta.set_index(meta["ID"].astype(str).str.strip('"'))
    common = [c for c in cols if c in meta_idx.index]
    pos_map = {c: i for i, c in enumerate(cols)}
    cpos = [pos_map[c] for c in common]
    sdf = pd.DataFrame({g: gene_vals[g][cpos] for g in SC_PANEL if g in gene_vals})
    sdf["hash_id"] = meta_idx.loc[common, "hash.ID"].astype(str).to_numpy()
    sdf["seurat_cluster"] = meta_idx.loc[common, "seurat_clusters"].astype(str).to_numpy()

    dist_rows: list[dict[str, Any]] = []
    co_rows: list[dict[str, Any]] = []
    for grp_col, grp_label in [("hash_id", "FACS_HASH_POPULATION"), ("seurat_cluster", "SEURAT_CLUSTER")]:
        for grp_val, gdf in sdf.groupby(grp_col):
            n_c = len(gdf)
            b_id_cols = [g for g in ("CD79A", "CD79B", "PAX5", "EBF1", "CD22", "MS4A1") if g in gdf.columns]
            prog_cols = [g for g in ("CD34", "PROM1", "MME") if g in gdf.columns]
            b_id_mean = float(gdf[b_id_cols].mean(axis=1).mean()) if b_id_cols else np.nan
            prog_mean = float(gdf[prog_cols].mean(axis=1).mean()) if prog_cols else np.nan

            for g in SC_PANEL:
                if g not in gdf.columns:
                    continue
                v = gdf[g].to_numpy(dtype=float)
                dist_rows.append({
                    "dataset_id": "GSE153697",
                    "patient_count": 1,
                    "grouping_type": grp_label,
                    "group_name": str(grp_val),
                    "n_cells": n_c,
                    "gene_symbol": g,
                    "pct_detected_gt0": round(100.0 * float(np.mean(v > 0.0)), 2),
                    "pct_zero_rna_NOT_bio_neg": round(100.0 * float(np.mean(v == 0.0)), 2),
                    "mean_log_norm": round(float(np.mean(v)), 4),
                    "q75_log_norm": round(float(np.percentile(v, 75)), 4),
                    "gini": round(_gini(v), 4),
                    "b_identity_module_mean": round(b_id_mean, 4),
                    "progenitor_module_mean": round(prog_mean, 4),
                    "dropout_caveat": "Zero scRNA transcript count != biologically antigen-negative surface cell (dropout inflates zero %); n=1 patient ONLY!",
                })
            if all(x in gdf.columns for x in ("CD19", "CD22", "MS4A1")):
                c19 = gdf["CD19"].to_numpy() > 0.0
                c22 = gdf["CD22"].to_numpy() > 0.0
                c20 = gdf["MS4A1"].to_numpy() > 0.0
                cd33_pos = (gdf["CD33"].to_numpy() > 0.0) if "CD33" in gdf.columns else np.zeros(n_c, dtype=bool)
                co_rows.append({
                    "dataset_id": "GSE153697",
                    "patient_count": 1,
                    "grouping_type": grp_label,
                    "group_name": str(grp_val),
                    "n_cells": n_c,
                    "pct_cd19_zero": round(100.0 * float(np.mean(~c19)), 2),
                    "pct_cd22_zero": round(100.0 * float(np.mean(~c22)), 2),
                    "pct_ms4a1_zero_or_low": round(100.0 * float(np.mean(gdf["MS4A1"].to_numpy() <= 0.1)), 2),
                    "pct_double_zero_19_22": round(100.0 * float(np.mean((~c19) & (~c22))), 2),
                    "pct_triple_zero_19_22_20": round(100.0 * float(np.mean((~c19) & (~c22) & (~c20))), 2),
                    "pct_cd19_zero_cd22_pos": round(100.0 * float(np.mean((~c19) & c22)), 2),
                    "pct_cd19_zero_cd33_pos": round(100.0 * float(np.mean((~c19) & cd33_pos)), 2),
                    "b_identity_module_mean": round(b_id_mean, 4),
                    "progenitor_module_mean": round(prog_mean, 4),
                    "dropout_caveat": "n=1 patient RNA ONLY; do NOT infer biological double-negative frequency or patient-level significance without surface protein.",
                })

    return pd.DataFrame(dist_rows), pd.DataFrame(co_rows), {
        "status": "OK",
        "patient_count": 1,
        "n_cells": int(len(sdf)),
        "hash_id_counts": sdf["hash_id"].value_counts().to_dict(),
        "cluster_counts": sdf["seurat_cluster"].value_counts().to_dict(),
    }


def analyze_gse302493_abseq_baseline(repo_root: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Analyze real adult B-ALL PDLTC baseline single-cell BD AbSeq (CD19/CD22/CD33/CD38/CD81) + paired RNA."""
    fp = repo_root / "data" / "raw" / "geo" / "phase49" / "GSE302493_ALL-BV_RSEC_MolsPerCell.csv.gz"
    if not fp.exists() or fp.stat().st_size < 10_000_000:
        return pd.DataFrame(), {"status": "FILE_MISSING_OR_INCOMPLETE"}

    # Inspect header first while skipping BD Rhapsody '#' comment lines
    header_line = ""
    skip_rows = 0
    with gzip.open(fp, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                skip_rows += 1
                continue
            header_line = line.rstrip("\n\r")
            break
    all_cols = header_line.split(",")
    want_keys = ("CD19", "CD22", "MS4A1", "CD33", "CD38", "CD81", "CD276", "CD79A", "CD72", "PAX5", "EBF1", "CD44")
    sel_cols = [c for c in all_cols if (c in want_keys) or ("pAbO" in c and any(k in c.upper() for k in ("|CD19|", "|CD22|", "|CD33|", "|CD38|", "|CD81|", "|CD44|", "|CD10|")))]
    if not sel_cols:
        return pd.DataFrame(), {"status": "NO_TARGET_COLS", "sample_cols": all_cols[:20]}

    df = pd.read_csv(fp, skiprows=skip_rows, usecols=sel_cols, low_memory=False)
    n_cells = len(df)
    rows: list[dict[str, Any]] = []
    # Pair ADT pAbO with matching RNA gene where both exist
    for c in sel_cols:
        v = pd.to_numeric(df[c], errors="coerce").dropna().to_numpy(dtype=float)
        if v.size == 0:
            continue
        is_adt = "pAbO" in c
        gene = c.split("|")[1].strip().upper() if is_adt and "|" in c else c.strip().upper()
        rho = np.nan
        if is_adt and gene in df.columns:
            rv = pd.to_numeric(df[gene], errors="coerce").to_numpy(dtype=float)
            av = pd.to_numeric(df[c], errors="coerce").to_numpy(dtype=float)
            ok = np.isfinite(rv) & np.isfinite(av)
            if ok.sum() >= 20 and np.std(rv[ok]) > 0 and np.std(av[ok]) > 0:
                from scipy import stats
                rho = round(float(stats.spearmanr(rv[ok], av[ok]).statistic), 4)
        rows.append({
            "dataset_id": "GSE302493",
            "model": "Adult_B_ALL_PDLTC_BV_untreated",
            "patient_count": 1,
            "n_cells": n_cells,
            "feature_name": c,
            "gene_symbol": gene,
            "modality_category": "C_BASELINE_SURFACE_PROTEIN_ABSEQ" if is_adt else "A_BASELINE_SCRNA_MOLECULES",
            "is_post_treatment_surface": False,
            "pct_nonzero": round(100.0 * float(np.mean(v > 0.0)), 2),
            "mean_mols_per_cell": round(float(np.mean(v)), 3),
            "median_mols_per_cell": round(float(np.median(v)), 3),
            "p90_mols_per_cell": round(float(np.percentile(v, 90)), 3),
            "gini": round(_gini(v), 4),
            "paired_rna_adt_spearman_rho": rho,
            "caveat": "Baseline untreated adult B-ALL PDLTC (n=1 model, NOT post-drug surface restoration!).",
        })
    return pd.DataFrame(rows), {"status": "OK", "n_cells": n_cells, "n_features_extracted": len(rows), "patient_count": 1}
