"""Perturbation analysis on GSE191007, GSE190841, GSE130819, and DepMap CRISPR."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.baseline.statistical_utils import benjamini_hochberg_fdr, two_group_comparison

PRIORITY_GENES = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "NUDT21", "ZNF143", "PAX5", "SRSF3", "SPPL3", "CUL1", "CD81", "EBF1", "CD58"]


def analyze_gse191007_perturbations(settings: AppSettings | None = None) -> pd.DataFrame:
    """Quantify per-cell-line and pooled CD19/antigen shifts upon NUDT21 and ZNF143 CRISPR KO."""
    cfg = settings or get_settings()
    expr_p = cfg.processed_data_dir / "expression" / "GSE191007" / "normalized_expression.parquet"
    meta_p = cfg.processed_data_dir / "expression" / "GSE191007" / "sample_metadata.csv"
    if not expr_p.exists() or not meta_p.exists():
        return pd.DataFrame()

    expr = pd.read_parquet(expr_p)
    meta = pd.read_csv(meta_p)
    rows: list[dict[str, Any]] = []

    contexts = [("ALL_CELL_LINES", meta)] + [
        (str(cl), sub) for cl, sub in meta.groupby("cell_type_or_line")
    ]
    for ctx_name, sub_meta in contexts:
        rosa_ids = sub_meta[sub_meta["perturbation_target"] == "ROSA26 (control)"]["sample_id"].astype(str).tolist()
        for target in ("NUDT21", "ZNF143"):
            ko_ids = sub_meta[sub_meta["perturbation_target"] == target]["sample_id"].astype(str).tolist()
            if not rosa_ids or not ko_ids:
                continue
            for ag in ("CD19", "CD22", "MS4A1", "CD79A", "CD72"):
                if ag not in expr.index:
                    continue
                stat = two_group_comparison(expr.loc[ag, ko_ids].to_numpy(), expr.loc[ag, rosa_ids].to_numpy())
                lfc = stat["log2_fc_a_vs_b"]
                direction = "increases_RNA" if lfc > 0 else ("decreases_RNA" if lfc < 0 else "no_change")
                rows.append(
                    {
                        "dataset_accession": "GSE191007",
                        "cell_context": ctx_name,
                        "perturbation": f"sg{target}_vs_sgROSA",
                        "perturbation_target": target,
                        "target_antigen": ag,
                        "measurement_scope": "Bulk RNA-seq log2(CPM+1) (not surface protein)",
                        "direction": direction,
                        **stat,
                    }
                )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["adj_p_value"] = benjamini_hochberg_fdr(out["welch_p_value"].to_numpy())
    return out


def analyze_gse130819_crispr_screen(settings: AppSettings | None = None) -> pd.DataFrame:
    """Summarize Nalm6 Brunello CRISPR screen resistance/sensitivity effects under CART19."""
    cfg = settings or get_settings()
    p_dir = cfg.processed_data_dir / "perturbation" / "GSE130819"
    frames: list[pd.DataFrame] = []

    for label, fname, lfc_col in [
        ("Nalm6_short_term_d1_CAR19_vs_NTD", "GSE130819_short_term_gene_effects.csv", "median_log2fc_car19_vs_ntd"),
        ("Nalm6_long_term_d36_CAR19_vs_alone", "GSE130819_long_term_gene_effects.csv", "median_log2fc_car19_vs_alone"),
    ]:
        fp = p_dir / fname
        if not fp.exists():
            continue
        df = pd.read_csv(fp)
        df["rank_resistance"] = df[lfc_col].rank(ascending=False, method="min").astype(int)
        df["total_genes"] = int(len(df))
        sub = df[df["gene_symbol"].isin(PRIORITY_GENES)].copy()
        sub["screen_arm"] = label
        sub["primary_log2fc"] = sub[lfc_col]
        frames.append(
            sub[["screen_arm", "gene_symbol", "n_sgrnas", "primary_log2fc", "rank_resistance", "total_genes"]]
        )

    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def analyze_gse190841_apa(settings: AppSettings | None = None) -> pd.DataFrame:
    """Extract target antigen & regulator 3'-UTR PolyA Usage (PAU) measurements from GSE190841."""
    cfg = settings or get_settings()
    panel_csv = cfg.processed_data_dir / "perturbation" / "GSE190841" / "GSE190841_target_panel_apa_events.csv"
    if panel_csv.exists():
        return pd.read_csv(panel_csv)
    cd19_csv = cfg.processed_data_dir / "perturbation" / "GSE190841" / "GSE190841_cd19_apa_events.csv"
    if not cd19_csv.exists():
        return pd.DataFrame()
    return pd.read_csv(cd19_csv)


def analyze_depmap_essentiality(settings: AppSettings | None = None) -> pd.DataFrame:
    """Summarize DepMap 24Q4 Chronos CRISPR essentiality in B-ALL/lymphoid vs all lines."""
    cfg = settings or get_settings()
    pq = cfg.processed_data_dir / "perturbation" / "DEPMAP_24Q4_CRISPR" / "depmap_crispr_gene_effect.parquet"
    meta_p = cfg.processed_data_dir / "perturbation" / "DEPMAP_24Q4_CRISPR" / "depmap_crispr_model_metadata.csv"
    if not pq.exists() or not meta_p.exists():
        return pd.DataFrame()

    crispr = pd.read_parquet(pq)
    if crispr.index.has_duplicates:
        crispr = crispr.groupby(level=0).mean()
    meta = pd.read_csv(meta_p, low_memory=False)
    b_ids = [c for c in meta[meta["is_b_all_or_b_lymphoma"] == True]["sample_id"].astype(str) if c in crispr.columns]  # noqa: E712
    lymph_ids = [c for c in meta[meta["is_lymphoid_lineage"] == True]["sample_id"].astype(str) if c in crispr.columns]  # noqa: E712

    rows: list[dict[str, Any]] = []
    for gene in PRIORITY_GENES:
        if gene not in crispr.index:
            continue
        all_vals = crispr.loc[gene].dropna().astype("float64")
        lymph_vals = crispr.loc[gene, lymph_ids].dropna().astype("float64") if lymph_ids else pd.Series(dtype="float64")
        b_vals = crispr.loc[gene, b_ids].dropna().astype("float64") if b_ids else pd.Series(dtype="float64")
        rows.append(
            {
                "gene_symbol": gene,
                "n_all_lines": int(len(all_vals)),
                "median_chronos_all": float(all_vals.median()) if len(all_vals) else float("nan"),
                "n_lymphoid_lines": int(len(lymph_vals)),
                "median_chronos_lymphoid": float(lymph_vals.median()) if len(lymph_vals) else float("nan"),
                "n_b_cell_lines": int(len(b_vals)),
                "median_chronos_b_cell": float(b_vals.median()) if len(b_vals) else float("nan"),
                "pan_essential_flag": bool(len(all_vals) and float(all_vals.median()) < -0.5),
            }
        )
    return pd.DataFrame(rows)
