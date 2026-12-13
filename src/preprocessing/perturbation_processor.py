"""Perturbation dataset preprocessing (GSE130819 CRISPR screen, GSE190841 APA, DepMap CRISPR)."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.preprocessing.gene_identifier_mapper import aggregate_duplicate_genes, clean_gene_identifier
from src.preprocessing.metadata_processor import build_depmap_hematologic_metadata


def process_gse130819_crispr_screen(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process GSE130819 Nalm6 B-ALL genome-wide Brunello CRISPR counts under CART19 selection."""
    cfg = settings or get_settings()
    raw_dir = cfg.raw_data_dir / "geo" / "GSE130819"
    st_path = raw_dir / "GSE130819_short_term_mageck.count.csv.gz"
    lt_path = raw_dir / "GSE130819_long_term_mageck.count.csv.gz"

    out_dir = cfg.processed_data_dir / "perturbation" / "GSE130819"
    out_dir.mkdir(parents=True, exist_ok=True)
    files_written: dict[str, str] = {}
    summary: dict[str, Any] = {}

    if st_path.exists():
        st = pd.read_csv(st_path)
        count_cols = [c for c in st.columns if c not in {"sgRNA", "Gene"}]
        cpm = st[count_cols].div(st[count_cols].sum(axis=0), axis=1) * 1e6
        car_mean = cpm[["S4_d1_P_CAR19_rep1", "S5_d1_P_CAR19_rep2"]].mean(axis=1)
        ntd_mean = cpm[["S6_d1_P_NTD_rep1", "S7_d1_P_NTD_rep2"]].mean(axis=1)
        d0_mean = cpm[["S2_d0_short_term_rep1", "S3_d0_short_term_rep2"]].mean(axis=1)

        st_sgrna = pd.DataFrame(
            {
                "sgRNA": st["sgRNA"],
                "gene_symbol": st["Gene"].astype(str).map(clean_gene_identifier),
                "car19_cpm_mean": car_mean,
                "ntd_cpm_mean": ntd_mean,
                "d0_cpm_mean": d0_mean,
                "log2fc_car19_vs_ntd": np.log2((car_mean + 1.0) / (ntd_mean + 1.0)),
                "log2fc_car19_vs_d0": np.log2((car_mean + 1.0) / (d0_mean + 1.0)),
            }
        )
        st_gene = (
            st_sgrna.groupby("gene_symbol", as_index=False)
            .agg(
                n_sgrnas=("sgRNA", "count"),
                median_log2fc_car19_vs_ntd=("log2fc_car19_vs_ntd", "median"),
                mean_log2fc_car19_vs_ntd=("log2fc_car19_vs_ntd", "mean"),
                median_log2fc_car19_vs_d0=("log2fc_car19_vs_d0", "median"),
            )
            .sort_values("median_log2fc_car19_vs_ntd", ascending=False)
        )
        st_out = out_dir / "GSE130819_short_term_gene_effects.csv"
        st_gene.to_csv(st_out, index=False)
        files_written["short_term_gene_effects"] = str(st_out)
        summary["short_term_genes"] = int(len(st_gene))

    if lt_path.exists():
        lt = pd.read_csv(lt_path)
        count_cols = [c for c in lt.columns if c not in {"sgRNA", "Gene"}]
        cpm = lt[count_cols].div(lt[count_cols].sum(axis=0), axis=1) * 1e6
        car_col = "S9_d36_P_CAR19"
        ctrl_col = "S8_d36_alone"
        d0_col = "S1_d0_long_term"

        lt_sgrna = pd.DataFrame(
            {
                "sgRNA": lt["sgRNA"],
                "gene_symbol": lt["Gene"].astype(str).map(clean_gene_identifier),
                "car19_d36_cpm": cpm[car_col],
                "alone_d36_cpm": cpm[ctrl_col],
                "d0_cpm": cpm[d0_col],
                "log2fc_car19_vs_alone": np.log2((cpm[car_col] + 1.0) / (cpm[ctrl_col] + 1.0)),
                "log2fc_car19_vs_d0": np.log2((cpm[car_col] + 1.0) / (cpm[d0_col] + 1.0)),
            }
        )
        lt_gene = (
            lt_sgrna.groupby("gene_symbol", as_index=False)
            .agg(
                n_sgrnas=("sgRNA", "count"),
                median_log2fc_car19_vs_alone=("log2fc_car19_vs_alone", "median"),
                mean_log2fc_car19_vs_alone=("log2fc_car19_vs_alone", "mean"),
                median_log2fc_car19_vs_d0=("log2fc_car19_vs_d0", "median"),
            )
            .sort_values("median_log2fc_car19_vs_alone", ascending=False)
        )
        lt_out = out_dir / "GSE130819_long_term_gene_effects.csv"
        lt_gene.to_csv(lt_out, index=False)
        files_written["long_term_gene_effects"] = str(lt_out)
        summary["long_term_genes"] = int(len(lt_gene))

    prov = {
        "accession": "GSE130819",
        "processed_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "assay": "pooled_crispr_ko_selection_screen_nalm6_cart19",
        "interpretation_note": (
            "Positive log2FC in CAR19 vs. control indicates sgRNA enrichment (knockout confers CART19 resistance, e.g., CD19 KO); "
            "negative log2FC indicates sgRNA depletion (knockout sensitizes Nalm6 to CART19)."
        ),
        "summary": summary,
        "files": files_written,
    }
    (out_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    return prov


def process_gse190841_mace_apa(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process GSE190841 MACE-seq 3'-UTR PolyA Usage (PAU) quantification (NUDT21 APA dataset)."""
    cfg = settings or get_settings()
    pau_path = cfg.raw_data_dir / "geo" / "GSE190841" / "GSE190841_pau_results.tsv.gz"
    if not pau_path.exists():
        raise FileNotFoundError(f"Missing {pau_path}")

    df = pd.read_csv(pau_path, sep="\t", low_memory=False)
    gene_col = "Gene_Name" if "Gene_Name" in df.columns else "Gene"
    df["gene_symbol"] = df[gene_col].astype(str).map(clean_gene_identifier)

    pau_cols = [c for c in df.columns if str(c).endswith(".PAU") and pd.api.types.is_numeric_dtype(df[c])]
    tpm_cols = [c for c in df.columns if str(c).endswith(".TPM") and pd.api.types.is_numeric_dtype(df[c])]
    value_cols = pau_cols + tpm_cols

    # Add transparent paired delta-PAU (NUDT21_KO - ROSA26_ctrl) per cell line when columns exist
    for prefix, label in (("697", "697"), ("N6", "NALM6"), ("Reh", "REH"), ("TMD", "TMD8")):
        nud_pau, ros_pau = f"{prefix}NUD_quant.PAU", f"{prefix}ROS_quant.PAU"
        nud_tpm, ros_tpm = f"{prefix}NUD_quant.TPM", f"{prefix}ROS_quant.TPM"
        if nud_pau in df.columns and ros_pau in df.columns:
            df[f"delta_pau_{label}_NUD_minus_ROS"] = df[nud_pau] - df[ros_pau]
        if nud_tpm in df.columns and ros_tpm in df.columns:
            df[f"log2fc_tpm_{label}_NUD_vs_ROS"] = np.log2((df[nud_tpm] + 1.0) / (df[ros_tpm] + 1.0))

    out_dir = cfg.processed_data_dir / "perturbation" / "GSE190841"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_parquet = out_dir / "GSE190841_pau_processed.parquet"
    df.to_parquet(out_parquet, index=False)

    cd19_events = df[df["gene_symbol"] == "CD19"].copy()
    cd19_csv = out_dir / "GSE190841_cd19_apa_events.csv"
    cd19_events.to_csv(cd19_csv, index=False)

    panel_genes = {"CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "NUDT21", "ZNF143", "PAX5", "SRSF3", "SPPL3", "CUL1", "CD81"}
    panel_events = df[df["gene_symbol"].isin(panel_genes)].copy()
    panel_csv = out_dir / "GSE190841_target_panel_apa_events.csv"
    panel_events.to_csv(panel_csv, index=False)

    prov = {
        "accession": "GSE190841",
        "processed_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "assay": "mace_seq_3p_utr_polyadenylation_usage_and_tpm",
        "total_apa_events": int(len(df)),
        "unique_genes": int(df["gene_symbol"].nunique()),
        "cd19_apa_events_count": int(len(cd19_events)),
        "target_panel_apa_events_count": int(len(panel_events)),
        "pau_columns": pau_cols,
        "tpm_columns": tpm_cols,
        "numeric_pau_columns": value_cols,
        "limitation": "CD19 has 0 multi-PAS events in the QAPA PAU table; secondary antigens (MS4A1, CD22, CD79A, CD276) and regulators (SPPL3, SRSF3, ZNF143, NUDT21) are quantified.",
        "files": {
            "pau_parquet": str(out_parquet),
            "cd19_apa_csv": str(cd19_csv),
            "target_panel_apa_csv": str(panel_csv),
        },
    }
    (out_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    return prov


def process_depmap_crispr_effect(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process DepMap 24Q4 CRISPRGeneEffect.csv highlighting lymphoid/B-ALL cell lines."""
    cfg = settings or get_settings()
    dm_dir = cfg.raw_data_dir / "depmap_24q4"
    crispr_path = dm_dir / "CRISPRGeneEffect.csv"
    model_path = dm_dir / "Model.csv"

    if not crispr_path.exists() or not model_path.exists():
        raise FileNotFoundError("DepMap CRISPRGeneEffect.csv or Model.csv not found.")

    model_df = pd.read_csv(model_path, low_memory=False)
    meta = build_depmap_hematologic_metadata(model_df)
    crispr = pd.read_csv(crispr_path, index_col=0, low_memory=False)
    crispr.columns = [clean_gene_identifier(c) for c in crispr.columns]
    # Keep genes x cell lines without duplicate symbol collisions
    crispr_t = aggregate_duplicate_genes(crispr.T, axis=0, policy="mean")
    meta_aligned = meta[meta["sample_id"].isin(crispr_t.columns)].copy()

    out_dir = cfg.processed_data_dir / "perturbation" / "DEPMAP_24Q4_CRISPR"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_pq = out_dir / "depmap_crispr_gene_effect.parquet"
    out_meta = out_dir / "depmap_crispr_model_metadata.csv"
    crispr_t.to_parquet(out_pq)
    meta_aligned.to_csv(out_meta, index=False)

    prov = {
        "accession": "DEPMAP_24Q4_PUBLIC",
        "processed_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "assay": "crispr_chronos_gene_effect_fitness",
        "n_genes": int(crispr_t.shape[0]),
        "n_cell_lines": int(crispr_t.shape[1]),
        "n_lymphoid_lines": int(meta_aligned["is_lymphoid_lineage"].sum()),
        "n_b_cell_malignancy_lines": int(meta_aligned["is_b_all_or_b_lymphoma"].sum()),
        "files": {"crispr_parquet": str(out_pq), "model_metadata": str(out_meta)},
    }
    (out_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    return prov
