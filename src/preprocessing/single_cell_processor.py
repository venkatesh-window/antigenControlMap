"""Single-cell RNA-seq and CITE-seq/Abseq preprocessing (GSE153697, GSE309375, GSE283984)."""

from __future__ import annotations

import gzip
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import anndata as ad
import pandas as pd
from scipy import sparse

from config.settings import AppSettings, get_settings
from src.preprocessing.expression_loader import (
    load_10x_h5_anndata,
    load_dense_counts_to_anndata,
)
from src.preprocessing.expression_normalizer import (
    compute_pseudobulk_from_anndata,
    normalize_adt_clr,
    normalize_single_cell_anndata,
)
from src.preprocessing.gene_identifier_mapper import map_gene_index
from src.preprocessing.quality_control import qc_single_cell_anndata


def _save_sc_outputs(
    *,
    out_dir: Path,
    accession: str,
    adata_norm: ad.AnnData,
    raw_pb: pd.DataFrame,
    norm_pb: pd.DataFrame,
    pb_meta: pd.DataFrame,
    qc_report: dict[str, Any],
    provenance: dict[str, Any],
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    h5ad_path = out_dir / f"{accession}_processed.h5ad"
    adata_norm.write_h5ad(h5ad_path, compression="gzip")

    raw_pb_path = out_dir / f"{accession}_pseudobulk_raw_counts.parquet"
    norm_pb_path = out_dir / f"{accession}_pseudobulk_log2cpm.parquet"
    pb_meta_path = out_dir / f"{accession}_pseudobulk_metadata.csv"
    raw_pb.to_parquet(raw_pb_path)
    norm_pb.to_parquet(norm_pb_path)
    pb_meta.to_csv(pb_meta_path, index=False)

    payload = {
        "accession": accession,
        "processed_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "qc": qc_report,
        "provenance": provenance,
        "files": {
            "h5ad": str(h5ad_path),
            "pseudobulk_raw_counts": str(raw_pb_path),
            "pseudobulk_log2cpm": str(norm_pb_path),
            "pseudobulk_metadata": str(pb_meta_path),
        },
    }
    prov_path = out_dir / "provenance.json"
    prov_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    payload["files"]["provenance"] = str(prov_path)
    return payload


def process_gse153697(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process GSE153697 pre/post-CAR-T B-ALL scRNA-seq preserving T1/T2 hash subpopulations."""
    cfg = settings or get_settings()
    raw_dir = cfg.raw_data_dir / "geo" / "GSE153697"
    expr_path = raw_dir / "GSE153697_filtered_raw_expression_matrix.tsv.gz"
    meta_path = raw_dir / "GSE153697_filtered_metadata_matrix.tsv.gz"

    adata = load_dense_counts_to_anndata(
        expr_path,
        metadata_path=meta_path,
        genes_as_rows=True,
        sep="\t",
    )
    mapped_genes, map_stats = map_gene_index(list(adata.var_names))
    adata.var_names = mapped_genes
    adata.var_names_make_unique()

    # Parse timepoint (T1/T2) and FACS/hash CD19 label (CD19pos / CD19neg) from hash.ID
    hash_series = adata.obs["hash.ID"].astype(str)
    adata.obs["time_point"] = hash_series.str.extract(r"^(T\d+)", expand=False)
    adata.obs["sorted_cd19_status"] = hash_series.str.extract(r"-(CD19\w+)$", expand=False)
    adata.obs["patient_id"] = "Patient_Rabilloud_1"

    adata_qc, qc = qc_single_cell_anndata(
        adata,
        dataset_accession="GSE153697",
        min_genes_per_cell=200,
        min_cells_per_gene=3,
        max_pct_mt=20.0,
        apply_filter=True,
    )
    adata_norm, norm_prov = normalize_single_cell_anndata(adata_qc)
    raw_pb, norm_pb, pb_meta, pb_prov = compute_pseudobulk_from_anndata(
        adata_norm,
        group_col="hash.ID",
        min_cells_per_group=10,
    )
    # Annotate pseudobulk metadata cleanly
    pb_meta["time_point"] = pb_meta["pseudobulk_id"].astype(str).str.extract(r"^(T\d+)", expand=False)
    pb_meta["sorted_cd19_status"] = pb_meta["pseudobulk_id"].astype(str).str.extract(r"-(CD19\w+)$", expand=False)
    pb_meta["patient_id"] = "Patient_Rabilloud_1"

    out_dir = cfg.processed_data_dir / "single_cell" / "GSE153697"
    return _save_sc_outputs(
        out_dir=out_dir,
        accession="GSE153697",
        adata_norm=adata_norm,
        raw_pb=raw_pb,
        norm_pb=norm_pb,
        pb_meta=pb_meta,
        qc_report=qc,
        provenance={
            "source_files": [str(expr_path), str(meta_path)],
            "assay": "single_cell_rna_seq_with_hash_pseudobulk",
            "gene_mapping": map_stats,
            "single_cell_normalization": norm_prov,
            "pseudobulk": pb_prov,
            "limitation": "Single B-ALL patient (n=1 donor, 4 sorted hash subpopulations across T1 and T2).",
        },
    )


def _load_gse309375_sample_map(raw_dir: Path) -> pd.DataFrame:
    """Combine sample sheet metadata for GSE309375 CART19 / CART22 cohorts."""
    sheets = sorted(raw_dir.glob("GSE309375_*samplesheet*.csv.gz"))
    frames = []
    for sh in sheets:
        try:
            df = pd.read_csv(sh)
            df["samplesheet_file"] = sh.name
            frames.append(df)
        except Exception:
            continue
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def process_gse309375(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process GSE309375 10x .h5 single-cell samples (CART19 / CART22 B-ALL cohorts)."""
    cfg = settings or get_settings()
    raw_dir = cfg.raw_data_dir / "geo" / "GSE309375"
    h5_files = sorted(raw_dir.glob("GSE309375_*_sample_filtered_feature_bc_matrix.h5"))
    if not h5_files:
        raise FileNotFoundError(f"No 10x .h5 matrices found under {raw_dir}")

    # Load barcode assignments where available (aph7_10, aph8_9, bm3_4, bm9_bm12)
    bc_frames = []
    for bf in sorted(raw_dir.glob("GSE309375_barcode.sampleassignment.*.csv.gz")):
        try:
            bdf = pd.read_csv(bf)
            bdf["assignment_file"] = bf.name
            bc_frames.append(bdf)
        except Exception:
            continue
    sheet_df = _load_gse309375_sample_map(raw_dir)

    adatas: list[ad.AnnData] = []
    sample_summaries: list[dict[str, Any]] = []
    for h5p in h5_files:
        # e.g. GSE309375_APH7_sample_filtered_feature_bc_matrix.h5 -> APH7
        sample_tag = h5p.name.replace("GSE309375_", "").split("_sample_filtered")[0]
        one = load_10x_h5_anndata(h5p, sample_id=sample_tag)
        one.obs["compartment"] = "Peripheral_Blood" if sample_tag.startswith("APH") else "Bone_Marrow"
        one.obs["treatment_cohort"] = "CART22" if sample_tag.startswith("APH") else "CART19"
        adatas.append(one)
        sample_summaries.append({"sample_id": sample_tag, "raw_cells": int(one.n_obs), "file": h5p.name})

    combined = ad.concat(adatas, join="outer", fill_value=0)
    combined.obs_names_make_unique()
    combined.layers["raw_counts"] = combined.X.copy()

    mapped_genes, map_stats = map_gene_index(list(combined.var_names))
    combined.var_names = mapped_genes
    combined.var_names_make_unique()

    adata_qc, qc = qc_single_cell_anndata(
        combined,
        dataset_accession="GSE309375",
        min_genes_per_cell=200,
        min_cells_per_gene=5,
        max_pct_mt=20.0,
        apply_filter=True,
    )
    adata_norm, norm_prov = normalize_single_cell_anndata(adata_qc)
    raw_pb, norm_pb, pb_meta, pb_prov = compute_pseudobulk_from_anndata(
        adata_norm,
        group_col="sample_id",
        min_cells_per_group=20,
    )
    pb_meta["compartment"] = pb_meta["pseudobulk_id"].apply(
        lambda x: "Peripheral_Blood" if str(x).startswith("APH") else "Bone_Marrow"
    )
    pb_meta["treatment_cohort"] = pb_meta["pseudobulk_id"].apply(
        lambda x: "CART22" if str(x).startswith("APH") else "CART19"
    )
    qc["per_sample_raw_counts"] = sample_summaries
    qc["samplesheet_rows"] = int(len(sheet_df))

    out_dir = cfg.processed_data_dir / "single_cell" / "GSE309375"
    return _save_sc_outputs(
        out_dir=out_dir,
        accession="GSE309375",
        adata_norm=adata_norm,
        raw_pb=raw_pb,
        norm_pb=norm_pb,
        pb_meta=pb_meta,
        qc_report=qc,
        provenance={
            "source_files": [str(p) for p in h5_files],
            "assay": "10x_single_cell_rna_seq_pseudobulk",
            "gene_mapping": map_stats,
            "single_cell_normalization": norm_prov,
            "pseudobulk": pb_prov,
            "limitation": (
                "Only 7 standalone .h5 pools (APH7-10, BM4, BM9, BM11) were processed directly; "
                "additional pools (APH1/2/6, BM1/2/5/6/7/8) reside inside the 190 MB RAW.tar, and "
                "patient-level CART19/CART22 treatment assignments require matching multiplexed sample tags."
            ),
        },
    )


def process_gse283984_citeseq(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process GSE283984 BD Rhapsody AbSeq + WTA separating ADT surface proteins from mRNA."""
    cfg = settings or get_settings()
    raw_dir = cfg.raw_data_dir / "geo" / "GSE283984"
    expr_path = raw_dir / "GSE283984_Combined_IGD-Low-Abseq_DBEC_MolsPerCell.csv.gz"
    tags_path = raw_dir / "GSE283984_IGD-Low-Abseq_Sample_Tag_Calls.csv.gz"

    if not expr_path.exists():
        raise FileNotFoundError(f"Missing {expr_path}")

    # Stream in chunks directly into sparse CSR blocks to avoid dense multi-GB RAM spikes
    adt_cols: list[str] = []
    rna_cols: list[str] = []
    cell_ids: list[str] = []
    adt_chunks: list[pd.DataFrame] = []
    rna_chunks: list[sparse.csr_matrix] = []

    for chunk in pd.read_csv(expr_path, comment="#", index_col=0, chunksize=2000, low_memory=False):
        if not adt_cols and not rna_cols:
            adt_cols = [c for c in chunk.columns if "|pAbO" in str(c)]
            rna_cols = [c for c in chunk.columns if c not in adt_cols]
            if not adt_cols:
                raise ValueError("Expected |pAbO antibody-derived tag columns in GSE283984.")
        chunk_idx = chunk.index.astype(str).tolist()
        cell_ids.extend(chunk_idx)
        adt_sub = chunk[adt_cols].apply(pd.to_numeric, errors="coerce")
        adt_sub.index = chunk_idx
        adt_chunks.append(adt_sub)
        rna_chunks.append(sparse.csr_matrix(chunk[rna_cols].to_numpy(dtype="float32")))

    adt_df = pd.concat(adt_chunks, axis=0)
    X_rna = sparse.vstack(rna_chunks, format="csr")

    # Load donor Sample_Tag_Calls
    tags_df = pd.read_csv(tags_path, comment="#", dtype=str)
    tags_df["Cell_Index"] = tags_df["Cell_Index"].astype(str)
    tags_df = tags_df.set_index("Cell_Index")
    aligned_tags = tags_df.reindex(cell_ids)

    # Normalize ADT surface protein separately using CLR
    adt_clr, adt_prov = normalize_adt_clr(adt_df)
    adt_clr["Sample_Tag"] = aligned_tags["Sample_Tag"].values
    adt_clr["Sample_Name"] = aligned_tags["Sample_Name"].values

    # Build sparse AnnData for RNA modality only
    adata_rna = ad.AnnData(X=X_rna)
    adata_rna.obs_names = cell_ids
    mapped_genes, map_stats = map_gene_index(list(rna_cols))
    adata_rna.var_names = mapped_genes
    adata_rna.var_names_make_unique()
    adata_rna.obs["Sample_Tag"] = aligned_tags["Sample_Tag"].astype(str).values
    adata_rna.obs["Sample_Name"] = aligned_tags["Sample_Name"].astype(str).values
    adata_rna.layers["raw_counts"] = adata_rna.X.copy()

    adata_qc, qc = qc_single_cell_anndata(
        adata_rna,
        dataset_accession="GSE283984",
        min_genes_per_cell=150,
        min_cells_per_gene=3,
        max_pct_mt=25.0,
        apply_filter=True,
    )
    adata_norm, norm_prov = normalize_single_cell_anndata(adata_qc)

    # Keep non-multiplet/called donor tags for pseudobulk RNA + surface ADT donor summary
    valid_mask = ~adata_norm.obs["Sample_Name"].isin(["Multiplet", "Undetermined", "nan", "None"])
    if valid_mask.sum() >= 20:
        adata_called = adata_norm[valid_mask].copy()
        raw_pb, norm_pb, pb_meta, pb_prov = compute_pseudobulk_from_anndata(
            adata_called,
            group_col="Sample_Name",
            min_cells_per_group=20,
        )
    else:
        raw_pb, norm_pb, pb_meta, pb_prov = compute_pseudobulk_from_anndata(
            adata_norm,
            group_col="Sample_Tag",
            min_cells_per_group=10,
        )

    adt_donor_summary = (
        adt_clr.groupby("Sample_Name", dropna=False)[adt_cols]
        .agg(["count", "mean", "median"])
    )
    adt_donor_summary.columns = [f"{col}__{stat}" for col, stat in adt_donor_summary.columns]
    adt_donor_summary = adt_donor_summary.reset_index()

    out_dir = cfg.processed_data_dir / "single_cell" / "GSE283984"
    sc_payload = _save_sc_outputs(
        out_dir=out_dir,
        accession="GSE283984",
        adata_norm=adata_norm,
        raw_pb=raw_pb,
        norm_pb=norm_pb,
        pb_meta=pb_meta,
        qc_report=qc,
        provenance={
            "source_files": [str(expr_path), str(tags_path)],
            "assay": "bd_rhapsody_abseq_cite_seq_separated_modalities",
            "adt_features": adt_cols,
            "adt_normalization": adt_prov,
            "gene_mapping": map_stats,
            "single_cell_normalization": norm_prov,
            "pseudobulk": pb_prov,
            "critical_antibody_check": (
                "AbSeq surface panel contains CD21, CD24, CD27, CD38 (4 |pAbO antibodies) only; "
                "surface CD19 protein is NOT directly measured in the AbSeq panel (CD19+ was the pre-sort gate), "
                "while CD19 mRNA is present in the WTA RNA modality."
            ),
        },
    )
    adt_raw_path = out_dir / "GSE283984_adt_raw_molecules.parquet"
    adt_clr_path = out_dir / "GSE283984_adt_clr_normalized.parquet"
    adt_sum_path = out_dir / "GSE283984_adt_donor_summary.csv"
    adt_df.to_parquet(adt_raw_path)
    adt_clr.to_parquet(adt_clr_path)
    adt_donor_summary.to_csv(adt_sum_path, index=False)

    sc_payload["files"]["adt_raw"] = str(adt_raw_path)
    sc_payload["files"]["adt_clr"] = str(adt_clr_path)
    sc_payload["files"]["adt_donor_summary"] = str(adt_sum_path)
    (out_dir / "provenance.json").write_text(
        json.dumps(sc_payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return sc_payload
