"""Assay-specific bulk RNA-seq preprocessing (GSE191007, GSE153670, GSE255306, DepMap)."""

from __future__ import annotations

import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd

from config.settings import AppSettings, get_settings
from src.data.download_manager import DownloadManager
from src.data.geo_downloader import parse_gsm_brief_soft
from src.preprocessing.expression_loader import extract_tar_archive, load_tabular_matrix
from src.preprocessing.expression_normalizer import normalize_bulk_counts
from src.preprocessing.gene_identifier_mapper import (
    DEPMAP_COL_RE,
    aggregate_duplicate_genes,
    map_gene_index,
)
from src.preprocessing.metadata_processor import (
    build_depmap_hematologic_metadata,
    parse_gse153670_metadata,
    parse_gse191007_sample_labels,
    parse_gse255306_metadata,
)
from src.preprocessing.quality_control import qc_bulk_expression

NCBI_GENE_INFO_URL = "https://ftp.ncbi.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"


def _write_processed_bulk_bundle(
    *,
    out_dir: Path,
    accession: str,
    raw_counts: pd.DataFrame | None,
    normalized_expr: pd.DataFrame,
    sample_meta: pd.DataFrame,
    qc_report: dict[str, Any],
    provenance: dict[str, Any],
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    files_written: dict[str, str] = {}

    if raw_counts is not None:
        raw_p = out_dir / "raw_counts.parquet"
        raw_counts.to_parquet(raw_p)
        files_written["raw_counts"] = str(raw_p)

    norm_p = out_dir / "normalized_expression.parquet"
    normalized_expr.to_parquet(norm_p)
    files_written["normalized_expression"] = str(norm_p)

    meta_p = out_dir / "sample_metadata.csv"
    sample_meta.to_csv(meta_p, index=False)
    files_written["sample_metadata"] = str(meta_p)

    prov_payload = {
        "accession": accession,
        "processed_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "qc": qc_report,
        "provenance": provenance,
        "files": files_written,
    }
    prov_p = out_dir / "provenance.json"
    prov_p.write_text(json.dumps(prov_payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    files_written["provenance"] = str(prov_p)
    return prov_payload


def process_gse191007(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process GSE191007 bulk RNA-seq raw counts (Reh, NALM6, 697, HG3, TMD8 CRISPR KO)."""
    cfg = settings or get_settings()
    raw_file = cfg.raw_data_dir / "geo" / "GSE191007" / "GSE191007_Bulk_RNAseq_raw_counts_matrix.csv.gz"
    gsm_brief = cfg.raw_data_dir / "geo" / "GSE191007" / "GSE191007_samples_brief.soft.txt"
    df = load_tabular_matrix(raw_file, sep=",", index_col=0)
    df.index = df.index.astype(str)

    # Map & aggregate genes cleanly while preserving raw counts
    mapped_genes, map_stats = map_gene_index(list(df.index))
    df.index = mapped_genes
    raw_counts = aggregate_duplicate_genes(df, axis=0, policy="sum")

    norm_expr, norm_prov = normalize_bulk_counts(raw_counts)
    sample_meta = parse_gse191007_sample_labels(list(raw_counts.columns), gsm_brief)
    qc = qc_bulk_expression(raw_counts, dataset_accession="GSE191007")

    out_dir = cfg.processed_data_dir / "expression" / "GSE191007"
    return _write_processed_bulk_bundle(
        out_dir=out_dir,
        accession="GSE191007",
        raw_counts=raw_counts,
        normalized_expr=norm_expr,
        sample_meta=sample_meta,
        qc_report=qc,
        provenance={
            "source_file": str(raw_file),
            "assay": "bulk_rna_seq_raw_counts",
            "gene_mapping": map_stats,
            "normalization": norm_prov,
        },
    )


def process_gse153670(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process GSE153670 ENSIGN/ELIANA pre-CART19 patient bone marrow RNA-seq count matrix."""
    cfg = settings or get_settings()
    xlsx_path = cfg.raw_data_dir / "geo" / "GSE153670" / "GSE153670_Tisagenlecleucel_patient_RNAseq_Count_matrix.xlsx"
    gsm_brief = cfg.raw_data_dir / "geo" / "GSE153670" / "GSE153670_samples_brief.soft.txt"

    raw_sheet = pd.read_excel(xlsx_path, sheet_name=0, engine="openpyxl")
    first_col = raw_sheet.columns[0]

    # Row 0 holds clinical response labels ('CR' / 'NR')
    response_row = raw_sheet.iloc[0]
    counts_df = raw_sheet.iloc[1:].copy()
    counts_df = counts_df.set_index(first_col)
    counts_df.index = counts_df.index.astype(str)
    counts_df.columns = [f"Patient_{str(c)}" for c in counts_df.columns]
    counts_df = counts_df.apply(pd.to_numeric, errors="raise")

    mapped_genes, map_stats = map_gene_index(list(counts_df.index))
    counts_df.index = mapped_genes
    raw_counts = aggregate_duplicate_genes(counts_df, axis=0, policy="sum")

    norm_expr, norm_prov = normalize_bulk_counts(raw_counts)

    # Build metadata directly from Row 0 clinical outcome row + GSM brief info
    sample_meta = parse_gse153670_metadata(list(raw_counts.columns), gsm_brief)
    orig_cols = list(raw_sheet.columns[1:])
    sheet_outcomes = [str(response_row[c]).strip().upper() for c in orig_cols]
    sample_meta["response_group"] = [
        ("CR" if val == "CR" else ("NR" if val == "NR" else None)) for val in sheet_outcomes
    ]
    sample_meta["original_column_id"] = [str(c) for c in orig_cols]

    qc = qc_bulk_expression(raw_counts, dataset_accession="GSE153670")
    out_dir = cfg.processed_data_dir / "expression" / "GSE153670"
    return _write_processed_bulk_bundle(
        out_dir=out_dir,
        accession="GSE153670",
        raw_counts=raw_counts,
        normalized_expr=norm_expr,
        sample_meta=sample_meta,
        qc_report=qc,
        provenance={
            "source_file": str(xlsx_path),
            "assay": "bulk_rna_seq_raw_counts",
            "clinical_labels_source": "Excel sheet row 0 ('Disease response: CR vs NR')",
            "gene_mapping": map_stats,
            "normalization": norm_prov,
        },
    )


def _get_gene_id_maps(cfg: AppSettings) -> tuple[dict[str, str], dict[str, str], str]:
    """Load Entrez->Symbol and Ensembl->Symbol maps from NCBI Homo_sapiens.gene_info.gz."""
    ref_dir = cfg.raw_data_dir / "reference"
    gene_info_gz = ref_dir / "Homo_sapiens.gene_info.gz"
    if not gene_info_gz.exists():
        dm = DownloadManager(settings=cfg, max_file_size_mb=50, timeout_seconds=60)
        dm.download_file(
            dataset_accession="NCBI_GENE_INFO",
            url=NCBI_GENE_INFO_URL,
            destination=gene_info_gz,
            notes="Official NCBI Homo sapiens Entrez-to-HGNC symbol reference table",
        )
    if gene_info_gz.exists() and gene_info_gz.stat().st_size > 0:
        gi = pd.read_csv(
            gene_info_gz,
            sep="\t",
            usecols=["GeneID", "Symbol", "dbXrefs"],
            dtype={"GeneID": str, "Symbol": str, "dbXrefs": str},
            low_memory=False,
        )
        entrez_map = dict(zip(gi["GeneID"].astype(str), gi["Symbol"].astype(str).str.upper()))
        ensg_map: dict[str, str] = {}
        ensg_pat = re.compile(r"Ensembl:(ENSG\d+)", re.IGNORECASE)
        for sym, xrefs in zip(gi["Symbol"].fillna(""), gi["dbXrefs"].fillna("")):
            sym_u = str(sym).strip().upper()
            if not sym_u or not xrefs:
                continue
            for ensg in ensg_pat.findall(str(xrefs)):
                ensg_map.setdefault(ensg.upper(), sym_u)
        return entrez_map, ensg_map, str(gene_info_gz)

    # Fallback: parse SYMBOL (ENTREZ) from DepMap expression header if present
    depmap_expr = cfg.raw_data_dir / "depmap_24q4" / "OmicsExpressionProteinCodingGenesTPMLogp1.csv"
    if depmap_expr.exists():
        cols = pd.read_csv(depmap_expr, nrows=0).columns[1:]
        mapping = {}
        for col in cols:
            m = DEPMAP_COL_RE.match(str(col))
            if m:
                mapping[m.group(2)] = m.group(1).strip().upper()
        return mapping, {}, str(depmap_expr)

    return {}, {}, "unavailable"


def process_gse255306(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process GSE255306 REH parental vs. CD19-immunotoxin-resistant bulk RNA-seq counts."""
    cfg = settings or get_settings()
    tar_path = cfg.raw_data_dir / "geo" / "GSE255306" / "GSE255306_RAW.tar"
    extract_dir = cfg.raw_data_dir / "geo" / "GSE255306" / "extracted"
    gsm_brief = cfg.raw_data_dir / "geo" / "GSE255306" / "GSE255306_samples_brief.soft.txt"

    extracted = extract_tar_archive(tar_path, extract_dir)
    count_files = sorted(p for p in extracted if "counts" in p.name.lower())
    if not count_files:
        raise FileNotFoundError(f"No *.counts.gz files extracted from {tar_path}")

    series_by_sample: dict[str, pd.Series] = {}
    for cf in count_files:
        sample_name = re.sub(r"\.counts(\.gz)?$", "", cf.name, flags=re.IGNORECASE)
        df_s = pd.read_csv(cf, sep="\t", header=None, names=["gene_id", "count"], dtype={"gene_id": str})
        df_s = df_s[~df_s["gene_id"].str.startswith("__")]  # drop HTSeq summary rows if any
        series_by_sample[sample_name] = df_s.set_index("gene_id")["count"].astype("float64")

    raw_ids_df = pd.DataFrame(series_by_sample)
    entrez_map, ensg_map, map_source = _get_gene_id_maps(cfg)

    pre_mapped: list[str] = []
    for raw_id in raw_ids_df.index:
        rid = str(raw_id).strip()
        if rid.upper().startswith("ENSG"):
            pre_mapped.append(rid)
        elif rid.isdigit():
            pre_mapped.append(entrez_map.get(rid, f"NUMERIC_{rid}"))
        else:
            pre_mapped.append(rid)

    mapped_genes, sym_stats = map_gene_index(pre_mapped, ensembl_to_symbol=ensg_map, duplicate_policy="sum")
    raw_ids_df.index = mapped_genes
    raw_counts = aggregate_duplicate_genes(raw_ids_df, axis=0, policy="sum")

    norm_expr, norm_prov = normalize_bulk_counts(raw_counts)
    sample_meta = parse_gse255306_metadata(list(raw_counts.columns), gsm_brief)
    qc = qc_bulk_expression(raw_counts, dataset_accession="GSE255306")

    out_dir = cfg.processed_data_dir / "expression" / "GSE255306"
    return _write_processed_bulk_bundle(
        out_dir=out_dir,
        accession="GSE255306",
        raw_counts=raw_counts,
        normalized_expr=norm_expr,
        sample_meta=sample_meta,
        qc_report=qc,
        provenance={
            "source_file": str(tar_path),
            "assay": "bulk_rna_seq_raw_counts",
            "id_mapping_source": map_source,
            "gene_mapping": sym_stats,
            "normalization": norm_prov,
            "limitation": "Only n=2 biological samples (1 parental REH, 1 resistant REH); descriptive fold-change only, no replicate-based p-value.",
        },
    )


def process_depmap_expression(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process DepMap 24Q4 log2(TPM+1) expression alongside Model.csv and hotspot/damaging mutations."""
    cfg = settings or get_settings()
    dm_dir = cfg.raw_data_dir / "depmap_24q4"
    model_path = dm_dir / "Model.csv"
    expr_path = dm_dir / "OmicsExpressionProteinCodingGenesTPMLogp1.csv"
    hotspot_path = dm_dir / "OmicsSomaticMutationsMatrixHotspot.csv"
    damaging_path = dm_dir / "OmicsSomaticMutationsMatrixDamaging.csv"

    if not model_path.exists() or not expr_path.exists():
        raise FileNotFoundError("Required DepMap Model.csv or OmicsExpressionProteinCodingGenesTPMLogp1.csv missing.")

    model_df = pd.read_csv(model_path, low_memory=False)
    sample_meta = build_depmap_hematologic_metadata(model_df)

    # DepMap matrix is cell_lines (rows) x genes (cols) already in log2(TPM + 1)
    expr_raw = pd.read_csv(expr_path, index_col=0, low_memory=False)
    mapped_cols, map_stats = map_gene_index(list(expr_raw.columns))
    expr_raw.columns = mapped_cols
    expr_clean = aggregate_duplicate_genes(expr_raw, axis=1, policy="mean")
    # Transpose to genes x samples to align with bulk convention while keeping TPM log2 units explicit
    genes_by_lines = expr_clean.T

    # Attach CD19 hotspot / damaging mutation flags to sample metadata when available
    for label, m_path in [("cd19_hotspot_mutation", hotspot_path), ("cd19_damaging_mutation", damaging_path)]:
        if m_path.exists():
            mut_hdr = pd.read_csv(m_path, nrows=0).columns
            cd19_col = next((c for c in mut_hdr if str(c).startswith("CD19 ")), None)
            if cd19_col:
                mut_s = pd.read_csv(m_path, usecols=[mut_hdr[0], cd19_col], index_col=0)[cd19_col]
                sample_meta[label] = sample_meta["sample_id"].map(mut_s)
            else:
                sample_meta[label] = pd.NA
        else:
            sample_meta[label] = pd.NA

    # Align sample metadata to expression columns
    sample_meta = sample_meta[sample_meta["sample_id"].isin(genes_by_lines.columns)].copy()
    qc = qc_bulk_expression(genes_by_lines, dataset_accession="DEPMAP_24Q4_PUBLIC")

    out_dir = cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC"
    return _write_processed_bulk_bundle(
        out_dir=out_dir,
        accession="DEPMAP_24Q4_PUBLIC",
        raw_counts=None,
        normalized_expr=genes_by_lines,
        sample_meta=sample_meta,
        qc_report=qc,
        provenance={
            "source_files": [str(model_path), str(expr_path)],
            "assay": "bulk_rna_seq_log2_tpm_plus1",
            "gene_mapping": map_stats,
            "normalization": {
                "normalization_method": "Preserved original DepMap log2(TPM + 1) without re-normalizing.",
                "raw_counts_preserved": False,
            },
        },
    )
