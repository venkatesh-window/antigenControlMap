"""Proteomics and Human Protein Atlas processing strictly separating total vs. surface protein."""

from __future__ import annotations

import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.data.proteomics_downloader import HPA_TARGET_GENES
from src.preprocessing.gene_identifier_mapper import aggregate_duplicate_genes, clean_gene_identifier
from src.preprocessing.quality_control import qc_proteomics_matrix


def process_ccle_total_proteomics(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process CCLE 2020 TMT-MS3 whole-cell lysate proteomics (strictly TOTAL PROTEIN)."""
    cfg = settings or get_settings()
    raw_path = cfg.raw_data_dir / "proteomics" / "CCLE_PROTEOMICS_2020" / "protein_quant_current_normalized.csv.gz"
    if not raw_path.exists():
        raise FileNotFoundError(f"Missing CCLE proteomics file: {raw_path}")

    df = pd.read_csv(raw_path, low_memory=False)
    # Identify sample quantification columns (format: CELLLINE_TISSUE_TenPxNN)
    tenpx_sample_cols = [c for c in df.columns if "_TenPx" in str(c) and not str(c).endswith("_Peptides")]
    # Clean cell-line name prefix before _TenPxNN
    clean_sample_names = [re.sub(r"_TenPx\d+$", "", str(c)) for c in tenpx_sample_cols]

    sub = df[["Gene_Symbol"] + tenpx_sample_cols].copy()
    sub = sub[sub["Gene_Symbol"].notna() & (sub["Gene_Symbol"].astype(str).str.strip() != "")]
    sub["gene_symbol"] = sub["Gene_Symbol"].astype(str).map(clean_gene_identifier)
    sub = sub.set_index("gene_symbol")[tenpx_sample_cols]
    sub.columns = clean_sample_names
    # Aggregate duplicate genes or duplicate TenPx cell lines cleanly by mean (preserving NaNs)
    prot_genes = aggregate_duplicate_genes(sub, axis=0, policy="mean")
    prot_matrix = aggregate_duplicate_genes(prot_genes, axis=1, policy="mean")

    qc = qc_proteomics_matrix(
        prot_matrix,
        dataset_accession="CCLE_PROTEOMICS_2020",
        protein_modality="total_cell_lysate_tmt_ms3_protein",
    )

    out_dir = cfg.processed_data_dir / "protein" / "CCLE_PROTEOMICS_2020"
    out_dir.mkdir(parents=True, exist_ok=True)
    pq_path = out_dir / "ccle_total_protein_normalized.parquet"
    prot_matrix.to_parquet(pq_path)

    meta_df = pd.DataFrame(
        {
            "sample_id": prot_matrix.columns,
            "stripped_cell_line": [str(s).split("_")[0] for s in prot_matrix.columns],
            "tissue_tag": ["_".join(str(s).split("_")[1:]) if "_" in str(s) else "" for s in prot_matrix.columns],
            "protein_measurement_scope": "total_whole_cell_lysate",
        }
    )
    meta_path = out_dir / "ccle_protein_sample_metadata.csv"
    meta_df.to_csv(meta_path, index=False)

    prov = {
        "accession": "CCLE_PROTEOMICS_2020",
        "processed_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "protein_measurement_scope": "TOTAL_CELL_LYSATE_ONLY",
        "surface_inference_allowed": False,
        "qc": qc,
        "files": {"protein_parquet": str(pq_path), "sample_metadata": str(meta_path)},
    }
    (out_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    return prov


def process_pride_pxd016800_surfaceome(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process PRIDE PXD016800 biotin N-glycosite cell-surface proteomics (surfaceome)."""
    cfg = settings or get_settings()
    raw_path = cfg.raw_data_dir / "proteomics" / "PXD016800" / "proteinGroups-surfaceome.txt"
    if not raw_path.exists():
        raise FileNotFoundError(f"Missing PRIDE PXD016800 surfaceome file: {raw_path}")

    df = pd.read_csv(raw_path, sep="\t", low_memory=False)
    # Standard MaxQuant artifact filtering
    for flag_col in ("Reverse", "Potential contaminant", "Only identified by site"):
        if flag_col in df.columns:
            df = df[df[flag_col].astype(str) != "+"]
    df = df.copy()

    gene_col = next((c for c in ("Gene names", "Gene Names") if c in df.columns), None)
    if gene_col is not None:
        df = df[df[gene_col].notna() & (df[gene_col].astype(str).str.strip() != "")].copy()
        df["gene_symbol"] = df[gene_col].astype(str).str.split(";").str[0].map(clean_gene_identifier)
    elif "Fasta headers" in df.columns:
        # MaxQuant surfaceome table encodes HGNC gene symbol inside FASTA headers via GN=<SYMBOL>
        gn_extracted = df["Fasta headers"].astype(str).str.extract(
            r"(?:GN=|Gene_Symbol=)([A-Za-z0-9._-]+)", expand=False
        )
        fallback_col = "Majority protein IDs" if "Majority protein IDs" in df.columns else "Protein IDs"
        df["gene_symbol"] = gn_extracted.fillna(
            df[fallback_col].astype(str).str.split(";").str[0]
        ).map(clean_gene_identifier)
        df = df[df["gene_symbol"].notna() & (df["gene_symbol"] != "")].copy()
    else:
        raise ValueError("Could not locate 'Gene names' or 'Fasta headers' column in PXD016800 proteinGroups.")

    lfq_cols = [c for c in df.columns if str(c).startswith("LFQ intensity ")]
    int_cols = lfq_cols or [c for c in df.columns if str(c).startswith("Intensity ")]
    if not int_cols:
        raise ValueError("No LFQ intensity or Intensity columns found in PXD016800 proteinGroups.")

    mat = df.set_index("gene_symbol")[int_cols].apply(pd.to_numeric, errors="coerce")
    # In MaxQuant, 0 means undetected/missing MS peak — convert 0 to NaN rather than treating missing as 0!
    mat = mat.replace(0.0, np.nan)
    mat_log2 = np.log2(mat)
    mat_log2 = aggregate_duplicate_genes(mat_log2, axis=0, policy="mean")

    qc = qc_proteomics_matrix(
        mat_log2,
        dataset_accession="PXD016800",
        protein_modality="cell_surface_biotin_nglycosite_surfaceome",
    )

    out_dir = cfg.processed_data_dir / "protein" / "PXD016800"
    out_dir.mkdir(parents=True, exist_ok=True)
    pq_path = out_dir / "pxd016800_surfaceome_log2.parquet"
    mat_log2.to_parquet(pq_path)

    cleaned_ids = [str(c).replace("LFQ intensity ", "").replace("Intensity ", "") for c in mat_log2.columns]
    sample_meta = pd.DataFrame(
        {
            "sample_id": mat_log2.columns,
            "cell_line_or_type": [cid.rsplit("-", 1)[0] if "-" in cid else cid for cid in cleaned_ids],
            "replicate": [cid.rsplit("-", 1)[1] if "-" in cid else "" for cid in cleaned_ids],
            "protein_measurement_scope": "cell_surface_biotin_enrichment",
            "assay_technology": "N-linked glycosylation-site biotinylation LC-MS/MS",
        }
    )
    meta_path = out_dir / "pxd016800_sample_metadata.csv"
    sample_meta.to_csv(meta_path, index=False)

    prov = {
        "accession": "PXD016800",
        "processed_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "protein_measurement_scope": "CELL_SURFACE_PROTEOME",
        "zero_intensity_handling": "Converted MaxQuant 0 intensity (non-detection) to NaN prior to log2 transform.",
        "qc": qc,
        "files": {"surfaceome_parquet": str(pq_path), "sample_metadata": str(meta_path)},
    }
    (out_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    return prov


def process_hpa_healthy_tissue_reference(settings: AppSettings | None = None) -> dict[str, Any]:
    """Process Human Protein Atlas healthy-tissue RNA, immune-cell RNA, and IHC protein tables."""
    cfg = settings or get_settings()
    hpa_raw = cfg.raw_data_dir / "hpa"
    out_dir = cfg.processed_data_dir / "protein" / "HPA_ANTIGEN_PANEL"
    out_dir.mkdir(parents=True, exist_ok=True)

    target_symbols = set(HPA_TARGET_GENES.keys())
    files_written: dict[str, str] = {}
    summary: dict[str, Any] = {}

    # 1. Per-gene JSON summary
    gene_rows: list[dict[str, Any]] = []
    for sym, ensg in HPA_TARGET_GENES.items():
        jp = hpa_raw / f"{ensg}_{sym}.json"
        if jp.exists():
            data = json.loads(jp.read_text(encoding="utf-8"))
            gene_rows.append(
                {
                    "gene_symbol": sym,
                    "ensembl_id": ensg,
                    "uniprot": "; ".join(data.get("Uniprot") or []),
                    "subcellular_location": "; ".join(data.get("Subcellular location") or []),
                    "reliability_ih": data.get("Reliability (IH)"),
                    "rna_tissue_specificity": data.get("RNA tissue specificity"),
                    "rna_blood_cell_specificity": data.get("RNA blood cell specificity"),
                    "rna_tissue_specific_ntpm": json.dumps(data.get("RNA tissue specific nTPM")),
                    "rna_blood_cell_specific_ntpm": json.dumps(data.get("RNA blood cell specific nTPM")),
                }
            )
    if gene_rows:
        gene_df = pd.DataFrame(gene_rows)
        gp = out_dir / "hpa_target_gene_annotations.csv"
        gene_df.to_csv(gp, index=False)
        files_written["gene_annotations"] = str(gp)
        summary["annotated_genes"] = len(gene_rows)

    # 2. Consensus normal-tissue RNA & immune-cell RNA & IHC tables filtered to relevant antigens + regulators
    for key, fname in [
        ("tissue_rna_consensus", "rna_tissue_consensus.tsv.zip"),
        ("immune_cell_rna", "rna_immune_cell.tsv.zip"),
        ("normal_ihc_protein", "normal_ihc_data.tsv.zip"),
    ]:
        zp = hpa_raw / fname
        if zp.exists() and zp.stat().st_size > 0:
            df = pd.read_csv(zp, sep="\t", low_memory=False)
            gname_col = next((c for c in df.columns if "gene name" in c.lower()), None)
            if gname_col:
                sub = df[df[gname_col].astype(str).str.upper().isin(target_symbols)].copy()
                out_csv = out_dir / f"hpa_{key}_targets.csv"
                sub.to_csv(out_csv, index=False)
                files_written[key] = str(out_csv)
                summary[f"{key}_rows"] = int(len(sub))

    prov = {
        "accession": "HPA_ANTIGEN_PANEL",
        "processed_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "assay": "healthy_human_tissue_rna_and_ihc_reference",
        "summary": summary,
        "files": files_written,
    }
    (out_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    return prov
