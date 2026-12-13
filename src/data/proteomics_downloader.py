"""Proteomics (PRIDE, CCLE) and Human Protein Atlas (HPA) acquisition modules."""

from __future__ import annotations

import json
import logging
from typing import Any

from config.settings import AppSettings, get_settings
from src.data.dataset_discovery import (
    HPA_API_BASE_URL,
    PRIDE_API_BASE_URL,
    _request_with_retry,
    fetch_hpa_gene_metadata,
)
from src.data.download_manager import DownloadManager, DownloadRecord

logger = logging.getLogger(__name__)

GYGI_CCLE_PROTEOMICS_URL = "https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz"

HPA_BULK_TSV_URLS = {
    "rna_tissue_consensus.tsv.zip": "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip",
    "rna_immune_cell.tsv.zip": "https://www.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip",
    "normal_ihc_data.tsv.zip": "https://www.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip",
}

HPA_TARGET_GENES = {
    "CD19": "ENSG00000177455",
    "CD22": "ENSG00000012124",
    "MS4A1": "ENSG00000156738",
    "CD79A": "ENSG00000105369",
    "CD72": "ENSG00000137101",
    "CD276": "ENSG00000103855",
    "NUDT21": "ENSG00000167005",
    "ZNF143": "ENSG00000166478",
    "PAX5": "ENSG00000196092",
    "SRSF3": "ENSG00000112081",
    "SPPL3": "ENSG00000157837",
}


def _ftp_to_ebi_https(url: str) -> str:
    if url.startswith("ftp://ftp.pride.ebi.ac.uk"):
        return url.replace("ftp://ftp.pride.ebi.ac.uk", "https://ftp.ebi.ac.uk", 1)
    return url


def download_pride_processed_files(
    accession: str,
    *,
    target_filenames: list[str],
    download_manager: DownloadManager,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Download processed quantification tables from EBI PRIDE, avoiding multi-GB .raw files."""
    cfg = settings or get_settings()
    acc = accession.strip().upper()
    resp = _request_with_retry(
        "GET",
        f"{PRIDE_API_BASE_URL}/projects/{acc}/files",
        params={"pageSize": 100},
        timeout=cfg.request_timeout_seconds,
        session=download_manager.session,
    )
    payload = resp.json()
    file_entries = payload if isinstance(payload, list) else payload.get("_embedded", {}).get("files", [])
    by_name = {f.get("fileName"): f for f in file_entries if f.get("fileName")}

    out_dir = cfg.raw_data_dir / "proteomics" / acc
    out_dir.mkdir(parents=True, exist_ok=True)
    records: list[DownloadRecord] = []

    for fname in target_filenames:
        finfo = by_name.get(fname)
        dest = out_dir / fname
        if not finfo:
            records.append(
                DownloadRecord(
                    dataset_accession=acc,
                    url=f"{PRIDE_API_BASE_URL}/projects/{acc}/files",
                    destination=str(dest),
                    status="failed",
                    error_message=f"File {fname!r} not listed in PRIDE project {acc}.",
                )
            )
            continue

        locs = finfo.get("publicFileLocations") or []
        ftp_url = next((loc.get("value", "") for loc in locs if "ftp://" in loc.get("value", "")), "")
        if not ftp_url:
            records.append(
                DownloadRecord(
                    dataset_accession=acc,
                    url="",
                    destination=str(dest),
                    status="failed",
                    error_message=f"No FTP/HTTPS download location found for {fname} in {acc}.",
                )
            )
            continue

        https_url = _ftp_to_ebi_https(ftp_url)
        raw_checksum = (finfo.get("checksum") or "").strip() or None
        expected_sha1 = raw_checksum if raw_checksum and len(raw_checksum) == 40 else None
        expected_sha256 = raw_checksum if raw_checksum and len(raw_checksum) == 64 else None
        expected_md5 = raw_checksum if raw_checksum and len(raw_checksum) == 32 else None

        rec = download_manager.download_file(
            dataset_accession=acc,
            url=https_url,
            destination=dest,
            expected_size_bytes=finfo.get("fileSizeBytes"),
            expected_md5=expected_md5,
            expected_sha1=expected_sha1,
            expected_sha256=expected_sha256,
            notes=f"PRIDE {acc} processed SEARCH table (raw MS instrument .raw files skipped)",
        )
        records.append(rec)

    return {"accession": acc, "download_records": records}


def download_ccle_proteomics_2020(
    *,
    download_manager: DownloadManager,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Download Nusinow et al. (Cell 2020) normalized CCLE total-cell-lysate proteomics matrix."""
    cfg = settings or get_settings()
    dest = cfg.raw_data_dir / "proteomics" / "CCLE_PROTEOMICS_2020" / "protein_quant_current_normalized.csv.gz"
    rec = download_manager.download_file(
        dataset_accession="CCLE_PROTEOMICS_2020",
        url=GYGI_CCLE_PROTEOMICS_URL,
        destination=dest,
        notes="Nusinow et al. Cell 2020 TMT-MS3 normalized total whole-cell lysate protein matrix",
    )
    return {"accession": "CCLE_PROTEOMICS_2020", "download_records": [rec]}


def download_hpa_antigen_panel(
    *,
    download_manager: DownloadManager,
    genes: dict[str, str] | None = None,
    include_bulk_tsvs: bool = True,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Download HPA per-gene JSON annotations and consensus normal-tissue / immune-cell TSVs."""
    cfg = settings or get_settings()
    out_dir = cfg.raw_data_dir / "hpa"
    out_dir.mkdir(parents=True, exist_ok=True)
    gene_map = genes or HPA_TARGET_GENES
    records: list[DownloadRecord] = []

    gene_records_payload: dict[str, Any] = {}
    for symbol, ensg in gene_map.items():
        json_dest = out_dir / f"{ensg}_{symbol}.json"
        rec = download_manager.download_file(
            dataset_accession="HPA_ANTIGEN_PANEL",
            url=f"{HPA_API_BASE_URL}/{ensg}.json",
            destination=json_dest,
            notes=f"Human Protein Atlas JSON record for {symbol} ({ensg})",
        )
        records.append(rec)
        if json_dest.exists():
            try:
                gene_records_payload[symbol] = json.loads(json_dest.read_text(encoding="utf-8"))
            except Exception:
                # Fallback via existing helper
                try:
                    gene_records_payload[symbol] = fetch_hpa_gene_metadata(ensg, settings=cfg)
                except Exception as exc:
                    logger.warning("Could not parse HPA JSON for %s: %s", symbol, exc)

    if include_bulk_tsvs:
        for fname, url in HPA_BULK_TSV_URLS.items():
            rec = download_manager.download_file(
                dataset_accession="HPA_ANTIGEN_PANEL",
                url=url,
                destination=out_dir / fname,
                notes="Human Protein Atlas bulk TSV archive (CC BY-SA 3.0)",
            )
            records.append(rec)

    return {
        "accession": "HPA_ANTIGEN_PANEL",
        "gene_count": len(gene_records_payload),
        "download_records": records,
    }
