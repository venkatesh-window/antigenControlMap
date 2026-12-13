"""DepMap public Figshare release downloader (DOI: 10.25452/figshare.plus.27993248.v1)."""

from __future__ import annotations

import logging
from typing import Any

from config.settings import AppSettings, get_settings
from src.data.dataset_discovery import FIGSHARE_ARTICLE_API_URL, _request_with_retry
from src.data.download_manager import DownloadManager, DownloadRecord

logger = logging.getLogger(__name__)

DEPMAP_24Q4_FIGSHARE_ID = 27993248
NADIG_PERTURB_FIGSHARE_ID = 29498366

DEFAULT_DEPMAP_FILES = [
    "Model.csv",
    "OmicsSomaticMutationsMatrixHotspot.csv",
    "OmicsSomaticMutationsMatrixDamaging.csv",
    "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    "CRISPRGeneEffect.csv",
    "OmicsCNGene.csv",
]

DEFAULT_NADIG_FILES = [
    "K562Essential_Log2FoldChange.csv.gz",
    "K562Essential_p.csv.gz",
    "JurkatEssential_Log2FoldChange.csv.gz",
    "JurkatEssential_p.csv.gz",
]


def fetch_figshare_file_manifest(
    article_id: int,
    *,
    settings: AppSettings | None = None,
    session: Any = None,
) -> dict[str, Any]:
    """Retrieve complete file metadata (names, byte sizes, MD5s, URLs) from Figshare API."""
    cfg = settings or get_settings()
    resp = _request_with_retry(
        "GET",
        f"{FIGSHARE_ARTICLE_API_URL}/{article_id}",
        timeout=cfg.request_timeout_seconds,
        session=session,
    )
    return resp.json()


def download_figshare_release(
    *,
    dataset_accession: str,
    article_id: int,
    target_filenames: list[str],
    subfolder: str,
    download_manager: DownloadManager,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Download selected files from a Figshare dataset article with MD5 and size validation."""
    cfg = settings or get_settings()
    article = fetch_figshare_file_manifest(
        article_id,
        settings=cfg,
        session=download_manager.session,
    )
    files_by_name = {f.get("name"): f for f in (article.get("files") or []) if f.get("name")}
    out_dir = cfg.raw_data_dir / subfolder
    out_dir.mkdir(parents=True, exist_ok=True)

    records: list[DownloadRecord] = []
    for fname in target_filenames:
        finfo = files_by_name.get(fname)
        dest = out_dir / fname
        if not finfo:
            records.append(
                DownloadRecord(
                    dataset_accession=dataset_accession,
                    url=f"{FIGSHARE_ARTICLE_API_URL}/{article_id}",
                    destination=str(dest),
                    status="failed",
                    error_message=f"File {fname!r} not found in Figshare article {article_id}.",
                )
            )
            continue

        rec = download_manager.download_file(
            dataset_accession=dataset_accession,
            url=finfo["download_url"],
            destination=dest,
            expected_size_bytes=finfo.get("size"),
            expected_md5=finfo.get("computed_md5"),
            notes=f"Figshare article {article_id} ({article.get('doi', '')})",
        )
        records.append(rec)

    return {
        "accession": dataset_accession,
        "article_title": article.get("title", ""),
        "doi": article.get("doi", ""),
        "license": (article.get("license") or {}).get("name", ""),
        "download_records": records,
    }


def download_depmap_24q4(
    *,
    download_manager: DownloadManager,
    target_files: list[str] | None = None,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Download verified DepMap 24Q4 Public omics and model annotation matrices."""
    return download_figshare_release(
        dataset_accession="DEPMAP_24Q4_PUBLIC",
        article_id=DEPMAP_24Q4_FIGSHARE_ID,
        target_filenames=target_files or DEFAULT_DEPMAP_FILES,
        subfolder="depmap_24q4",
        download_manager=download_manager,
        settings=settings,
    )


def download_nadig_perturb_stats(
    *,
    download_manager: DownloadManager,
    target_files: list[str] | None = None,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Download Nadig et al. 2025 Perturb-Seq DE summary statistics from Figshare."""
    return download_figshare_release(
        dataset_accession="FIGSHARE_29498366",
        article_id=NADIG_PERTURB_FIGSHARE_ID,
        target_filenames=target_files or DEFAULT_NADIG_FILES,
        subfolder="nadig_2025",
        download_manager=download_manager,
        settings=settings,
    )
