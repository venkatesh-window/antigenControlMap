"""NCBI GEO dataset acquisition module preserving raw SOFT and processed supplementary files."""

from __future__ import annotations

import logging
import time
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

import requests

from config.settings import AppSettings, get_settings
from src.data.dataset_discovery import GEO_SOFT_QUICK_URL, _request_with_retry, parse_geo_soft_header
from src.data.download_manager import DownloadManager, DownloadRecord

logger = logging.getLogger(__name__)


def _ftp_to_https(url: str) -> str:
    if url.startswith("ftp://ftp.ncbi.nlm.nih.gov"):
        return url.replace("ftp://ftp.ncbi.nlm.nih.gov", "https://ftp.ncbi.nlm.nih.gov", 1)
    return url


def fetch_geo_soft_and_gsm_metadata(
    accession: str,
    *,
    raw_dir: Path,
    settings: AppSettings | None = None,
    session: requests.Session | None = None,
) -> dict[str, Any]:
    """Fetch full GEO Series SOFT (tar=self, form=text, view=full/quick) and save raw SOFT."""
    cfg = settings or get_settings()
    acc = accession.strip().upper()
    acc_dir = raw_dir / acc
    acc_dir.mkdir(parents=True, exist_ok=True)
    soft_path = acc_dir / f"{acc}_family.soft.txt"

    if soft_path.exists() and soft_path.stat().st_size > 0:
        soft_text = soft_path.read_text(encoding="utf-8", errors="replace")
    else:
        # 'view=brief' or 'view=quick' retrieves Series + Sample summaries; use view=quick for Series
        # and also fetch view=brief if sample metadata needed.
        resp = _request_with_retry(
            "GET",
            GEO_SOFT_QUICK_URL,
            params={"acc": acc, "targ": "self", "form": "text", "view": "quick"},
            timeout=cfg.request_timeout_seconds,
            session=session,
        )
        soft_text = resp.text
        tmp_path = soft_path.with_suffix(".txt.part")
        tmp_path.write_text(soft_text, encoding="utf-8")
        tmp_path.replace(soft_path)
        time.sleep(cfg.ncbi_rate_limit_seconds)

    parsed = parse_geo_soft_header(soft_text)

    # Also fetch brief sample-level metadata (GSM titles & characteristics) without raw expression
    gsm_meta_path = acc_dir / f"{acc}_samples_brief.soft.txt"
    if not gsm_meta_path.exists() or gsm_meta_path.stat().st_size == 0:
        try:
            resp_gsm = _request_with_retry(
                "GET",
                GEO_SOFT_QUICK_URL,
                params={"acc": acc, "targ": "gsm", "form": "text", "view": "brief"},
                timeout=max(cfg.request_timeout_seconds, 45),
                session=session,
            )
            if "!Sample_" in resp_gsm.text:
                tmp_gsm = gsm_meta_path.with_suffix(".txt.part")
                tmp_gsm.write_text(resp_gsm.text, encoding="utf-8")
                tmp_gsm.replace(gsm_meta_path)
            time.sleep(cfg.ncbi_rate_limit_seconds)
        except Exception as exc:
            logger.warning("Could not fetch GSM brief metadata for %s: %s", acc, exc)

    parsed["soft_path"] = str(soft_path)
    parsed["gsm_brief_path"] = str(gsm_meta_path) if gsm_meta_path.exists() else None
    return parsed


def parse_gsm_brief_soft(gsm_soft_path: Path) -> list[dict[str, Any]]:
    """Parse sample-level !Sample_* fields from a GEO GSM brief SOFT file."""
    if not gsm_soft_path.exists():
        return []
    text = gsm_soft_path.read_text(encoding="utf-8", errors="replace")
    samples: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None

    for line in text.splitlines():
        if line.startswith("^SAMPLE = "):
            if current is not None:
                samples.append(current)
            gsm_id = line.split("=", 1)[1].strip()
            current = {"gsm_id": gsm_id, "characteristics": []}
        elif current is not None and line.startswith("!Sample_"):
            parts = line[len("!Sample_") :].split("=", 1)
            if len(parts) != 2:
                continue
            key, val = parts[0].strip(), parts[1].strip()
            if key == "characteristics_ch1":
                current["characteristics"].append(val)
            elif key in {
                "title",
                "source_name_ch1",
                "organism_ch1",
                "molecule_ch1",
                "library_strategy",
                "description",
            }:
                if key in current and current[key]:
                    current[key] = f"{current[key]}; {val}"
                else:
                    current[key] = val

    if current is not None:
        samples.append(current)
    return samples


def download_geo_dataset(
    accession: str,
    *,
    download_manager: DownloadManager,
    file_allowlist: list[str] | None = None,
    skip_raw_tar_if_processed_exists: bool = True,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Download GEO SOFT metadata and processed supplementary files for one GSE accession."""
    cfg = settings or get_settings()
    geo_raw_root = cfg.raw_data_dir / "geo"
    acc = accession.strip().upper()

    series_meta = fetch_geo_soft_and_gsm_metadata(
        acc,
        raw_dir=geo_raw_root,
        settings=cfg,
        session=download_manager.session,
    )

    supp_urls = [_ftp_to_https(u) for u in series_meta.get("supplementary_files", []) if u and u.upper() != "NONE"]
    has_non_tar = any(not u.lower().endswith("_raw.tar") for u in supp_urls)

    records: list[DownloadRecord] = []
    acc_dir = geo_raw_root / acc

    for url in supp_urls:
        filename = Path(urlparse(url).path).name
        if not filename:
            continue
        dest = acc_dir / filename

        if file_allowlist is not None and filename not in file_allowlist:
            records.append(
                DownloadRecord(
                    dataset_accession=acc,
                    url=url,
                    destination=str(dest),
                    status="skipped",
                    notes="Excluded by selective processed-file allowlist.",
                )
            )
            continue

        if (
            skip_raw_tar_if_processed_exists
            and filename.upper().endswith("_RAW.TAR")
            and has_non_tar
            and (file_allowlist is None or filename not in file_allowlist)
        ):
            records.append(
                DownloadRecord(
                    dataset_accession=acc,
                    url=url,
                    destination=str(dest),
                    status="skipped",
                    notes="Skipped _RAW.tar because processed supplementary files exist.",
                )
            )
            continue

        rec = download_manager.download_file(
            dataset_accession=acc,
            url=url,
            destination=dest,
            notes=f"GEO supplementary matrix for {acc}",
        )
        records.append(rec)

    return {
        "accession": acc,
        "series_meta": series_meta,
        "download_records": records,
    }
