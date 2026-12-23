"""Shared paths, logging, HTTP retry/cache, hashing, and resumable state for Phase 27."""

from __future__ import annotations

import hashlib
import json
import logging
import random
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

ROOT = Path(__file__).resolve().parents[3]
TARGET_ANTIGENS: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276")
TARGET_DISPLAY_MAP: dict[str, str] = {
    "CD19": "CD19",
    "CD22": "CD22",
    "MS4A1": "CD20/MS4A1",
    "CD33": "CD33",
    "CD276": "CD276",
}
LIBRARY_TO_HGNC_ALIAS: dict[str, str] = {"KIAA0922": "TMEM131L"}

USER_AGENT = "CellGemmaAntigenControlMap-Phase27/1.0 (open-source academic research)"
RETRY_STATUS_CODES = {429, 500, 502, 503, 504}


@dataclass(frozen=True)
class Phase27Paths:
    """Isolated filesystem layout for Phase 27 (never overwrites Phases 0-26)."""

    root: Path = ROOT
    raw_geo_dir: Path = ROOT / "data" / "raw" / "geo" / "phase27"
    raw_chembl_dir: Path = ROOT / "data" / "raw" / "chembl" / "phase27"
    raw_pubchem_dir: Path = ROOT / "data" / "raw" / "reference" / "phase27_api_cache"
    processed_dir: Path = ROOT / "data" / "processed" / "phase27"
    reports_dir: Path = ROOT / "reports" / "phase27"
    figures_dir: Path = ROOT / "reports" / "phase27" / "figures"
    logs_dir: Path = ROOT / "reports" / "phase27" / "logs"

    def ensure_dirs(self) -> None:
        for d in (
            self.raw_geo_dir,
            self.raw_chembl_dir,
            self.raw_pubchem_dir,
            self.processed_dir,
            self.reports_dir,
            self.figures_dir,
            self.logs_dir,
        ):
            d.mkdir(parents=True, exist_ok=True)


DEFAULT_PATHS = Phase27Paths()


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def file_provenance_entry(path: Path, root: Path = ROOT) -> dict[str, Any]:
    try:
        rel = str(path.resolve().relative_to(root.resolve())).replace("\\", "/")
    except ValueError:
        rel = str(path).replace("\\", "/")
    return {
        "path": rel,
        "bytes": int(path.stat().st_size),
        "sha256": sha256_file(path),
    }


def write_json_atomic(path: Path, payload: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    tmp.replace(path)
    return path


def setup_logger(name: str, log_file: Path | None = None) -> logging.Logger:
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    if not logger.handlers:
        fmt = logging.Formatter("%(asctime)s | %(levelname)s | %(name)s | %(message)s")
        sh = logging.StreamHandler()
        sh.setFormatter(fmt)
        logger.addHandler(sh)
        if log_file is not None:
            log_file.parent.mkdir(parents=True, exist_ok=True)
            fh = logging.FileHandler(log_file, encoding="utf-8")
            fh.setFormatter(fmt)
            logger.addHandler(fh)
    return logger


def http_get_with_retry(
    url: str,
    *,
    params: dict[str, Any] | None = None,
    headers: dict[str, str] | None = None,
    timeout: int = 30,
    max_retries: int = 4,
    base_delay: float = 0.8,
    logger: logging.Logger | None = None,
) -> requests.Response:
    """GET with exponential backoff and jitter for transient failures and HTTP 429/5xx."""
    req_headers = {"User-Agent": USER_AGENT}
    if headers:
        req_headers.update(headers)
    last_exc: Exception | None = None
    for attempt in range(max_retries + 1):
        try:
            resp = requests.get(url, params=params, headers=req_headers, timeout=timeout)
            if resp.status_code in RETRY_STATUS_CODES and attempt < max_retries:
                wait = base_delay * (2**attempt) + random.uniform(0.05, 0.35)
                if logger:
                    logger.warning("HTTP %s for %s; retrying in %.2fs (%d/%d)", resp.status_code, url, wait, attempt + 1, max_retries)
                time.sleep(wait)
                continue
            resp.raise_for_status()
            return resp
        except Exception as exc:
            last_exc = exc
            if isinstance(exc, requests.HTTPError) and exc.response is not None:
                if exc.response.status_code not in RETRY_STATUS_CODES:
                    raise
            if attempt >= max_retries:
                raise
            wait = base_delay * (2**attempt) + random.uniform(0.05, 0.35)
            if logger:
                logger.warning("Request error %s for %s; retrying in %.2fs", type(exc).__name__, url, wait)
            time.sleep(wait)
    assert last_exc is not None
    raise last_exc


def cached_json_get(
    url: str,
    cache_path: Path,
    *,
    params: dict[str, Any] | None = None,
    headers: dict[str, str] | None = None,
    refresh: bool = False,
    timeout: int = 30,
    max_retries: int = 4,
    logger: logging.Logger | None = None,
    allow_404_empty: bool = False,
) -> tuple[Any, bool]:
    """Fetch JSON with disk caching. Returns (payload, from_cache)."""
    if cache_path.exists() and cache_path.stat().st_size > 0 and not refresh:
        return json.loads(cache_path.read_text(encoding="utf-8")), True

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    hdrs = {"Accept": "application/json"}
    if headers:
        hdrs.update(headers)
    try:
        resp = http_get_with_retry(
            url,
            params=params,
            headers=hdrs,
            timeout=timeout,
            max_retries=max_retries,
            logger=logger,
        )
        data = resp.json()
    except requests.HTTPError as exc:
        if allow_404_empty and exc.response is not None and exc.response.status_code == 404:
            data = {"_http_status": 404, "_empty": True}
        else:
            raise
    write_json_atomic(cache_path, data)
    return data, False


def download_binary_cached(
    url: str,
    dest_path: Path,
    *,
    refresh: bool = False,
    timeout: int = 60,
    max_retries: int = 4,
    logger: logging.Logger | None = None,
) -> tuple[Path, bool]:
    """Download a binary file atomically with disk caching."""
    if dest_path.exists() and dest_path.stat().st_size > 0 and not refresh:
        return dest_path, True
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest_path.with_suffix(dest_path.suffix + ".part")
    resp = http_get_with_retry(url, timeout=timeout, max_retries=max_retries, logger=logger)
    tmp.write_bytes(resp.content)
    tmp.replace(dest_path)
    return dest_path, False


def load_pipeline_state(state_path: Path) -> dict[str, Any]:
    if state_path.exists():
        return json.loads(state_path.read_text(encoding="utf-8"))
    return {"pipeline": "phase27", "stages": {}}


def save_stage_state(
    state_path: Path,
    stage_name: str,
    status: str,
    summary: dict[str, Any],
) -> dict[str, Any]:
    state = load_pipeline_state(state_path)
    state["updated_utc"] = utc_now_iso()
    state["stages"][stage_name] = {
        "status": status,
        "updated_utc": utc_now_iso(),
        "summary": summary,
    }
    write_json_atomic(state_path, state)
    return state
