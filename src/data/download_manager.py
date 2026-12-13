"""Robust zero-budget download manager with caching, size/checksum validation, and manifest logging."""

from __future__ import annotations

import hashlib
import json
import logging
import shutil
import time
import urllib.request
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

from config.settings import AppSettings, get_settings

logger = logging.getLogger(__name__)

DEFAULT_USER_AGENT = (
    "CellGemma-Antigen-Control-Map/0.2 (+https://github.com/venkatesh-window/antigenControlMap)"
)


@dataclass
class DownloadRecord:
    """Structured provenance record for a downloaded or evaluated remote artifact."""

    dataset_accession: str
    url: str
    destination: str
    status: str  # "downloaded" | "cached" | "skipped" | "failed"
    size_bytes: int = 0
    expected_size_bytes: int | None = None
    sha256: str = ""
    sha1: str = ""
    md5: str = ""
    expected_md5: str | None = None
    expected_sha1: str | None = None
    expected_sha256: str | None = None
    timestamp_utc: str = field(
        default_factory=lambda: datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    )
    notes: str = ""
    error_message: str = ""


def compute_file_hashes(path: Path, chunk_size: int = 1024 * 1024) -> tuple[str, str, str]:
    """Return (sha256_hex, md5_hex, sha1_hex) for a file without loading it into RAM."""
    sha256 = hashlib.sha256()
    md5 = hashlib.md5()
    sha1 = hashlib.sha1()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            sha256.update(chunk)
            md5.update(chunk)
            sha1.update(chunk)
    return sha256.hexdigest(), md5.hexdigest(), sha1.hexdigest()


class DownloadManager:
    """Manages reproducible raw dataset downloads into data/raw/ with atomic caching."""

    def __init__(
        self,
        settings: AppSettings | None = None,
        *,
        manifest_path: Path | None = None,
        max_file_size_mb: float | None = 750.0,
        timeout_seconds: int = 60,
        max_retries: int = 3,
        session: requests.Session | None = None,
    ) -> None:
        self.settings = settings or get_settings()
        self.settings.raw_data_dir.mkdir(parents=True, exist_ok=True)
        self.manifest_path = manifest_path or (self.settings.raw_data_dir / "download_manifest.json")
        self.max_file_size_mb = max_file_size_mb
        self.timeout_seconds = timeout_seconds
        self.max_retries = max_retries
        self.session = session or requests.Session()
        self.manifest: dict[str, dict[str, Any]] = self._load_manifest()

    def _load_manifest(self) -> dict[str, dict[str, Any]]:
        if self.manifest_path.exists():
            try:
                data = json.loads(self.manifest_path.read_text(encoding="utf-8"))
                if isinstance(data, dict) and "files" in data:
                    return dict(data["files"])
            except Exception as exc:
                logger.warning("Could not parse existing manifest %s: %s", self.manifest_path, exc)
        return {}

    def save_manifest(self) -> Path:
        """Persist download manifest atomically."""
        self.manifest_path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "schema_version": "1.0.0",
            "updated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "file_count": len(self.manifest),
            "files": self.manifest,
        }
        tmp_path = self.manifest_path.with_suffix(".json.part")
        tmp_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        tmp_path.replace(self.manifest_path)
        return self.manifest_path

    def _manifest_key(self, destination: Path) -> str:
        try:
            return str(destination.resolve().relative_to(self.settings.project_root.resolve())).replace("\\", "/")
        except ValueError:
            return str(destination.resolve()).replace("\\", "/")

    def _record_manifest(self, rec: DownloadRecord) -> None:
        key = self._manifest_key(Path(rec.destination))
        self.manifest[key] = asdict(rec)
        self.save_manifest()

    def _check_duplicate_by_checksum(self, sha256_hex: str, current_key: str) -> str | None:
        for key, entry in self.manifest.items():
            if key != current_key and entry.get("sha256") == sha256_hex and entry.get("status") in {"downloaded", "cached"}:
                return key
        return None

    def probe_remote_size(self, url: str) -> int | None:
        """Issue a lightweight HEAD request to determine Content-Length if available."""
        if not url.lower().startswith(("http://", "https://")):
            return None
        try:
            resp = self.session.head(
                url,
                headers={"User-Agent": DEFAULT_USER_AGENT},
                timeout=min(self.timeout_seconds, 15),
                allow_redirects=True,
            )
            if resp.ok and resp.headers.get("Content-Length", "").isdigit():
                return int(resp.headers["Content-Length"])
        except requests.RequestException:
            return None
        return None

    def download_file(
        self,
        *,
        dataset_accession: str,
        url: str,
        destination: Path,
        expected_size_bytes: int | None = None,
        expected_md5: str | None = None,
        expected_sha1: str | None = None,
        expected_sha256: str | None = None,
        allow_overwrite: bool = False,
        notes: str = "",
    ) -> DownloadRecord:
        """Download a file with caching, size limits, checksums, and atomic raw preservation."""
        destination.parent.mkdir(parents=True, exist_ok=True)
        dest_key = self._manifest_key(destination)

        # 1. Preserve original raw data if already present and valid
        if destination.exists() and not allow_overwrite:
            size_now = destination.stat().st_size
            size_ok = expected_size_bytes is None or size_now == expected_size_bytes
            if size_now > 0 and size_ok:
                sha256_hex, md5_hex, sha1_hex = compute_file_hashes(destination)
                md5_ok = expected_md5 is None or md5_hex.lower() == expected_md5.lower()
                sha1_ok = expected_sha1 is None or sha1_hex.lower() == expected_sha1.lower()
                sha_ok = expected_sha256 is None or sha256_hex.lower() == expected_sha256.lower()
                if md5_ok and sha1_ok and sha_ok:
                    rec = DownloadRecord(
                        dataset_accession=dataset_accession,
                        url=url,
                        destination=str(destination),
                        status="cached",
                        size_bytes=size_now,
                        expected_size_bytes=expected_size_bytes,
                        sha256=sha256_hex,
                        sha1=sha1_hex,
                        md5=md5_hex,
                        expected_md5=expected_md5,
                        expected_sha1=expected_sha1,
                        expected_sha256=expected_sha256,
                        notes=notes or "Validated cached raw file.",
                    )
                    self._record_manifest(rec)
                    return rec

        # 2. Enforce practical size limit when known before streaming huge archives
        remote_size = expected_size_bytes or self.probe_remote_size(url)
        if self.max_file_size_mb is not None and remote_size is not None:
            max_bytes = int(self.max_file_size_mb * 1024 * 1024)
            if remote_size > max_bytes:
                rec = DownloadRecord(
                    dataset_accession=dataset_accession,
                    url=url,
                    destination=str(destination),
                    status="skipped",
                    size_bytes=0,
                    expected_size_bytes=remote_size,
                    notes=notes,
                    error_message=(
                        f"Skipped remote file ({remote_size / (1024*1024):.1f} MB) exceeding "
                        f"max_file_size_mb={self.max_file_size_mb:.1f} MB."
                    ),
                )
                self._record_manifest(rec)
                return rec

        # 3. Stream download to temporary .part file with retries and HTTP Range resume
        part_path = destination.with_suffix(destination.suffix + ".part")
        last_error = ""
        max_attempts = max(self.max_retries, 12)
        failures_without_progress = 0
        for attempt in range(1, max_attempts + 1):
            bytes_before = part_path.stat().st_size if part_path.exists() else 0
            try:
                if url.lower().startswith("ftp://"):
                    if part_path.exists():
                        part_path.unlink()
                    with urllib.request.urlopen(url, timeout=self.timeout_seconds) as src_stream:
                        with part_path.open("wb") as out_file:
                            shutil.copyfileobj(src_stream, out_file, length=1024 * 1024)
                else:
                    headers = {"User-Agent": DEFAULT_USER_AGENT}
                    resume_from = bytes_before if bytes_before > 0 else 0
                    if resume_from > 0:
                        headers["Range"] = f"bytes={resume_from}-"

                    with self.session.get(
                        url,
                        headers=headers,
                        stream=True,
                        timeout=(20, min(self.timeout_seconds, 45)),
                        allow_redirects=True,
                    ) as resp:
                        if resp.status_code == 416 and expected_size_bytes is not None and resume_from == expected_size_bytes:
                            pass
                        elif resp.status_code in {429, 500, 502, 503, 504}:
                            raise requests.HTTPError(
                                f"Transient HTTP {resp.status_code} from {url}", response=resp
                            )
                        else:
                            resp.raise_for_status()

                        resuming = resp.status_code == 206 and resume_from > 0
                        if resuming:
                            cr_hdr = resp.headers.get("Content-Range", "")
                            if expected_size_bytes is None and "/" in cr_hdr:
                                total_str = cr_hdr.rsplit("/", 1)[-1].strip()
                                if total_str.isdigit():
                                    expected_size_bytes = int(total_str)
                        else:
                            content_len_hdr = resp.headers.get("Content-Length")
                            content_enc = resp.headers.get("Content-Encoding", "").strip().lower()
                            if (
                                expected_size_bytes is None
                                and content_len_hdr
                                and content_len_hdr.isdigit()
                                and not content_enc
                            ):
                                expected_size_bytes = int(content_len_hdr)

                        if resp.status_code != 416:
                            # Guard against HTML human-verification gates masquerading as CSV/data downloads
                            ctype = resp.headers.get("Content-Type", "").lower()
                            first_chunk = not resuming
                            file_mode = "ab" if resuming else "wb"
                            with part_path.open(file_mode) as out_file:
                                for chunk in resp.iter_content(chunk_size=1024 * 512):
                                    if not chunk:
                                        continue
                                    if first_chunk:
                                        first_chunk = False
                                        head_text = chunk[:256].decode("utf-8", errors="ignore").lstrip().lower()
                                        if (
                                            "text/html" in ctype
                                            and not destination.suffix.lower().endswith(".html")
                                            and (head_text.startswith("<!doctype html") or "<html" in head_text)
                                        ):
                                            if part_path.exists():
                                                part_path.unlink()
                                            raise ValueError(
                                                f"Remote URL {url} returned an HTML page instead of expected data file."
                                            )
                                    out_file.write(chunk)

                actual_size = part_path.stat().st_size if part_path.exists() else 0
                if actual_size == 0:
                    raise ValueError(f"Downloaded 0 bytes from {url}.")
                if expected_size_bytes is not None and actual_size != expected_size_bytes:
                    if actual_size > expected_size_bytes and part_path.exists():
                        part_path.unlink()
                    raise ValueError(
                        f"Size mismatch for {url}: got {actual_size} bytes, expected {expected_size_bytes} bytes."
                    )

                sha256_hex, md5_hex, sha1_hex = compute_file_hashes(part_path)
                if expected_md5 and md5_hex.lower() != expected_md5.lower():
                    part_path.unlink()
                    raise ValueError(
                        f"MD5 checksum mismatch for {url}: got {md5_hex}, expected {expected_md5}."
                    )
                if expected_sha1 and sha1_hex.lower() != expected_sha1.lower():
                    part_path.unlink()
                    raise ValueError(
                        f"SHA1 checksum mismatch for {url}: got {sha1_hex}, expected {expected_sha1}."
                    )
                if expected_sha256 and sha256_hex.lower() != expected_sha256.lower():
                    part_path.unlink()
                    raise ValueError(
                        f"SHA256 checksum mismatch for {url}: got {sha256_hex}, expected {expected_sha256}."
                    )

                part_path.replace(destination)
                dup_of = self._check_duplicate_by_checksum(sha256_hex, dest_key)
                dup_note = f" (Identical SHA256 to cached file {dup_of})" if dup_of else ""

                rec = DownloadRecord(
                    dataset_accession=dataset_accession,
                    url=url,
                    destination=str(destination),
                    status="downloaded",
                    size_bytes=actual_size,
                    expected_size_bytes=expected_size_bytes,
                    sha256=sha256_hex,
                    sha1=sha1_hex,
                    md5=md5_hex,
                    expected_md5=expected_md5,
                    expected_sha1=expected_sha1,
                    expected_sha256=expected_sha256,
                    notes=(notes + dup_note).strip(),
                )
                self._record_manifest(rec)
                return rec
            except Exception as exc:
                last_error = f"{type(exc).__name__}: {exc}"
                bytes_after = part_path.stat().st_size if part_path.exists() else 0
                made_progress = bytes_after > bytes_before
                if made_progress:
                    failures_without_progress = 0
                else:
                    failures_without_progress += 1
                logger.warning(
                    "Download failed for %s (attempt %s/%s, part=%s bytes): %s",
                    url,
                    attempt,
                    max_attempts,
                    bytes_after,
                    last_error,
                )
                is_transient = isinstance(
                    exc,
                    (
                        requests.exceptions.ChunkedEncodingError,
                        requests.exceptions.ConnectionError,
                        requests.exceptions.Timeout,
                    ),
                ) or (made_progress and "Size mismatch" in last_error)
                if not is_transient and part_path.exists():
                    part_path.unlink()
                if failures_without_progress >= self.max_retries:
                    break
                if attempt < max_attempts:
                    time.sleep(min(2.0 * (failures_without_progress + 1), 6.0))

        rec = DownloadRecord(
            dataset_accession=dataset_accession,
            url=url,
            destination=str(destination),
            status="failed",
            expected_size_bytes=expected_size_bytes,
            notes=notes,
            error_message=last_error,
        )
        self._record_manifest(rec)
        return rec
