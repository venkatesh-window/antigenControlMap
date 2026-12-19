"""Persistent cloud storage layout and ZIP bundle export across Colab, Kaggle, and local."""

from __future__ import annotations

import shutil
import zipfile
from dataclasses import dataclass
from pathlib import Path

from config.settings import AppSettings, get_settings
from src.cloud.cloud_runtime import load_cloud_config


@dataclass(frozen=True)
class CloudWorkspacePaths:
    """Resolved persistent directories for Phase 4 cloud execution."""

    platform_name: str
    workspace_root: Path
    raw_dir: Path
    processed_dir: Path
    models_dir: Path
    checkpoints_dir: Path
    logs_dir: Path
    reports_dir: Path
    figures_dir: Path


def resolve_cloud_storage_paths(
    *,
    platform_name: str,
    persistent_root: Path | None = None,
    settings: AppSettings | None = None,
) -> CloudWorkspacePaths:
    """Create and return standardized storage directories without relying on hardcoded local paths."""
    cfg = settings or get_settings()
    cloud_cfg = load_cloud_config()
    storage_cfg = cloud_cfg.get("storage", {})

    if persistent_root is not None:
        base = persistent_root
        # Never place 15.46 GB shards inside /kaggle/working (19.5 GiB cap) or Colab Drive (15 GB cap).
        if platform_name == "kaggle_notebook":
            if Path("/kaggle/tmp").exists():
                ephemeral_model_cache = Path("/kaggle/tmp/hf_models_cache")
            elif Path("/tmp").exists():
                ephemeral_model_cache = Path("/tmp/hf_models_cache")
            else:
                ephemeral_model_cache = base / "models"
        elif platform_name == "google_colab" and Path("/content").exists():
            ephemeral_model_cache = Path("/content/hf_models_cache")
        else:
            ephemeral_model_cache = base / "models"
    elif platform_name == "google_colab":
        drive_root = Path(storage_cfg.get("colab_drive_root", "/content/drive/MyDrive/antigenControlMap/phase4"))
        base = drive_root if Path("/content/drive/MyDrive").exists() else Path(storage_cfg.get("colab_temp_root", "/content/antigenControlMap/phase4"))
        # Store multi-GB HuggingFace model weights on Colab VM disk (/content) so 15 GB free Google Drive is never exhausted.
        ephemeral_model_cache = Path("/content/hf_models_cache") if Path("/content").exists() else (base / "models")
    elif platform_name == "kaggle_notebook":
        base = Path(storage_cfg.get("kaggle_working_root", "/kaggle/working/antigenControlMap/phase4"))
        # Prefer /kaggle/tmp if mounted, else /tmp scratch disk so 15.46 GB shards never hit /kaggle/working's 19.5 GiB cap.
        if Path("/kaggle/tmp").exists():
            ephemeral_model_cache = Path("/kaggle/tmp/hf_models_cache")
        elif Path("/tmp").exists():
            ephemeral_model_cache = Path("/tmp/hf_models_cache")
        else:
            ephemeral_model_cache = base / "models"
    else:
        base = cfg.project_root
        ephemeral_model_cache = base / "models"

    raw_dir = base / "data" / "raw" if base != cfg.project_root else cfg.raw_data_dir
    processed_dir = base / "data" / "processed" if base != cfg.project_root else cfg.processed_data_dir
    models_dir = ephemeral_model_cache
    checkpoints_dir = base / "checkpoints"
    logs_dir = base / "logs"
    reports_dir = (base / "reports" / "phase4") if base != cfg.project_root else (cfg.reports_dir / "phase4")
    figures_dir = reports_dir / "figures"

    for p in (raw_dir, processed_dir, models_dir, checkpoints_dir, logs_dir, reports_dir, figures_dir):
        p.mkdir(parents=True, exist_ok=True)

    return CloudWorkspacePaths(
        platform_name=platform_name,
        workspace_root=base,
        raw_dir=raw_dir,
        processed_dir=processed_dir,
        models_dir=models_dir,
        checkpoints_dir=checkpoints_dir,
        logs_dir=logs_dir,
        reports_dir=reports_dir,
        figures_dir=figures_dir,
    )


def sync_reports_to_persistent_storage(
    local_reports_dir: Path,
    persistent_reports_dir: Path,
) -> list[Path]:
    """Copy generated Phase 4 reports and figures from repo checkout to persistent cloud Drive/working dir."""
    if local_reports_dir.resolve() == persistent_reports_dir.resolve():
        return sorted(p for p in local_reports_dir.rglob("*") if p.is_file())
    persistent_reports_dir.mkdir(parents=True, exist_ok=True)
    copied: list[Path] = []
    for src in sorted(local_reports_dir.rglob("*")):
        if not src.is_file():
            continue
        rel = src.relative_to(local_reports_dir)
        dst = persistent_reports_dir / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)
        copied.append(dst)
    return copied


def export_reports_zip(reports_dir: Path, zip_path: Path) -> Path:
    """Package lightweight Phase 4 reports and figures into a downloadable ZIP archive."""
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path, mode="w", compression=zipfile.ZIP_DEFLATED) as zf:
        for file_path in sorted(reports_dir.rglob("*")):
            if file_path.is_file() and file_path.resolve() != zip_path.resolve():
                zf.write(file_path, arcname=str(file_path.relative_to(reports_dir)))
    return zip_path
