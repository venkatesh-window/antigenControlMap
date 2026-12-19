"""Kaggle Notebooks Free environment adapter (working/input directories, no Drive dependency)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from config.settings import AppSettings, get_settings
from src.cloud.cloud_storage import CloudWorkspacePaths, resolve_cloud_storage_paths


def setup_kaggle_workspace(
    *,
    kaggle_input_dir: Path = Path("/kaggle/input"),
    kaggle_working_dir: Path | None = None,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Resolve Kaggle Free working directory and inspect pre-attached /kaggle/input datasets."""
    cfg = settings or get_settings()
    working_root = kaggle_working_dir or (
        Path("/kaggle/working/antigenControlMap/phase4")
        if Path("/kaggle/working").exists()
        else None
    )
    paths: CloudWorkspacePaths = resolve_cloud_storage_paths(
        platform_name="kaggle_notebook" if Path("/kaggle/working").exists() else "local_cpu_or_workstation",
        persistent_root=working_root,
        settings=cfg,
    )

    attached_inputs: list[str] = []
    if kaggle_input_dir.exists():
        attached_inputs = [str(p.name) for p in sorted(kaggle_input_dir.iterdir())]

    return {
        "adapter": "kaggle_adapter",
        "kaggle_input_exists": kaggle_input_dir.exists(),
        "attached_input_datasets": attached_inputs,
        "workspace_root": str(paths.workspace_root),
        "reports_dir": str(paths.reports_dir),
        "checkpoints_dir": str(paths.checkpoints_dir),
        "models_dir": str(paths.models_dir),
        "ephemeral_models_outside_working": "/kaggle/working" not in str(paths.models_dir).replace("\\", "/"),
    }
