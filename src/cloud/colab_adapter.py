"""Google Colab Free environment adapter (interactive Drive mount with temporary fallback)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from config.settings import AppSettings, get_settings
from src.cloud.cloud_storage import CloudWorkspacePaths, resolve_cloud_storage_paths


def setup_colab_workspace(
    *,
    mount_drive: bool = True,
    drive_mount_point: str = "/content/drive",
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Configure persistent storage in Google Colab Free or fall back cleanly to temporary local disk."""
    cfg = settings or get_settings()
    mounted = False
    mount_note = "Google Drive not mounted; using temporary runtime workspace."

    if mount_drive:
        try:
            from google.colab import drive  # type: ignore[import-not-found]

            drive.mount(drive_mount_point, force_remount=False)
            mounted = Path(drive_mount_point, "MyDrive").exists()
            mount_note = "Google Drive mounted at /content/drive/MyDrive." if mounted else "Drive mount returned without MyDrive."
        except ImportError:
            mount_note = "Not running inside Google Colab (google.colab unavailable); fallback path used."
        except Exception as exc:
            mount_note = f"Google Drive mount failed ({type(exc).__name__}: {exc}); using temporary disk."

    paths: CloudWorkspacePaths = resolve_cloud_storage_paths(
        platform_name="google_colab" if mounted or Path("/content").exists() else "local_cpu_or_workstation",
        settings=cfg,
    )
    return {
        "adapter": "colab_adapter",
        "drive_mounted": mounted,
        "status_note": mount_note,
        "workspace_root": str(paths.workspace_root),
        "reports_dir": str(paths.reports_dir),
        "checkpoints_dir": str(paths.checkpoints_dir),
        "models_dir": str(paths.models_dir),
    }
