"""Read-only Phase 7 report, pseudobulk, figure, and status loaders for Streamlit (never downloads weights)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from config.settings import get_settings

VALID_PHASE7_STATUS_BADGES = {
    "implemented": "IMPLEMENTED",
    "tested_locally": "TESTED_LOCALLY",
    "executed_in_cloud": "EXECUTED_IN_CLOUD",
    "independently_validated": "INDEPENDENTLY_VALIDATED",
    "experimentally_validated": "EXPERIMENTALLY_VALIDATED",
    "deferred": "DEFERRED",
    "not_executed": "NOT_EXECUTED",
}


def get_phase7_dir() -> Path:
    return get_settings().reports_dir / "phase7"


def load_phase7_json(filename: str) -> tuple[dict[str, Any] | None, str | None]:
    path = get_phase7_dir() / filename
    if not path.exists():
        return None, f"Missing `{path.name}`. Run `python -m src.pillars.phase7_execution --no-execute-model`."
    try:
        return json.loads(path.read_text(encoding="utf-8")), None
    except Exception as exc:
        return None, f"Could not parse `{path.name}`: {exc}"


def load_phase7_csv(filename: str) -> tuple[pd.DataFrame | None, str | None]:
    path = get_phase7_dir() / filename
    if not path.exists():
        return None, f"Missing `{path.name}`. Run `python -m src.pillars.phase7_execution --no-execute-model`."
    try:
        return pd.read_csv(path), None
    except Exception as exc:
        return None, f"Could not read `{path.name}`: {exc}"


def load_phase7_figure(filename: str) -> Path | None:
    path = get_phase7_dir() / "figures" / filename
    return path if path.exists() and path.is_file() else None


def render_p7_csv_download(df: pd.DataFrame | None, filename: str, label: str = "Download CSV") -> None:
    if df is None or df.empty:
        return
    st.download_button(
        label=label,
        data=df.to_csv(index=False).encode("utf-8"),
        file_name=filename,
        mime="text/csv",
    )


def format_phase7_status_pill(status_key: str) -> str:
    clean = str(status_key).strip().lower()
    return f"`[{VALID_PHASE7_STATUS_BADGES.get(clean, clean.upper())}]`"


def render_phase7_status_banner() -> dict[str, Any] | None:
    """Display truthful Phase 7 execution statuses (never green success for deferred GPU inference)."""
    manifest, err = load_phase7_json("phase7_manifest.json")
    if err or not manifest:
        st.warning("Phase 7 reports not yet generated (`phase7_manifest.json` missing).")
        return None

    cg_exec = bool(manifest.get("cellgemma_inference_executed", False))
    hw = manifest.get("hardware") or {}
    plat = manifest.get("platform", "unknown")
    gpu_lbl = f"{hw.get('gpu_name')} ({hw.get('total_gpu_vram_gb')} GB)" if hw.get("cuda_available") else "CPU-only (No CUDA GPU)"

    if cg_exec:
        st.warning(
            f"Phase 7 Cloud Status `{plat}` | `{gpu_lbl}` | CellGemma Inference: `[EXECUTED_IN_CLOUD]` "
            f"({manifest.get('executed_perturbations')}/{manifest.get('planned_perturbations')}; "
            "decoders `jurkat`/`tahoe` are OUT-OF-CONTEXT for B-ALL)."
        )
    else:
        st.info(
            f"Phase 7 Status `{plat}` | `{gpu_lbl}` | Pipeline & Audit: `[IMPLEMENTED]` / `[TESTED_LOCALLY]` | "
            f"Cloud CellGemma Inference: `[DEFERRED]` / `[NOT_EXECUTED]` (`0/{manifest.get('planned_perturbations')}`, "
            "weights NOT downloaded) | Sample-Level Pseudobulk B-ALL Validation: `[INDEPENDENTLY_VALIDATED]` | "
            "Wet-Lab Surface Rescue: `[NOT_EXECUTED]`."
        )
    return manifest
