"""Read-only Phase 8 report, target-visibility, conventional benchmark & status loaders for Streamlit."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from config.settings import get_settings

VALID_PHASE8_STATUS_BADGES = {
    "implemented": "IMPLEMENTED",
    "tested_locally": "TESTED_LOCALLY",
    "executed_in_cloud": "EXECUTED_IN_CLOUD",
    "independently_validated": "INDEPENDENTLY_VALIDATED",
    "experimentally_validated": "EXPERIMENTALLY_VALIDATED",
    "deferred": "DEFERRED",
    "not_executed": "NOT_EXECUTED",
}


def get_phase8_dir() -> Path:
    return get_settings().reports_dir / "phase8"


def load_phase8_json(filename: str) -> tuple[dict[str, Any] | None, str | None]:
    path = get_phase8_dir() / filename
    if not path.exists():
        return None, f"Missing `{path.name}`. Run `python -m src.pillars.phase8_execution --no-execute-model`."
    try:
        return json.loads(path.read_text(encoding="utf-8")), None
    except Exception as exc:
        return None, f"Could not parse `{path.name}`: {exc}"


def load_phase8_csv(filename: str) -> tuple[pd.DataFrame | None, str | None]:
    path = get_phase8_dir() / filename
    if not path.exists():
        return None, f"Missing `{path.name}`. Run `python -m src.pillars.phase8_execution --no-execute-model`."
    try:
        return pd.read_csv(path), None
    except Exception as exc:
        return None, f"Could not read `{path.name}`: {exc}"


def load_phase8_figure(filename: str) -> Path | None:
    path = get_phase8_dir() / "figures" / filename
    return path if path.exists() and path.is_file() else None


def render_p8_csv_download(df: pd.DataFrame | None, filename: str, label: str = "Download CSV") -> None:
    if df is None or df.empty:
        return
    st.download_button(
        label=label,
        data=df.to_csv(index=False).encode("utf-8"),
        file_name=filename,
        mime="text/csv",
    )


def format_phase8_status_pill(status_key: str) -> str:
    clean = str(status_key).strip().lower()
    return f"`[{VALID_PHASE8_STATUS_BADGES.get(clean, clean.upper())}]`"


def render_phase8_status_banner() -> dict[str, Any] | None:
    """Display truthful Phase 8 status labels (never claims GPU execution when deferred)."""
    manifest, err = load_phase8_json("phase8_manifest.json")
    if err or not manifest:
        st.warning("Phase 8 reports not yet generated (`phase8_manifest.json` missing).")
        return None

    cg_exec = bool(manifest.get("cellgemma_inference_executed", False))
    vis_ok = bool((manifest.get("cd19_target_visibility") or {}).get("cd19_visible_in_primary_top1000", False))
    hw = manifest.get("hardware") or {}
    plat = manifest.get("platform", "unknown")
    gpu_lbl = f"{hw.get('gpu_name')} ({hw.get('total_gpu_vram_gb')} GB)" if hw.get("cuda_available") else "CPU-only (No CUDA GPU)"

    if cg_exec:
        st.warning(
            f"Phase 8 `{plat}` | `{gpu_lbl}` | CD19 Top-1k Visible: `{vis_ok}` | CellGemma Inference: `[EXECUTED_IN_CLOUD]` "
            f"({manifest.get('executed_perturbations')}/{manifest.get('planned_perturbations')}; decoders `jurkat`/`tahoe` out-of-context for B-ALL)."
        )
    else:
        st.info(
            f"Phase 8 `{plat}` | `{gpu_lbl}` | CD19 Top-1k Visibility: `[TESTED_LOCALLY]` (`visible={vis_ok}`) | "
            f"Cloud CellGemma Inference: `[DEFERRED]` / `[NOT_EXECUTED]` (`0/{manifest.get('planned_perturbations')}`) | "
            "Conventional B-ALL Benchmark & Trade-Offs: `[INDEPENDENTLY_VALIDATED]` | Wet-Lab Surface Rescue: `[NOT_EXECUTED]`."
        )
    return manifest
