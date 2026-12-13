"""Read-only Phase 4 report/figure loaders and UI helpers for Streamlit (never downloads model weights)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from config.settings import get_settings


def get_phase4_dir() -> Path:
    return get_settings().reports_dir / "phase4"


def load_phase4_json(filename: str) -> tuple[dict[str, Any] | None, str | None]:
    path = get_phase4_dir() / filename
    if not path.exists():
        return None, f"Missing `{path.name}`. Run `python -m src.pillars.phase4_pipeline` or the Colab/Kaggle notebook first."
    try:
        return json.loads(path.read_text(encoding="utf-8")), None
    except Exception as exc:
        return None, f"Could not parse `{path.name}`: {exc}"


def load_phase4_csv(filename: str) -> tuple[pd.DataFrame | None, str | None]:
    path = get_phase4_dir() / filename
    if not path.exists():
        return None, f"Missing `{path.name}`. Run `python -m src.pillars.phase4_pipeline` or the Colab/Kaggle notebook first."
    try:
        return pd.read_csv(path), None
    except Exception as exc:
        return None, f"Could not read `{path.name}`: {exc}"


def load_phase4_figure(filename: str) -> Path | None:
    path = get_phase4_dir() / "figures" / filename
    return path if path.exists() and path.is_file() else None


def render_csv_download(df: pd.DataFrame, filename: str, label: str = "Download CSV") -> None:
    if df is None or df.empty:
        return
    st.download_button(
        label=label,
        data=df.to_csv(index=False).encode("utf-8"),
        file_name=filename,
        mime="text/csv",
    )


def render_phase4_status_banner() -> dict[str, Any] | None:
    """Display factual CellGemma execution & runtime status without triggering downloads."""
    manifest, err = load_phase4_json("phase4_manifest.json")
    if err or not manifest:
        st.warning("Phase 4 outputs are partially available or not yet generated (`phase4_manifest.json` missing).")
        return None
    cg_exec = bool(manifest.get("cellgemma_inference_executed", False))
    hw = manifest.get("hardware") or {}
    platform_name = manifest.get("cloud_platform", hw.get("platform_detected", "unknown"))
    gpu_info = f"{hw.get('gpu_name')} ({hw.get('gpu_vram_gb')} GB)" if hw.get("cuda_available") else "CPU-only (No CUDA GPU)"
    if cg_exec:
        st.info(
            f"Phase 4 Execution Mode: `{platform_name}` | Hardware: `{gpu_info}` | "
            f"CellGemma Inference Executed: `{cg_exec}` (OUT-OF-CONTEXT non-B-ALL decoder: `{manifest.get('selected_decoders')}`)."
        )
    else:
        st.info(
            f"Phase 4 Execution Mode: `{platform_name}` | Hardware: `{gpu_info}` | "
            "CellGemma Inference Executed: `False` (`google/cellgemma-e4b` weights NOT downloaded locally; "
            "Pillars 1-6 and Free-API Drug Discovery ran completely on CPU)."
        )
    return manifest
