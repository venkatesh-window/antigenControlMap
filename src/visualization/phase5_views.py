"""Read-only Phase 5 report/figure loaders and UI banners for Streamlit (never downloads weights)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from config.settings import get_settings


def get_phase5_dir() -> Path:
    return get_settings().reports_dir / "phase5"


def load_phase5_json(filename: str) -> tuple[dict[str, Any] | None, str | None]:
    path = get_phase5_dir() / filename
    if not path.exists():
        return None, f"Missing `{path.name}`. Run `python -m src.pillars.phase5_pipeline` or the Phase 5 cloud notebook."
    try:
        return json.loads(path.read_text(encoding="utf-8")), None
    except Exception as exc:
        return None, f"Could not parse `{path.name}`: {exc}"


def load_phase5_csv(filename: str) -> tuple[pd.DataFrame | None, str | None]:
    path = get_phase5_dir() / filename
    if not path.exists():
        return None, f"Missing `{path.name}`. Run `python -m src.pillars.phase5_pipeline` or the Phase 5 cloud notebook."
    try:
        return pd.read_csv(path), None
    except Exception as exc:
        return None, f"Could not read `{path.name}`: {exc}"


def load_phase5_figure(filename: str) -> Path | None:
    path = get_phase5_dir() / "figures" / filename
    return path if path.exists() and path.is_file() else None


def render_p5_csv_download(df: pd.DataFrame, filename: str, label: str = "Download CSV") -> None:
    if df is None or df.empty:
        return
    st.download_button(
        label=label,
        data=df.to_csv(index=False).encode("utf-8"),
        file_name=filename,
        mime="text/csv",
    )


def render_phase5_status_banner() -> dict[str, Any] | None:
    """Display factual Phase 5 hardware, cloud, and CellGemma inference status."""
    manifest, err = load_phase5_json("phase5_manifest.json")
    if err or not manifest:
        st.warning("Phase 5 outputs not yet generated (`phase5_manifest.json` missing).")
        return None
    cg_exec = bool(manifest.get("cellgemma_inference_executed", False))
    hw = manifest.get("hardware") or {}
    plat = manifest.get("platform", hw.get("platform_detected", "unknown"))
    gpu_info = f"{hw.get('gpu_name')} ({hw.get('gpu_vram_gb')} GB)" if hw.get("cuda_available") else "CPU-only (No CUDA GPU)"
    if cg_exec:
        st.info(
            f"Phase 5 Platform: `{plat}` | Hardware: `{gpu_info}` | CellGemma Executed: `{cg_exec}` "
            f"(`{manifest.get('executed_perturbations')}/{manifest.get('planned_perturbations')}`, OUT-OF-CONTEXT non-B-ALL decoders)."
        )
    else:
        st.info(
            f"Phase 5 Platform: `{plat}` | Hardware: `{gpu_info}` | CellGemma Executed: `False` "
            f"(`0/{manifest.get('planned_perturbations')}` weights NOT downloaded locally; B-ALL GEO, 20-gene HPA, DepMap CN, & Drug Refinement ran on CPU)."
        )
    return manifest
