"""Read-only Phase 6 report, figure, and manuscript loaders for Streamlit (never downloads weights)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from config.settings import get_settings


def get_phase6_dir() -> Path:
    return get_settings().reports_dir / "phase6"


def load_phase6_json(filename: str) -> tuple[dict[str, Any] | None, str | None]:
    path = get_phase6_dir() / filename
    if not path.exists():
        return None, f"Missing `{path.name}`. Run `python -m src.pillars.phase6_consolidation`."
    try:
        return json.loads(path.read_text(encoding="utf-8")), None
    except Exception as exc:
        return None, f"Could not parse `{path.name}`: {exc}"


def load_phase6_csv(filename: str) -> tuple[pd.DataFrame | None, str | None]:
    path = get_phase6_dir() / filename
    if not path.exists():
        return None, f"Missing `{path.name}`. Run `python -m src.pillars.phase6_consolidation`."
    try:
        return pd.read_csv(path), None
    except Exception as exc:
        return None, f"Could not read `{path.name}`: {exc}"


def load_phase6_figure(filename: str) -> Path | None:
    path = get_phase6_dir() / "figures" / filename
    return path if path.exists() and path.is_file() else None


def render_p6_csv_download(df: pd.DataFrame, filename: str, label: str = "Download CSV") -> None:
    if df is None or df.empty:
        return
    st.download_button(
        label=label,
        data=df.to_csv(index=False).encode("utf-8"),
        file_name=filename,
        mime="text/csv",
    )


def render_phase6_status_banner() -> dict[str, Any] | None:
    """Display factual Phase 6 execution status without misleading success badges for deferred inference."""
    manifest, err = load_phase6_json("phase6_manifest.json")
    if err or not manifest:
        st.warning("Phase 6 reports not yet generated (`phase6_manifest.json` missing).")
        return None
    cg_exec = bool(manifest.get("cellgemma_inference_executed", False))
    hw = manifest.get("hardware") or {}
    plat = manifest.get("platform", "unknown")
    gpu_lbl = f"{hw.get('gpu_name')} ({hw.get('gpu_vram_gb')} GB)" if hw.get("cuda_available") else "CPU-only (No CUDA GPU)"
    if cg_exec:
        st.warning(
            f"Phase 6 Cloud Status: `{plat}` | `{gpu_lbl}` | CellGemma Executed: `True` "
            f"(`{manifest.get('executed_perturbations')}/{manifest.get('planned_perturbations')}` using OUT-OF-CONTEXT decoders `jurkat`/`tahoe`; not B-ALL validated)."
        )
    else:
        st.info(
            f"Phase 6 Execution Status: `{plat}` | `{gpu_lbl}` | CellGemma Inference: `Not executed` (`0/{manifest.get('planned_perturbations')}`, weights NOT downloaded locally) | Independent B-ALL RNA, BCP-ALL AbSeq Surfaceome, 7-Tier Drug Audit & Manuscript Executed on CPU."
        )
    return manifest
