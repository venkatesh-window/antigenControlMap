"""Shared read-only Phase 10 artifact loaders reusing Phase 9 NaN-honest formatters."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from config.settings import get_settings
from src.visualization.phase9_views import format_nan_honest_table, format_phase9_status_pill

__all__ = [
    "format_nan_honest_table",
    "format_phase9_status_pill",
    "load_phase10_csv",
    "load_phase10_json",
    "render_phase10_decision_banner",
]


def load_phase10_json(filename: str) -> tuple[dict[str, Any] | None, Path]:
    cfg = get_settings()
    p = cfg.reports_dir / "phase10" / filename
    if not p.exists():
        return None, p
    try:
        return json.loads(p.read_text(encoding="utf-8")), p
    except Exception:
        return None, p


def load_phase10_csv(filename: str) -> tuple[pd.DataFrame | None, Path]:
    cfg = get_settings()
    p = cfg.reports_dir / "phase10" / filename
    if not p.exists():
        return None, p
    try:
        return pd.read_csv(p), p
    except Exception:
        return None, p


def render_phase10_decision_banner() -> dict[str, Any] | None:
    manifest, p = load_phase10_json("phase10_manifest.json")
    if not manifest:
        st.warning(
            f"Phase 10 manifest not found at `{p}`. Run `python -m src.pillars.phase10_execution --no-execute-model` locally."
        )
        return None
    dec = manifest.get("feasibility_decision") or {}
    code = str(dec.get("outcome_code", "OUTCOME_C_CLOUD_HARDWARE_OR_EXECUTION_DEFERRED"))
    cloud_st = str(manifest.get("cloud_execution_status", "deferred"))
    if code == "OUTCOME_A_CELLGEMMA_EXECUTED_WITH_TARGET_RESIDUALS":
        st.success(f"{format_phase9_status_pill(cloud_st)} | `{code}` — {dec.get('scientific_interpretation', '')}")
    elif code == "OUTCOME_B_MODEL_LOADED_RESIDUALS_INADEQUATE":
        st.warning(f"{format_phase9_status_pill(cloud_st)} | `{code}` — {dec.get('scientific_interpretation', '')}")
    else:
        st.info(f"{format_phase9_status_pill(cloud_st)} | `{code}` — {dec.get('scientific_interpretation', '')}")
    return manifest
