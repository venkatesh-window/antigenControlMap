"""Shared read-only Phase 12 Streamlit helpers reusing NaN-honest formatters."""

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
    "load_phase12_csv",
    "load_phase12_json",
    "load_phase12_text",
    "render_phase12_decision_banner",
]


def load_phase12_json(filename: str) -> tuple[dict[str, Any] | None, Path]:
    cfg = get_settings()
    p = cfg.reports_dir / "phase12" / filename
    if not p.exists():
        return None, p
    try:
        return json.loads(p.read_text(encoding="utf-8")), p
    except Exception:
        return None, p


def load_phase12_csv(filename: str) -> tuple[pd.DataFrame | None, Path]:
    cfg = get_settings()
    p = cfg.reports_dir / "phase12" / filename
    if not p.exists():
        return None, p
    try:
        return pd.read_csv(p), p
    except Exception:
        return None, p


def load_phase12_text(filename: str) -> tuple[str | None, Path]:
    cfg = get_settings()
    p = cfg.reports_dir / "phase12" / filename
    if not p.exists():
        return None, p
    try:
        return p.read_text(encoding="utf-8"), p
    except Exception:
        return None, p


def render_phase12_decision_banner() -> dict[str, Any] | None:
    st_json, p = load_phase12_json("phase12_execution_status.json")
    if not st_json:
        st.warning(
            f"Phase 12 execution status not found at `{p}`. Run `python -m src.pillars.phase12_execution --no-execute-model`."
        )
        return None
    dec = st_json.get("decision") or {}
    code = str(dec.get("outcome_code", "OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE"))
    cloud_st = str(dec.get("cloud_execution_status", "deferred"))
    reason = str(dec.get("reason", ""))
    if code == "OUTCOME_A_GENUINE_CELLGEMMA_INFERENCE_COMPLETED":
        st.success(f"{format_phase9_status_pill(cloud_st)} | `{code}` — {reason}")
    elif code == "OUTCOME_B_MODEL_LOADED_BUT_NO_GENUINE_TARGET_RESIDUAL":
        st.warning(f"{format_phase9_status_pill(cloud_st)} | `{code}` — {reason}")
    elif code in {"OUTCOME_D_MODEL_OR_ADAPTER_INCOMPATIBLE", "OUTCOME_E_PILOT_EXECUTION_FAILED"}:
        st.error(f"{format_phase9_status_pill(cloud_st)} | `{code}` — {reason}")
    else:
        st.info(f"{format_phase9_status_pill(cloud_st)} | `{code}` — {reason}")
    return st_json
