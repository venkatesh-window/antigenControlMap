"""Shared read-only Phase 14 Streamlit helpers with NaN-honest formatting & CSV exports."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from config.settings import get_settings
from src.visualization.phase9_views import format_nan_honest_table

__all__ = [
    "format_nan_honest_table",
    "load_p14_csv",
    "load_p14_json",
    "render_p14_csv_download",
    "render_p14_header_banner",
]


def load_p14_csv(rel_path: str) -> tuple[pd.DataFrame | None, Path]:
    cfg = get_settings()
    p = cfg.reports_dir / "phase14" / rel_path
    if not p.exists():
        return None, p
    try:
        return pd.read_csv(p), p
    except Exception:
        return None, p


def load_p14_json(rel_path: str) -> tuple[dict[str, Any] | None, Path]:
    cfg = get_settings()
    p = cfg.reports_dir / "phase14" / rel_path
    if not p.exists():
        return None, p
    try:
        return json.loads(p.read_text(encoding="utf-8")), p
    except Exception:
        return None, p


def render_p14_csv_download(df: pd.DataFrame | None, label: str, filename: str, key: str) -> None:
    if df is not None and not df.empty:
        st.download_button(
            label=label,
            data=df.to_csv(index=False).encode("utf-8"),
            file_name=filename,
            mime="text/csv",
            key=key,
        )


def render_p14_header_banner() -> None:
    audit, _ = load_p14_json("phase14_cellgemma_audit.json")
    outcome = (audit or {}).get("outcome_label", "BLOCKED_LOCAL_HARDWARE_AND_NO_B_ALL_DECODER")
    st.warning(
        f"**Phase 14 Scientific Guardrail:** Budget **INR 0** | CellGemma Status: **NOT EXECUTED** (`{outcome}`) | "
        "No B-ALL decoder exists (`jurkat` T-ALL & `tahoe` solid tumor are OUT-OF-CONTEXT) | "
        "`surface_protein_restoration_proven = False` | No clinically validated treatment recommendation."
    )
