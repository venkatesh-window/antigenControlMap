"""Read-only Phase 13 Streamlit data loaders and banner helpers."""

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
    "load_phase13_csv",
    "load_phase13_json",
    "render_phase13_status_banner",
]


def load_phase13_json(filename: str) -> tuple[dict[str, Any] | None, Path]:
    """Load a Phase 13 JSON artifact from reports/phase13 cleanly."""
    cfg = get_settings()
    path = cfg.reports_dir / "phase13" / filename
    if not path.exists():
        return None, path
    try:
        return json.loads(path.read_text(encoding="utf-8")), path
    except Exception:
        return None, path


def load_phase13_csv(filename: str) -> tuple[pd.DataFrame | None, Path]:
    """Load a Phase 13 CSV artifact cleanly without mutating NaNs."""
    cfg = get_settings()
    path = cfg.reports_dir / "phase13" / filename
    if not path.exists():
        return None, path
    try:
        return pd.read_csv(path), path
    except Exception:
        return None, path


def render_phase13_status_banner() -> tuple[dict[str, Any] | None, dict[str, Any] | None]:
    """Display truthful summary banner for Phase 13 consolidation and cloud GPU deferral."""
    audit, audit_path = load_phase13_json("phase13_project_audit.json")
    manifest, _ = load_phase13_json("phase13_manifest.json")
    if not audit:
        st.warning(f"Phase 13 artifacts not yet generated at `{audit_path}`. Run `python -m src.pillars.phase13_integration`.")
        return None, manifest

    outcome = str(audit.get("phase12_outcome_code") or "OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE")
    st.warning(
        f"**Research Boundary Alert:** CellGemma cloud execution remains **{outcome}** "
        f"(`{audit.get('phase12_executed_perturbations', 0)}/{audit.get('phase12_planned_perturbations', 13)}` GPU perturbations executed), "
        f"**Phase 11 was never implemented** (0 commits), wet-lab validation count = **0**, "
        f"`surface_cd19_restoration_proven = False`, and budget = **INR {audit.get('budget_inr', 0)}**."
    )
    return audit, manifest
