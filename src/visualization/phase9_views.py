"""Shared helpers and display formatters for Phase 9 Streamlit pages."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from config.settings import get_settings

STATUS_DISPLAY_PILLS: dict[str, str] = {
    "implemented": "[IMPLEMENTED]",
    "tested_locally": "[TESTED LOCALLY]",
    "executed_in_cloud": "[EXECUTED IN CLOUD]",
    "independently_validated": "[INDEPENDENTLY VALIDATED]",
    "experimentally_validated": "[EXPERIMENTALLY VALIDATED]",
    "deferred": "[DEFERRED - CLOUD GPU PENDING]",
    "not_executed": "[NOT EXECUTED]",
    "skipped_hardware": "[SKIPPED - HARDWARE GATE]",
    "skipped_model_incompatible": "[SKIPPED - MODEL INCOMPATIBLE]",
    "skipped_missing_input": "[SKIPPED - MISSING INPUT]",
    "failed_runtime": "[FAILED RUNTIME]",
}

NAN_SAFE_NUMERIC_COLS: tuple[str, ...] = (
    "predicted_expression",
    "predicted_log2_fc",
    "mean_global_baseline_lfc",
    "uncertainty_std",
    "sign_agreement_fraction",
    "stage1_emission_rate",
    "gpu_vram_peak_gb",
    "spearman_r",
    "spearman_p",
    "spearman_bh_fdr",
    "pearson_r",
    "pearson_p",
    "direction_agreement",
    "mae",
    "rmse",
    "cd19_predicted_lfc",
    "cellgemma_cd19_genuine_residual_lfc",
    "cellgemma_mean_residual_lfc",
    "level3_surface_abseq_rna_surface_rho",
    "level1_rna_pdx_cd44pos_lfc",
)


def format_phase9_status_pill(status: str) -> str:
    """Return explicit ASCII badge for each of the 7+ project execution statuses."""
    key = str(status or "not_executed").strip().lower()
    return STATUS_DISPLAY_PILLS.get(key, f"[{key.upper()}]")


def load_phase9_json(filename: str) -> tuple[dict[str, Any] | None, Path]:
    """Load a Phase 9 JSON artifact from reports/phase9 cleanly."""
    cfg = get_settings()
    p = cfg.reports_dir / "phase9" / filename
    if not p.exists():
        return None, p
    try:
        return json.loads(p.read_text(encoding="utf-8")), p
    except Exception:
        return None, p


def load_phase9_csv(filename: str) -> tuple[pd.DataFrame | None, Path]:
    """Load a Phase 9 CSV artifact from reports/phase9 preserving NaN values."""
    cfg = get_settings()
    p = cfg.reports_dir / "phase9" / filename
    if not p.exists():
        return None, p
    try:
        return pd.read_csv(p), p
    except Exception:
        return None, p


def load_phase9_text(filename: str) -> tuple[str | None, Path]:
    """Load a Phase 9 Markdown/text report cleanly."""
    cfg = get_settings()
    p = cfg.reports_dir / "phase9" / filename
    if not p.exists():
        return None, p
    try:
        return p.read_text(encoding="utf-8"), p
    except Exception:
        return None, p


def format_nan_honest_table(df: pd.DataFrame) -> pd.DataFrame:
    """Format NaN prediction/metric values explicitly as 'NaN (not_executed)' for display—never as zero."""
    if df is None or df.empty:
        return pd.DataFrame()
    out = df.copy()
    for col in out.columns:
        if col in NAN_SAFE_NUMERIC_COLS or pd.api.types.is_float_dtype(out[col]):
            if out[col].isna().any():
                out[col] = out[col].apply(
                    lambda v: "NaN (not_executed)" if pd.isna(v) else (f"{v:.4f}" if isinstance(v, float) else str(v))
                )
    return out


def render_phase9_status_banner() -> dict[str, Any] | None:
    """Render top-level Phase 9 status banner distinguishing executed vs. deferred vs. not_executed."""
    manifest, p = load_phase9_json("phase9_manifest.json")
    if not manifest:
        st.warning(
            f"Phase 9 manifest not found at `{p}`. Run `python -m src.pillars.phase9_execution --no-execute-model` to generate local Phase 9 artifacts."
        )
        return None

    cloud_status = str(manifest.get("cloud_execution_status", "deferred"))
    pilot_passed = bool(manifest.get("pilot_passed", False))
    exec_n = int(manifest.get("executed_perturbations", 0))
    planned_n = int(manifest.get("planned_perturbations", 13))
    genuine_n = int(manifest.get("genuine_residual_prediction_rows", 0))
    fallback_n = int(manifest.get("mean_global_fallback_rows", 0))

    if cloud_status == "executed_in_cloud" and exec_n > 0:
        ball_eligible = bool(manifest.get("ball_prediction_eligible", False))
        st.success(
            f"{format_phase9_status_pill(cloud_status)} | Executed {exec_n}/{planned_n} perturbations | "
            f"Genuine Stage 1 residual rows: {genuine_n} | Mean-global fallback rows: {fallback_n} | "
            f"Technical pilot gate passed: {pilot_passed} | B-ALL prediction eligible: {ball_eligible}. "
            f"Note: jurkat (T-ALL) and tahoe (solid tumors) remain out-of-context for B-ALL, "
            f"and wet-lab validation remains {format_phase9_status_pill('not_executed')}."
        )
    else:
        st.warning(
            f"{format_phase9_status_pill(cloud_status)} | CellGemma Weights Downloaded: {manifest.get('weights_downloaded', False)} | "
            f"Executed Perturbations: {exec_n}/{planned_n} | Genuine Residual Rows: {genuine_n} | "
            f"Local pre-cloud checks are {format_phase9_status_pill('tested_locally')}; "
            f"live inference requires manual free Colab T4 / Kaggle T4 x2 execution and wet-lab validation is {format_phase9_status_pill('not_executed')}."
        )

    st.caption(
        "Evidence Status Taxonomy: "
        "[IMPLEMENTED] Code/pipeline ready | [TESTED LOCALLY] Verified on CPU/pytest | "
        "[EXECUTED IN CLOUD] Completed genuine GPU inference | [INDEPENDENTLY VALIDATED] Tested vs. public cohorts | "
        "[EXPERIMENTALLY VALIDATED] Proven in wet lab | [DEFERRED] Pending free cloud GPU | [NOT EXECUTED] Zero runs."
    )
    return manifest
