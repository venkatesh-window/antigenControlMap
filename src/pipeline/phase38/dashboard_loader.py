"""Fail-closed dashboard state loader for Phase 38 Bulk RNA-seq outputs."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from config.settings import get_settings


def load_phase38_dashboard_state(reports_dir: Path | None = None) -> dict[str, Any]:
    """Load real Phase 38 PyDESeq2 results if present; never surface synthetic fixtures as real data."""
    rep_dir = Path(reports_dir) if reports_dir is not None else get_settings().reports_dir
    res_path = rep_dir / "phase38" / "runtime_real_run" / "phase38_deseq2_results.json"
    if not res_path.exists():
        return {
            "status": "AWAITING_REAL_BULK_RNASEQ_DATA",
            "is_real_experimental_data": False,
            "data_provenance_class": "NONE_SUPPLIED",
            "results_path": "reports/phase38/runtime_real_run/phase38_deseq2_results.json",
            "message": (
                "No real bulk RNA-seq raw integer-count dataset has been ingested yet. "
                "Upload a validated raw-count package in the Phase 37/38 upload panel to run PyDESeq2. "
                "Synthetic test fixtures remain strictly isolated under tests/phase38/fixtures/."
            ),
            "payload": None,
        }

    try:
        payload = json.loads(res_path.read_text(encoding="utf-8"))
    except Exception as exc:
        return {
            "status": "LOAD_ERROR",
            "is_real_experimental_data": False,
            "data_provenance_class": "ERROR",
            "results_path": "reports/phase38/runtime_real_run/phase38_deseq2_results.json",
            "message": f"Failed to read Phase 38 DESeq2 JSON: {exc}",
            "payload": None,
        }

    if payload.get("data_provenance_class") != "REAL_EXPERIMENTAL_DATA":
        return {
            "status": "BLOCKED_NON_REAL_DATA",
            "is_real_experimental_data": False,
            "data_provenance_class": str(payload.get("data_provenance_class", "UNKNOWN")),
            "results_path": "reports/phase38/runtime_real_run/phase38_deseq2_results.json",
            "message": (
                "Refused to display non-real bulk RNA-seq output in the real-data dashboard tab "
                f"(data_provenance_class={payload.get('data_provenance_class')})."
            ),
            "payload": None,
        }

    return {
        "status": "REAL_DATA_LOADED",
        "is_real_experimental_data": True,
        "data_provenance_class": "REAL_EXPERIMENTAL_DATA",
        "results_path": "reports/phase38/runtime_real_run/phase38_deseq2_results.json",
        "message": "Real bulk RNA-seq PyDESeq2 results loaded (RNA abundance only — NOT surface protein).",
        "payload": payload,
    }
