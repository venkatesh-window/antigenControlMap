"""Single entrypoint and read-only dashboard loader for the Phase 37 pipeline."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from config.settings import get_settings

from .ingestion import IngestedPackage, IngestionError, ingest_experimental_package
from .outcomes import classify_hypotheses_and_outcomes
from .qc import QCBundle, run_full_qc
from .reporting import generate_phase37_outputs
from .schemas import ALLOWED_PROVENANCE_CLASSES, POWERED_BIO_REPS_FOR_FAILURE
from .statistics import StatsBundle, run_preregistered_statistics


def run_phase37_pipeline(
    input_dir: Path | str,
    output_dir: Path | str,
    *,
    data_provenance_class: str,
    expected_sha256: dict[str, str] | None = None,
    sha256_file: Path | str | None = None,
    strict_ingestion: bool = True,
    powered_min_n: int = POWERED_BIO_REPS_FOR_FAILURE,
) -> dict[str, Any]:
    """Execute end-to-end immutable ingestion -> QC -> stats -> outcomes -> report bundle."""
    if data_provenance_class not in ALLOWED_PROVENANCE_CLASSES:
        raise IngestionError([
            f"data_provenance_class must be one of {sorted(ALLOWED_PROVENANCE_CLASSES)}, got '{data_provenance_class}'."
        ])

    # Safety guard: forbid writing synthetic test outputs into the real experimental-data folder
    out_resolved = Path(output_dir).resolve()
    if data_provenance_class == "SYNTHETIC_TEST_FIXTURE" and "experimental" in out_resolved.parts and "tests" not in out_resolved.parts:
        raise IngestionError([
            f"Refusing to write SYNTHETIC_TEST_FIXTURE outputs into experimental directory: {out_resolved}"
        ])

    pkg: IngestedPackage = ingest_experimental_package(
        input_dir,
        data_provenance_class=data_provenance_class,
        expected_sha256=expected_sha256,
        sha256_file=sha256_file,
        strict=strict_ingestion,
    )
    if not pkg.is_valid:
        return {
            "pipeline": "phase37_prospective_experimental_analysis",
            "data_provenance_class": data_provenance_class,
            "ingestion_status": pkg.status,
            "errors": pkg.errors,
            "warnings": pkg.warnings,
            "input_files": pkg.file_records,
        }

    qc: QCBundle = run_full_qc(pkg)
    stats: StatsBundle = run_preregistered_statistics(
        qc,
        raw_cell_health=pkg.tables.get("cell_health_results"),
    )
    outcomes_df = classify_hypotheses_and_outcomes(
        stats,
        data_provenance_class=data_provenance_class,
        powered_min_n=powered_min_n,
    )
    return generate_phase37_outputs(
        out_path := Path(output_dir),
        pkg=pkg,
        qc=qc,
        stats=stats,
        outcomes_df=outcomes_df,
    )


def load_phase37_dashboard_state(reports_dir: Path | None = None) -> dict[str, Any]:
    """Load real Phase 37 experimental run results if present; never fabricate or load synthetic fixtures."""
    rep_dir = Path(reports_dir) if reports_dir is not None else get_settings().reports_dir
    res_path = rep_dir / "phase37" / "runtime_real_run" / "phase37_results.json"
    if not res_path.exists():
        return {
            "status": "AWAITING_REAL_EXPERIMENTAL_DATA",
            "is_real_experimental_data": False,
            "data_provenance_class": "NONE_SUPPLIED",
            "results_path": "reports/phase37/runtime_real_run/phase37_results.json",
            "message": (
                "No real wet-lab experimental data package has been ingested yet. "
                "Phase 37 synthetic test fixtures remain isolated under tests/phase37/fixtures/ "
                "and are never displayed as biological evidence."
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
            "results_path": "reports/phase37/runtime_real_run/phase37_results.json",
            "message": f"Failed to read Phase 37 results JSON: {exc}",
            "payload": None,
        }

    # Fail-closed guard: refuse to surface synthetic fixtures inside the real-data dashboard view
    if payload.get("data_provenance_class") != "REAL_EXPERIMENTAL_DATA":
        return {
            "status": "BLOCKED_NON_REAL_DATA",
            "is_real_experimental_data": False,
            "data_provenance_class": str(payload.get("data_provenance_class", "UNKNOWN")),
            "results_path": "reports/phase37/runtime_real_run/phase37_results.json",
            "message": (
                "Refused to display non-real data in the Phase 37 Experimental Validation tab "
                f"(data_provenance_class={payload.get('data_provenance_class')})."
            ),
            "payload": None,
        }

    return {
        "status": "REAL_DATA_LOADED",
        "is_real_experimental_data": True,
        "data_provenance_class": "REAL_EXPERIMENTAL_DATA",
        "results_path": "reports/phase37/runtime_real_run/phase37_results.json",
        "message": "Real experimental data package loaded (in vitro only; NOT clinical efficacy).",
        "payload": payload,
    }


def _cli() -> None:  # pragma: no cover
    ap = argparse.ArgumentParser(description="Run Phase 37 prospective wet-lab analysis pipeline.")
    ap.add_argument("--input-dir", required=True, help="Directory with immutable Phase 36/37 CSV return package.")
    ap.add_argument("--output-dir", required=True, help="Destination directory for reports, CSVs, JSON, and figures.")
    ap.add_argument(
        "--provenance",
        required=True,
        choices=sorted(ALLOWED_PROVENANCE_CLASSES),
        help="Explicitly declare REAL_EXPERIMENTAL_DATA or SYNTHETIC_TEST_FIXTURE.",
    )
    ap.add_argument("--sha256-file", default=None, help="Optional path to sha256sums.txt.")
    args = ap.parse_args()
    res = run_phase37_pipeline(
        args.input_dir,
        args.output_dir,
        data_provenance_class=args.provenance,
        sha256_file=args.sha256_file,
    )
    print(json.dumps({"status": res.get("ingestion_status"), "outcomes": len(res.get("outcomes", []))}, indent=2))


if __name__ == "__main__":  # pragma: no cover
    _cli()
