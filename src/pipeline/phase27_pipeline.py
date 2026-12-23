"""Resumable CLI orchestrator for the Phase 27 automated research pipeline.

Usage:
    python -m src.pipeline.phase27_pipeline
    python -m src.pipeline.phase27_pipeline --resume
    python -m src.pipeline.phase27_pipeline --stages stage_d,stage_e,plots,report
    python -m src.pipeline.phase27_pipeline --cellgemma-bundle path/to/jak1_raw_output.jsonl
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

from src.pipeline.phase27.common import (
    DEFAULT_PATHS,
    load_pipeline_state,
    save_stage_state,
    setup_logger,
)
from src.pipeline.phase27.plots import generate_phase27_figures
from src.pipeline.phase27.report_builder import build_phase27_report_and_manifest
from src.pipeline.phase27.stage_a_gse214319 import run_stage_a
from src.pipeline.phase27.stage_b_deseq2 import run_stage_b
from src.pipeline.phase27.stage_c_pathways import run_stage_c
from src.pipeline.phase27.stage_d_chembl_discovery import run_stage_d
from src.pipeline.phase27.stage_e_integration import run_stage_e

ALL_STAGES = ("stage_a", "stage_b", "stage_c", "stage_d", "stage_e", "plots", "report")


def run_pipeline(
    *,
    stages: list[str] | None = None,
    resume: bool = True,
    refresh_apis: bool = False,
    cellgemma_bundle: Path | None = None,
) -> dict[str, Any]:
    paths = DEFAULT_PATHS
    paths.ensure_dirs()
    state_path = paths.reports_dir / "pipeline_state.json"
    logger = setup_logger("phase27.pipeline", paths.logs_dir / "pipeline.log")

    selected = stages or list(ALL_STAGES)
    unknown = [s for s in selected if s not in ALL_STAGES]
    if unknown:
        raise ValueError(f"Unknown stage(s): {unknown}. Valid stages: {list(ALL_STAGES)}")

    state = load_pipeline_state(state_path)
    results: dict[str, Any] = {}
    figure_entries: list[dict[str, Any]] = []

    for st in selected:
        prev = state.get("stages", {}).get(st, {})
        if resume and prev.get("status") == "completed" and st not in ("report",):
            logger.info("Skipping %s (already completed; use --no-resume to rerun).", st)
            if st == "plots":
                figure_entries = prev.get("summary", {}).get("figures", [])
            results[st] = {"status": "skipped_resumed"}
            continue
        try:
            if st == "stage_a":
                res = run_stage_a(paths, refresh=refresh_apis)
                save_stage_state(state_path, st, "completed", {"n_samples_matched": res["validation"]["n_samples_matched"]})
            elif st == "stage_b":
                res = run_stage_b(paths)
                save_stage_state(state_path, st, "completed", {"cell_lines": res["validation"]["cell_lines_tested"]})
            elif st == "stage_c":
                res = run_stage_c(paths)
                save_stage_state(state_path, st, "completed", {"n_derived_targets": res["n_derived_targets_for_stage_d"]})
            elif st == "stage_d":
                res = run_stage_d(paths, refresh=refresh_apis)
                save_stage_state(state_path, st, "completed", {"n_compounds": res["n_unique_compounds_discovered"]})
            elif st == "stage_e":
                res = run_stage_e(paths, cellgemma_output_path=cellgemma_bundle)
                save_stage_state(state_path, st, "completed", {"n_ranked_pairs": res["n_ranked_pairs"], "cellgemma_status": res["cellgemma_status"]})
            elif st == "plots":
                figure_entries = generate_phase27_figures(paths)
                res = {"figures": figure_entries}
                save_stage_state(state_path, st, "completed", {"n_figures": len(figure_entries), "figures": figure_entries})
            elif st == "report":
                res = build_phase27_report_and_manifest(paths, figure_entries=figure_entries)
                save_stage_state(state_path, st, "completed", res)
            results[st] = res
        except Exception as exc:
            save_stage_state(state_path, st, "failed", {"error": f"{type(exc).__name__}: {exc}"})
            logger.exception("Stage %s failed: %s", st, exc)
            raise
    return results


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run the isolated Phase 27 CAR-T antigen-restoration pipeline.")
    parser.add_argument(
        "--stages",
        type=str,
        default=",".join(ALL_STAGES),
        help=f"Comma-separated subset of stages ({', '.join(ALL_STAGES)}).",
    )
    parser.add_argument("--no-resume", action="store_true", help="Re-run stages even if marked completed.")
    parser.add_argument("--refresh-apis", action="store_true", help="Bypass cached GEO/UniProt/ChEMBL/PubChem files.")
    parser.add_argument("--cellgemma-bundle", type=Path, default=None, help="Optional verified CellGemma JSONL output.")
    args = parser.parse_args(argv)

    stages = [s.strip() for s in args.stages.split(",") if s.strip()]
    run_pipeline(
        stages=stages,
        resume=not args.no_resume,
        refresh_apis=args.refresh_apis,
        cellgemma_bundle=args.cellgemma_bundle,
    )
    print("Phase 27 pipeline completed successfully.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
