"""Phase 9 End-to-End Orchestrator: Controlled Cloud CellGemma Pilot Gate, Validation & Ranking."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import random
import subprocess
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.cellgemma.inference_engine import run_phase9_cellgemma_inference
from src.cellgemma.target_visibility import OFFICIAL_TOP_K
from src.cloud.cloud_checkpoint import CheckpointManager
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION, detect_cloud_platform
from src.cloud.cloud_storage import export_reports_zip, resolve_cloud_storage_paths, sync_reports_to_persistent_storage
from src.validation.phase7_statistical_validation import run_phase7_pseudoreplication_and_cohort_audit
from src.validation.phase9_validation_and_ranking import (
    build_phase9_six_antigen_matrices,
    compute_phase9_six_pillar_ranking,
    validate_phase9_predictions_against_ball,
    write_phase9_wetlab_validation_boundary,
)


def _git_sha(repo_root: Path) -> str:
    try:
        r = subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(repo_root), capture_output=True, text=True, timeout=5, check=False)
        return r.stdout.strip() or "unknown"
    except Exception:
        return "unknown"


def _generate_phase9_figure(
    *,
    p9_dir: Path,
    pred_df: pd.DataFrame,
    six_df: pd.DataFrame,
    ev_df: pd.DataFrame,
) -> list[str]:
    fig_dir = p9_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    figs: list[str] = []

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.2), dpi=160)

    # Panel A: Prediction category & Stage 1 execution breakdown (strictly shows missing/deferred if 0 executed)
    if pred_df is not None and not pred_df.empty and "prediction_category" in pred_df.columns:
        counts = pred_df["prediction_category"].value_counts()
        labels = [str(k) for k in counts.index]
        vals = [int(v) for v in counts.values]
        colors = [
            "#0f766e" if "genuine" in lbl else ("#0284c7" if "fallback" in lbl else ("#94a3b8" if "skipped" in lbl or "not_executed" in lbl else "#dc2626"))
            for lbl in labels
        ]
        y = np.arange(len(labels))
        ax1.barh(y, vals, color=colors, edgecolor="#1e293b", linewidth=0.6)
        for i, v in enumerate(vals):
            ax1.text(v + 0.8, i, str(v), va="center", fontsize=8.5)
        ax1.set_yticks(y)
        ax1.set_yticklabels(labels, fontsize=8)
        ax1.set_xlim(0, max(vals) * 1.12 + 2)
        ax1.set_xlabel("Perturbation x Antigen Rows (Total = 78)")
        ax1.set_title("A. Phase 9 CellGemma Prediction Category Breakdown\n(Genuine Stage 1 Residual vs. Fallback vs. Deferred)", fontsize=9.5)

    # Panel B: Preserved vs. Updated Six-Pillar Top 6 Index
    if six_df is not None and not six_df.empty:
        top6 = six_df.head(6).iloc[::-1]
        y2 = np.arange(len(top6))
        h = 0.35
        ax2.barh(y2 - h / 2, top6["phase8_index"], height=h, color="#64748b", label="Phase 8 Baseline Index")
        ax2.barh(y2 + h / 2, top6["phase9_index"], height=h, color="#0f766e", label="Phase 9 Index (Cap <= 0.70)")
        ax2.axvline(0.70, color="#dc2626", linestyle="--", linewidth=1.2, label="Surface-Proof Ceiling (0.70)")
        ax2.set_yticks(y2)
        ax2.set_yticklabels(top6["gene_symbol"], fontsize=9)
        ax2.set_xlim(0, 0.78)
        ax2.set_xlabel("Integrated Six-Pillar Score (Surface Rescue Proven = False)")
        ax2.set_title("B. Phase 9 Six-Pillar Top 6 Candidates", fontsize=9.5)
        ax2.legend(fontsize=7.6, loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=2, frameon=True)

    fig.tight_layout()
    p1 = fig_dir / "phase9_execution_and_tradeoff_summary.png"
    fig.savefig(p1, bbox_inches="tight")
    plt.close(fig)
    figs.append(str(p1))
    return figs


def run_phase9_pipeline(
    *,
    settings: AppSettings | None = None,
    execute_model: bool = False,
    allow_model_download: bool = False,
    allow_pilot_only: bool = False,
    query_live_hf: bool = True,
    fetch_decoder_jsons: bool = True,
    top_k: int = OFFICIAL_TOP_K,
    sync_cloud_drive: bool = False,
    create_zip: bool = True,
    ingest_predictions_csv: Path | None = None,
    run_visibility_audit: bool = True,
    random_seed: int = 42,
) -> dict[str, Any]:
    """Run complete reproducible Phase 9 pipeline across single-load pilot gate, validation, trade-offs & ranking."""
    random.seed(random_seed)
    np.random.seed(random_seed)
    os.environ["PYTHONHASHSEED"] = str(random_seed)

    cfg = settings or get_settings()
    p9_dir = cfg.reports_dir / "phase9"
    p9_dir.mkdir(parents=True, exist_ok=True)
    platform_name = detect_cloud_platform()
    storage = resolve_cloud_storage_paths(platform_name=platform_name, settings=cfg)
    p9_ckpt_dir = storage.checkpoints_dir / "phase9"
    ckpt = CheckpointManager(p9_ckpt_dir, random_seed=random_seed)

    # Check if user placed an imported remote cloud CSV inside reports/phase9/cloud_imports if not passed explicitly
    auto_imp = p9_dir / "cloud_imports" / "phase9_cellgemma_predictions.csv"
    eff_ingest = ingest_predictions_csv if ingest_predictions_csv is not None else (auto_imp if auto_imp.exists() else None)

    cg_res = run_phase9_cellgemma_inference(
        settings=cfg,
        execute_model=execute_model,
        allow_model_download=allow_model_download,
        allow_pilot_only=allow_pilot_only,
        query_live_hf=query_live_hf,
        fetch_decoder_jsons=fetch_decoder_jsons,
        top_k=top_k,
        random_seed=random_seed,
        models_cache_dir=storage.models_dir,
        checkpoint_dir=p9_ckpt_dir / "cellgemma_tasks",
        ingest_predictions_csv=eff_ingest,
        run_visibility_audit=run_visibility_audit,
    )
    ckpt.save_stage(
        "p9_cellgemma_pilot_and_suite",
        status="completed" if cg_res["cellgemma_inference_executed"] else "deferred",
        outputs=[Path(cg_res["predictions_csv"]), Path(cg_res["pilot_json"])],
    )

    p7_sample_p = cfg.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv"
    if p7_sample_p.exists():
        sample_df = pd.read_csv(p7_sample_p)
    else:
        sample_df = run_phase7_pseudoreplication_and_cohort_audit(settings=cfg)["sample_level_df"]

    pred_val = validate_phase9_predictions_against_ball(
        cellgemma_predictions_df=cg_res["predictions_df"],
        sample_level_ball_df=sample_df,
        settings=cfg,
    )
    ag_mats = build_phase9_six_antigen_matrices(
        settings=cfg,
        cellgemma_predictions_df=cg_res["predictions_df"],
    )
    six_df = compute_phase9_six_pillar_ranking(
        settings=cfg,
        cellgemma_predictions_df=cg_res["predictions_df"],
        validation_df=pred_val["validation_df"],
    )
    wetlab_md = write_phase9_wetlab_validation_boundary(cfg)
    figs = _generate_phase9_figure(
        p9_dir=p9_dir,
        pred_df=cg_res["predictions_df"],
        six_df=six_df,
        ev_df=ag_mats["antigen_matrix_df"],
    )

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    hw = json.loads((p9_dir / "phase9_runtime_report.json").read_text(encoding="utf-8"))
    git_sha = _git_sha(cfg.project_root)

    status_registry = {
        "phase9_cloud_orchestration_and_pilot_gate": "implemented",
        "phase9_pre_cloud_validation_and_unit_tests": "tested_locally",
        "cellgemma_live_cloud_inference": "executed_in_cloud" if cg_res["cellgemma_inference_executed"] else "deferred",
        "cellgemma_weights_download": "executed_in_cloud" if cg_res["weights_downloaded"] else "not_executed",
        "cellgemma_model_load": "executed_in_cloud" if cg_res["model_loaded"] else "not_executed",
        "pilot_a_znf143_jurkat": (
            "executed_in_cloud"
            if bool((cg_res["pilot_gate"].get("criteria") or {}).get("2_both_pilots_completed"))
            else ("deferred" if not cg_res["cellgemma_inference_executed"] else "not_executed")
        ),
        "pilot_b_panobinostat_tahoe": (
            "executed_in_cloud"
            if bool((cg_res["pilot_gate"].get("criteria") or {}).get("2_both_pilots_completed"))
            else ("deferred" if not cg_res["cellgemma_inference_executed"] else "not_executed")
        ),
        "genuine_residual_predictions": (
            "executed_in_cloud"
            if cg_res["manifest"].get("genuine_residual_prediction_rows", 0) > 0
            else "not_executed"
        ),
        "independent_ball_benchmark_and_tradeoffs": "independently_validated",
        "wet_lab_surface_restoration_and_cart_killing": "not_executed",
    }

    repro_lines = [
        "# Phase 9 Reproducibility & Provenance Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Git Commit (pre-commit HEAD):** `{git_sha}`",
        f"- **Python / OS:** `{platform.python_version()}` / `{platform.platform()}`",
        f"- **Platform / CUDA / GPU / RAM:** `{platform_name}` / `{hw['cuda_available']}` ({hw.get('gpu_name') or 'None'}) / `{hw.get('system_ram_total_gb')} GB`",
        f"- **Random Seed:** `{random_seed}`",
        f"- **Model & Pinned Revision:** `google/cellgemma-e4b` @ `{PINNED_CELLGEMMA_REVISION}`",
        f"- **Ephemeral Weight Cache Path:** `{storage.models_dir}` (protects 15 GB Drive quota)",
        f"- **Primary CD19-Visible Baseline (top_k={top_k}):** `{cg_res['manifest']['baseline_input_id']}` (`CD19` Source ranks: `{cg_res['manifest']['cd19_source_ranks']}`)",
        "- **Local Command:** `python -m src.pillars.phase9_execution --no-execute-model`",
        "- **Cloud Execution Notebooks:** `notebooks/phase9_colab.ipynb` (`T4 GPU`) and `notebooks/phase9_kaggle.ipynb` (`GPU T4 x2`).",
    ]
    repro_md = p9_dir / "phase9_reproducibility_report.md"
    repro_md.write_text("\n".join(repro_lines) + "\n", encoding="utf-8")

    man_c = cg_res["manifest"]
    sum_lines = [
        "# Phase 9 Live CellGemma Inference Readiness, Pilot Gate & Validation Summary",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Platform Used:** `{platform_name}` (`{hw.get('gpu_name') or 'No CUDA GPU'}`)",
        f"- **Model Weights Downloaded / Loaded:** `{man_c['weights_downloaded']}` / `{man_c['model_loaded']}`",
        f"- **Technical Pilot Gate Decision (execution only; not B-ALL validity):** `{cg_res['pilot_gate'].get('decision')}` | **Executed Perturbations:** `{man_c['executed_perturbations']} / {man_c['planned_perturbations']}`",
        f"- **B-ALL Prediction Eligibility Gate Decision:** `{(cg_res.get('ball_eligibility_gate') or {}).get('decision', 'NOT_ELIGIBLE_FOR_BALL_PREDICTION')}` (`eligible={bool(man_c.get('ball_prediction_eligible', False))}`; context eligibility only, not antigen restoration)",
        f"- **Genuine Stage 1 Residual Rows:** `{man_c['genuine_residual_prediction_rows']}` | **Mean-Global Fallback Rows:** `{man_c['mean_global_fallback_rows']}`",
        f"- **Primary Visible Baseline (`top_k={top_k}`):** `{man_c['baseline_input_id']}` (`CD19` ranks `{man_c['cd19_source_ranks']}`)",
    ]
    sum_md = p9_dir / "phase9_summary.md"
    sum_md.write_text("\n".join(sum_lines) + "\n", encoding="utf-8")

    manifest = {
        "generated_at_utc": now_utc,
        "git_commit": git_sha,
        "platform": platform_name,
        "hardware": hw,
        "random_seed": random_seed,
        "model_id": "google/cellgemma-e4b",
        "model_revision": PINNED_CELLGEMMA_REVISION,
        "weights_downloaded": bool(man_c["weights_downloaded"]),
        "model_loaded": bool(man_c["model_loaded"]),
        "cellgemma_inference_executed": bool(man_c["cellgemma_inference_executed"]),
        "cloud_execution_status": man_c["cloud_execution_status"],
        "pilot_passed": bool(man_c["pilot_passed"]),
        "technical_pilot_passed": bool(man_c.get("technical_pilot_passed", man_c["pilot_passed"])),
        "pilot_gate": cg_res["pilot_gate"],
        "ball_prediction_eligible": bool(man_c.get("ball_prediction_eligible", False)),
        "ball_eligibility_gate": cg_res.get("ball_eligibility_gate") or man_c.get("ball_eligibility_gate"),
        "planned_perturbations": int(man_c["planned_perturbations"]),
        "executed_perturbations": int(man_c["executed_perturbations"]),
        "genuine_residual_prediction_rows": int(man_c["genuine_residual_prediction_rows"]),
        "mean_global_fallback_rows": int(man_c["mean_global_fallback_rows"]),
        "status_classification": status_registry,
        "generated_reports": [
            "reports/phase9/phase9_summary.md",
            "reports/phase9/phase9_manifest.json",
            "reports/phase9/phase9_runtime_report.json",
            "reports/phase9/phase9_decoder_compatibility.json",
            "reports/phase9/phase9_pilot_gate.json",
            "reports/phase9/phase9_ball_eligibility_gate.json",
            "reports/phase9/phase9_cellgemma_manifest.json",
            "reports/phase9/phase9_cellgemma_predictions.csv",
            "reports/phase9/phase9_stage1_emission_summary.csv",
            "reports/phase9/phase9_prediction_validation.csv",
            "reports/phase9/phase9_six_antigen_tradeoffs.csv",
            "reports/phase9/phase9_antigen_evidence_matrix.csv",
            "reports/phase9/phase9_six_pillar_comparison.csv",
            "reports/phase9/phase9_wetlab_validation_plan.md",
            "reports/phase9/phase9_reproducibility_report.md",
        ],
        "figures": figs,
    }
    man_p = p9_dir / "phase9_manifest.json"
    man_p.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    zip_out = (storage.reports_dir.parent / "phase9" / "phase9_reports_bundle.zip") if platform_name != "local_cpu_or_workstation" else (p9_dir / "phase9_reports_bundle.zip")
    zip_p = str(export_reports_zip(p9_dir, zip_out)) if create_zip else None
    if sync_cloud_drive:
        sync_reports_to_persistent_storage(p9_dir, storage.reports_dir.parent / "phase9")

    return {
        "manifest": manifest,
        "manifest_path": str(man_p),
        "summary_md": str(sum_md),
        "wetlab_md": str(wetlab_md),
        "figures": figs,
        "zip_path": zip_p,
        "cg_res": cg_res,
        "pred_validation": pred_val,
        "antigen_matrices": ag_mats,
        "six_pillar_df": six_df,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run Phase 9 Controlled CellGemma Inference & B-ALL Validation")
    parser.add_argument("--execute-cellgemma", action="store_true")
    parser.add_argument("--no-execute-model", action="store_true")
    parser.add_argument("--allow-model-download", action="store_true")
    parser.add_argument("--pilot-only", action="store_true")
    parser.add_argument("--no-live-hf", action="store_true")
    parser.add_argument("--skip-visibility-audit", action="store_true")
    parser.add_argument("--ingest-predictions", type=Path, default=None)
    parser.add_argument("--top-k", type=int, default=OFFICIAL_TOP_K)
    parser.add_argument("--sync-cloud-drive", action="store_true")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args(argv)

    exec_flag = bool(args.execute_cellgemma and not args.no_execute_model)
    res = run_phase9_pipeline(
        execute_model=exec_flag,
        allow_model_download=bool(args.allow_model_download and exec_flag),
        allow_pilot_only=args.pilot_only,
        query_live_hf=not args.no_live_hf,
        top_k=args.top_k,
        sync_cloud_drive=args.sync_cloud_drive,
        ingest_predictions_csv=args.ingest_predictions,
        run_visibility_audit=not args.skip_visibility_audit,
        random_seed=args.seed,
    )
    print(
        json.dumps(
            {
                "manifest_path": res["manifest_path"],
                "cloud_execution_status": res["manifest"]["cloud_execution_status"],
                "pilot_passed": res["manifest"]["pilot_passed"],
                "executed_perturbations": res["manifest"]["executed_perturbations"],
                "genuine_residual_rows": res["manifest"]["genuine_residual_prediction_rows"],
                "fallback_rows": res["manifest"]["mean_global_fallback_rows"],
                "figures": len(res["figures"]),
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
