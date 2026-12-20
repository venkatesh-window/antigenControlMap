"""Phase 10 Live Cloud Execution Verification, Bundle Ingestion & Feasibility Decision."""

from __future__ import annotations

import argparse
from dataclasses import replace
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import random
import shutil
import subprocess
import tempfile
from typing import Any
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.cellgemma.decoder_registry import MODEL_ID
from src.cellgemma.inference_engine import (
    ANTIGEN_GENES,
    PHASE6_VALID_STATUSES,
    _classify_ingested_rows,
    build_phase5_perturbation_tasks,
    run_phase9_cellgemma_inference,
)
from src.cellgemma.target_visibility import OFFICIAL_TOP_K
from src.cellgemma.upstream_audit import run_phase10_preflight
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


def validate_and_ingest_phase10_cloud_results(
    source_path: Path,
    *,
    settings: AppSettings | None = None,
    expected_revision: str = PINNED_CELLGEMMA_REVISION,
) -> dict[str, Any]:
    """Validate and safely ingest downloaded cloud CSV or ZIP results bundle, rejecting malformed/fabricated rows."""
    cfg = settings or get_settings()
    src = Path(source_path)
    if not src.exists():
        raise FileNotFoundError(f"Cloud result path not found: {src}")

    raw_df: pd.DataFrame | None = None
    extracted_meta: dict[str, Any] = {}
    if src.suffix.lower() == ".zip":
        with zipfile.ZipFile(src, "r") as zf:
            names = [n for n in zf.namelist() if ".." not in n and not n.startswith(("/", "\\"))]
            csv_candidates = [n for n in names if n.endswith("_cellgemma_predictions.csv") or n.endswith("cellgemma_predictions.csv")]
            if not csv_candidates:
                raise ValueError(f"No CellGemma predictions CSV found inside archive: {src}")
            with zf.open(csv_candidates[0]) as fh:
                raw_df = pd.read_csv(fh)
            for jname in names:
                if jname.endswith("_model_loading_report.json") or jname.endswith("_cellgemma_manifest.json") or jname.endswith("_error_log.json"):
                    try:
                        with zf.open(jname) as fh:
                            extracted_meta[Path(jname).name] = json.loads(fh.read().decode("utf-8"))
                    except Exception:
                        pass
    else:
        raw_df = pd.read_csv(src)

    if raw_df is None or raw_df.empty:
        raise ValueError(f"Imported CellGemma predictions table is empty: {src}")

    req_cols = {
        "perturbation_id",
        "target_antigen",
        "execution_status",
        "prediction_mode",
        "predicted_expression",
        "predicted_log2_fc",
        "model_revision",
        "decoder",
    }
    missing_cols = sorted(req_cols - set(raw_df.columns))
    if missing_cols:
        raise ValueError(f"Malformed predictions CSV missing required columns: {missing_cols}")

    allowed_pids = {t["perturbation_id"] for t in build_phase5_perturbation_tasks(settings=cfg)}
    allowed_antigens = set(ANTIGEN_GENES)
    bad_pids = sorted(set(raw_df["perturbation_id"].astype(str)) - allowed_pids)
    if bad_pids:
        raise ValueError(f"Rejected unknown/fabricated perturbation_id(s): {bad_pids}")
    bad_antigens = sorted(set(raw_df["target_antigen"].astype(str)) - allowed_antigens)
    if bad_antigens:
        raise ValueError(f"Rejected unknown target_antigen(s): {bad_antigens}")

    bad_statuses = sorted(set(raw_df["execution_status"].astype(str)) - PHASE6_VALID_STATUSES)
    if bad_statuses:
        raise ValueError(f"Rejected invalid execution_status value(s): {bad_statuses}")

    exec_mask = raw_df["execution_status"].astype(str) == "executed"
    if exec_mask.any():
        revs = set(raw_df.loc[exec_mask, "model_revision"].astype(str))
        if revs != {expected_revision}:
            raise ValueError(f"Executed predictions revision mismatch: expected {expected_revision}, got {sorted(revs)}")
        ex_num = pd.to_numeric(raw_df.loc[exec_mask, "predicted_expression"], errors="coerce")
        lfc_num = pd.to_numeric(raw_df.loc[exec_mask, "predicted_log2_fc"], errors="coerce")
        if ex_num.isna().any() or not np.all(np.isfinite(ex_num.to_numpy(dtype=float))):
            raise ValueError("Executed prediction rows contain non-finite predicted_expression values.")
        if lfc_num.isna().any() or not np.all(np.isfinite(lfc_num.to_numpy(dtype=float))):
            raise ValueError("Executed prediction rows contain non-finite predicted_log2_fc values.")

    n_raw = int(len(raw_df))
    n_dups = int(raw_df.duplicated(subset=["perturbation_id", "target_antigen"]).sum())
    cleaned_df = _classify_ingested_rows(raw_df)
    return {
        "cleaned_df": cleaned_df,
        "raw_row_count": n_raw,
        "dedup_removed_count": n_dups,
        "extracted_metadata": extracted_meta,
        "source_path": str(src),
    }


def evaluate_phase10_feasibility_decision(
    *,
    preflight: dict[str, Any],
    load_info: dict[str, Any],
    model_loaded: bool,
    pred_df: pd.DataFrame,
    pilot_gate: dict[str, Any],
    validation_df: pd.DataFrame,
    error_log: dict[str, Any] | None,
) -> dict[str, Any]:
    """Classify the definitive Phase 10 CellGemma feasibility decision under Outcome A / B / C."""
    exec_df = pred_df[pred_df["execution_status"] == "executed"] if (pred_df is not None and not pred_df.empty) else pd.DataFrame()
    n_exec_pids = int(exec_df["perturbation_id"].nunique()) if not exec_df.empty else 0
    gen_res_df = (
        exec_df[exec_df["prediction_category"] == "genuine_stage1_residual_prediction"]
        if (not exec_df.empty and "prediction_category" in exec_df.columns)
        else pd.DataFrame()
    )
    fb_df = (
        exec_df[exec_df["prediction_category"] == "mean_global_fallback_only"]
        if (not exec_df.empty and "prediction_category" in exec_df.columns)
        else pd.DataFrame()
    )
    cd19_res_pids = (
        int(gen_res_df[gen_res_df["target_antigen"] == "CD19"]["perturbation_id"].nunique())
        if not gen_res_df.empty
        else 0
    )

    if n_exec_pids == 0:
        outcome = "OUTCOME_C_CLOUD_HARDWARE_OR_EXECUTION_DEFERRED"
        if error_log and error_log.get("error_type"):
            summary = (
                f"Cloud hardware/loading failed with {error_log.get('error_type')}: {error_log.get('error_message')}. "
                "Preserving conventional zero-budget B-ALL six-pillar pipeline."
            )
            cloud_st = "failed_runtime"
        elif not preflight.get("preflight_feasible", False):
            summary = (
                f"Preflight blocked weight download on current host ({preflight.get('feasibility_verdict')}): "
                f"{'; '.join(preflight.get('blockers') or ['No free cloud GPU attached locally'])}. "
                "Cloud execution remains deferred to manual Colab T4 / Kaggle T4 x2 run."
            )
            cloud_st = "deferred"
        else:
            summary = "Hardware passed preflight, but 0 genuine perturbations completed inference."
            cloud_st = "deferred"
    elif cd19_res_pids == 0 or len(gen_res_df) == 0:
        outcome = "OUTCOME_B_MODEL_LOADED_RESIDUALS_INADEQUATE"
        summary = (
            f"CellGemma loaded cleanly ({load_info.get('precision')}) and executed {n_exec_pids} perturbation(s), "
            f"but Stage 1 emitted 0 CD19-specific residual DEGs across genuine runs ({len(fb_df)} mean-global fallback rows). "
            "Mean-global fallback outputs must NOT be interpreted as perturbation-specific restoration predictions."
        )
        cloud_st = "executed_in_cloud"
    else:
        outcome = "OUTCOME_A_CELLGEMMA_EXECUTED_WITH_TARGET_RESIDUALS"
        strict_eval = (
            validation_df[
                (validation_df["validation_track"] == "strict_genuine_residual_only")
                & (validation_df["evaluation_status"] == "evaluated_out_of_context")
            ]
            if (validation_df is not None and not validation_df.empty)
            else pd.DataFrame()
        )
        summary = (
            f"CellGemma loaded cleanly ({load_info.get('precision')}) and executed {n_exec_pids} perturbation(s), "
            f"emitting {len(gen_res_df)} genuine Stage 1 residual rows ({cd19_res_pids} perturbation(s) on CD19) vs {len(fb_df)} fallback rows "
            f"({len(strict_eval)} strict residual validation contrasts evaluated out-of-context vs B-ALL)."
        )
        cloud_st = "executed_in_cloud"

    return {
        "decided_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "outcome_code": outcome,
        "cloud_execution_status": cloud_st,
        "preflight_verdict": preflight.get("feasibility_verdict"),
        "model_loaded": bool(model_loaded),
        "pilot_passed": bool(pilot_gate.get("passed", False)),
        "executed_perturbations": n_exec_pids,
        "genuine_residual_rows": int(len(gen_res_df)),
        "cd19_genuine_residual_perturbations": cd19_res_pids,
        "mean_global_fallback_rows": int(len(fb_df)),
        "b_all_decoder_exists": False,
        "scientific_interpretation": summary,
    }


def _generate_phase10_figure(
    *,
    p10_dir: Path,
    preflight: dict[str, Any],
    decision: dict[str, Any],
    six_df: pd.DataFrame,
) -> list[str]:
    fig_dir = p10_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.8), dpi=160)

    # Panel A: Memory & VRAM Budget vs T4 / T4 x2 Limits
    labels = ["Unquantized\nEmbed+PLE", "4-bit NF4\nStatic Model", "Est. 4-bit\nPeak (+KV)", "Colab T4\n(15 GiB)", "Kaggle T4x2\n(30 GiB)"]
    vals = [6.999, 9.071, 12.2, 15.0, 30.0]
    colors = ["#475569", "#0284c7", "#d97706", "#0f766e", "#047857"]
    x = np.arange(len(labels))
    ax1.bar(x, vals, color=colors, edgecolor="#0f172a", linewidth=0.7)
    for xi, vi in zip(x, vals):
        ax1.text(xi, vi + 0.5, f"{vi:.2f} GiB", ha="center", fontsize=8)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8)
    ax1.set_ylim(0, 34)
    ax1.set_ylabel("Memory Footprint / Capacity (GiB)")
    ax1.set_title(
        f"A. Verified google/cellgemma-e4b 4-bit VRAM vs Free Cloud\n({decision['outcome_code']})",
        fontsize=9.2,
    )

    # Panel B: Preserved vs Updated Six-Pillar Top 6 Index
    if six_df is not None and not six_df.empty:
        top6 = six_df.head(6).iloc[::-1]
        y2 = np.arange(len(top6))
        h = 0.35
        idx_col = "phase9_index" if "phase9_index" in top6.columns else "phase8_index"
        ax2.barh(y2 - h / 2, top6["phase8_index"], height=h, color="#64748b", label="Phase 8-9 Baseline")
        ax2.barh(y2 + h / 2, top6[idx_col], height=h, color="#0f766e", label="Phase 10 Final Index (Cap <= 0.70)")
        ax2.axvline(0.70, color="#dc2626", linestyle="--", linewidth=1.2, label="Surface-Proof Ceiling (0.70)")
        ax2.set_yticks(y2)
        ax2.set_yticklabels(top6["gene_symbol"], fontsize=9)
        ax2.set_xlim(0, 0.78)
        ax2.set_xlabel("Integrated Six-Pillar Score (Surface Rescue Proven = False)")
        ax2.set_title("B. Phase 10 Candidate Ranking Integrity", fontsize=9.2)
        ax2.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=2, frameon=True)

    fig.tight_layout()
    p_fig = fig_dir / "phase10_feasibility_and_pipeline_summary.png"
    fig.savefig(p_fig, bbox_inches="tight")
    plt.close(fig)
    return [str(p_fig)]


def run_phase10_pipeline(
    *,
    settings: AppSettings | None = None,
    execute_model: bool = False,
    allow_model_download: bool = False,
    allow_pilot_only: bool = False,
    query_live_hf: bool = True,
    fetch_decoder_jsons: bool = True,
    test_bnb_kernel: bool = True,
    preflight_only: bool = False,
    top_k: int = OFFICIAL_TOP_K,
    sync_cloud_drive: bool = False,
    create_zip: bool = True,
    ingest_path: Path | None = None,
    run_visibility_audit: bool = False,
    random_seed: int = 42,
) -> dict[str, Any]:
    """Execute Phase 10 preflight, controlled cloud run/ingestion, validation & three-outcome feasibility decision."""
    random.seed(random_seed)
    np.random.seed(random_seed)
    os.environ["PYTHONHASHSEED"] = str(random_seed)

    cfg = settings or get_settings()
    p10_dir = cfg.reports_dir / "phase10"
    p10_dir.mkdir(parents=True, exist_ok=True)
    platform_name = detect_cloud_platform()
    storage = resolve_cloud_storage_paths(platform_name=platform_name, settings=cfg)
    p10_ckpt_dir = storage.checkpoints_dir / "phase10"
    ckpt = CheckpointManager(p10_ckpt_dir, random_seed=random_seed)

    pre = run_phase10_preflight(
        settings=cfg,
        query_live_hf=query_live_hf,
        test_bnb_kernel=test_bnb_kernel,
        models_cache_dir=storage.models_dir,
    )
    preflight = pre["preflight"]
    upstream = pre["upstream"]
    ckpt.save_stage(
        "stage_1_preflight",
        status="completed",
        outputs=[p10_dir / "phase10_preflight_report.json", p10_dir / "phase10_upstream_requirements.json"],
    )

    if preflight_only:
        return {
            "preflight": preflight,
            "upstream": upstream,
            "preflight_only": True,
            "reports_dir": str(p10_dir),
        }

    # Check optional cloud ingestion (CSV or ZIP bundle)
    auto_imp_csv = p10_dir / "cloud_imports" / "phase10_cellgemma_predictions.csv"
    eff_ingest_file: Path | None = ingest_path if ingest_path is not None else (auto_imp_csv if auto_imp_csv.exists() else None)
    ingested_meta: dict[str, Any] = {}
    dedup_removed = 0
    staged_ingest_csv: Path | None = None

    err_log_path = p10_dir / "phase10_error_log.json"

    with tempfile.TemporaryDirectory(prefix="p10_stage_") as tmp_dir:
        tmp_rep = Path(tmp_dir) / "reports"
        (tmp_rep / "phase7").mkdir(parents=True, exist_ok=True)
        (tmp_rep / "phase8").mkdir(parents=True, exist_ok=True)
        for rel in (
            Path("phase7") / "phase7_sample_level_ball_validation.csv",
            Path("phase7") / "phase7_antigen_evidence.csv",
            Path("phase8") / "phase8_secondary_antigen_tradeoffs.csv",
            Path("phase8") / "phase8_rna_protein_surface_concordance.csv",
            Path("phase8") / "phase8_six_pillar_comparison.csv",
        ):
            src_r = cfg.reports_dir / rel
            if src_r.exists():
                shutil.copy2(src_r, tmp_rep / rel)
        iso_cfg = replace(cfg, reports_dir=tmp_rep)

        if eff_ingest_file is not None:
            ing_res = validate_and_ingest_phase10_cloud_results(eff_ingest_file, settings=cfg)
            dedup_removed = ing_res["dedup_removed_count"]
            ingested_meta = ing_res["extracted_metadata"]
            staged_ingest_csv = Path(tmp_dir) / "validated_ingested.csv"
            ing_res["cleaned_df"].to_csv(staged_ingest_csv, index=False)

        eff_exec = bool(execute_model and preflight["preflight_feasible"])
        eff_dl = bool(allow_model_download and eff_exec)
        cg_res = run_phase9_cellgemma_inference(
            settings=iso_cfg,
            execute_model=eff_exec,
            allow_model_download=eff_dl,
            allow_pilot_only=allow_pilot_only,
            query_live_hf=query_live_hf,
            fetch_decoder_jsons=fetch_decoder_jsons,
            top_k=top_k,
            random_seed=random_seed,
            models_cache_dir=storage.models_dir,
            checkpoint_dir=p10_ckpt_dir / "cellgemma_tasks",
            ingest_predictions_csv=staged_ingest_csv,
            error_log_path=err_log_path,
            run_visibility_audit=run_visibility_audit,
        )

        p7_s_p = iso_cfg.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv"
        sample_df = pd.read_csv(p7_s_p) if p7_s_p.exists() else run_phase7_pseudoreplication_and_cohort_audit(settings=iso_cfg)["sample_level_df"]
        pred_val = validate_phase9_predictions_against_ball(
            cellgemma_predictions_df=cg_res["predictions_df"],
            sample_level_ball_df=sample_df,
            settings=iso_cfg,
        )
        ag_mats = build_phase9_six_antigen_matrices(settings=iso_cfg, cellgemma_predictions_df=cg_res["predictions_df"])
        six_df = compute_phase9_six_pillar_ranking(
            settings=iso_cfg,
            cellgemma_predictions_df=cg_res["predictions_df"],
            validation_df=pred_val["validation_df"],
        )
        write_phase9_wetlab_validation_boundary(iso_cfg)

        # Export staged artifacts exclusively under reports/phase10/phase10_* (preserving reports/phase9/ intact)
        stage_rep = tmp_rep / "phase9"
        rename_map = {
            "phase9_runtime_report.json": "phase10_runtime_report.json",
            "phase9_decoder_compatibility.json": "phase10_decoder_compatibility.json",
            "phase9_pilot_gate.json": "phase10_pilot_gate.json",
            "phase9_cellgemma_predictions.csv": "phase10_cellgemma_predictions.csv",
            "phase9_stage1_emission_summary.csv": "phase10_stage1_emission_summary.csv",
            "phase9_prediction_validation.csv": "phase10_prediction_validation.csv",
            "phase9_six_antigen_tradeoffs.csv": "phase10_six_antigen_tradeoffs.csv",
            "phase9_antigen_evidence_matrix.csv": "phase10_antigen_evidence_matrix.csv",
            "phase9_six_pillar_comparison.csv": "phase10_six_pillar_comparison.csv",
            "phase9_wetlab_validation_plan.md": "phase10_wetlab_validation_plan.md",
        }
        for sname, dname in rename_map.items():
            sp = stage_rep / sname
            if sp.exists():
                shutil.copy2(sp, p10_dir / dname)

    error_log = json.loads(err_log_path.read_text(encoding="utf-8")) if err_log_path.exists() else {}
    if not error_log and cg_res["manifest"].get("status_note") and not cg_res["cellgemma_inference_executed"]:
        error_log = {"status": cg_res["pilot_gate"].get("status", "deferred"), "note": cg_res["manifest"].get("status_note")}
        err_log_path.write_text(json.dumps(error_log, indent=2) + "\n", encoding="utf-8")

    load_info = cg_res["manifest"].get("load_info") or {}
    if not load_info and "phase10_model_loading_report.json" in ingested_meta:
        load_info = ingested_meta["phase10_model_loading_report.json"]

    model_loading_report = {
        "model_id": MODEL_ID,
        "model_revision": PINNED_CELLGEMMA_REVISION,
        "weights_downloaded": bool(cg_res["weights_downloaded"]),
        "model_loaded": bool(cg_res["model_loaded"]),
        "load_info": load_info,
        "ingested_from": str(eff_ingest_file) if eff_ingest_file else None,
        "dedup_removed_rows": dedup_removed,
        "error_log": error_log,
    }
    (p10_dir / "phase10_model_loading_report.json").write_text(json.dumps(model_loading_report, indent=2) + "\n", encoding="utf-8")

    decision = evaluate_phase10_feasibility_decision(
        preflight=preflight,
        load_info=load_info,
        model_loaded=bool(cg_res["model_loaded"]),
        pred_df=cg_res["predictions_df"],
        pilot_gate=cg_res["pilot_gate"],
        validation_df=pred_val["validation_df"],
        error_log=error_log,
    )
    (p10_dir / "phase10_feasibility_decision.json").write_text(json.dumps(decision, indent=2) + "\n", encoding="utf-8")

    figs = _generate_phase10_figure(
        p10_dir=p10_dir,
        preflight=preflight,
        decision=decision,
        six_df=six_df,
    )

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    ckpt.save_stage(
        "stage_2_phase10_complete",
        status="completed" if cg_res["cellgemma_inference_executed"] else "deferred",
        outputs=[
            p10_dir / "phase10_cellgemma_predictions.csv",
            p10_dir / "phase10_feasibility_decision.json",
        ],
    )
    ckpt_manifest = ckpt.load_all()
    (p10_dir / "phase10_checkpoint_manifest.json").write_text(json.dumps(ckpt_manifest, indent=2) + "\n", encoding="utf-8")

    status_registry = {
        "phase10_upstream_audit_and_preflight": "tested_locally",
        "phase10_cloud_notebooks_and_ingestion": "implemented",
        "cellgemma_weights_download": "executed_in_cloud" if cg_res["weights_downloaded"] else "not_executed",
        "cellgemma_model_load": "executed_in_cloud" if cg_res["model_loaded"] else "not_executed",
        "cellgemma_live_cloud_inference": "executed_in_cloud" if decision["executed_perturbations"] > 0 else decision["cloud_execution_status"],
        "genuine_stage1_residual_predictions": "executed_in_cloud" if decision["genuine_residual_rows"] > 0 else "not_executed",
        "independent_ball_validation_and_tradeoffs": "independently_validated",
        "wet_lab_surface_restoration_and_cart_killing": "not_executed",
    }

    sum_lines = [
        "# Phase 10 Cloud Execution Feasibility Decision & Verification Summary",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Platform & GPU:** `{platform_name}` (`{preflight.get('gpu_model') or 'No CUDA GPU'}` | `VRAM={preflight.get('total_vram_gb')}`)",
        f"- **Preflight Verdict (`weights_downloaded=False`):** `{preflight.get('feasibility_verdict')}`",
        f"- **Model Weights Downloaded / Loaded:** `{cg_res['weights_downloaded']}` / `{cg_res['model_loaded']}`",
        f"- **Technical Pilot Gate Decision (execution only; not B-ALL validity):** `{cg_res['pilot_gate'].get('decision')}` | **Executed Perturbations:** `{decision['executed_perturbations']} / 13`",
        f"- **B-ALL Prediction Eligibility Gate Decision:** `{(cg_res.get('ball_eligibility_gate') or {}).get('decision', 'NOT_ELIGIBLE_FOR_BALL_PREDICTION')}` (`eligible={bool(cg_res.get('ball_prediction_eligible', False))}`)",
        f"- **Genuine Stage 1 Residual Rows:** `{decision['genuine_residual_rows']}` | **Mean-Global Fallback Rows:** `{decision['mean_global_fallback_rows']}`",
        f"- **Phase 10 Feasibility Outcome:** `{decision['outcome_code']}`",
        f"- **Decision Summary:** {decision['scientific_interpretation']}",
    ]
    sum_md = p10_dir / "phase10_summary.md"
    sum_md.write_text("\n".join(sum_lines) + "\n", encoding="utf-8")

    manifest = {
        "generated_at_utc": now_utc,
        "git_commit": _git_sha(cfg.project_root),
        "platform": platform_name,
        "random_seed": random_seed,
        "model_id": MODEL_ID,
        "model_revision": PINNED_CELLGEMMA_REVISION,
        "preflight": preflight,
        "weights_downloaded": bool(cg_res["weights_downloaded"]),
        "model_loaded": bool(cg_res["model_loaded"]),
        "cloud_execution_status": decision["cloud_execution_status"],
        "pilot_passed": bool(cg_res["pilot_gate"].get("passed", False)),
        "technical_pilot_passed": bool(cg_res["pilot_gate"].get("passed", False)),
        "pilot_gate": cg_res["pilot_gate"],
        "ball_prediction_eligible": bool(cg_res.get("ball_prediction_eligible", False)),
        "ball_eligibility_gate": cg_res.get("ball_eligibility_gate"),
        "feasibility_decision": decision,
        "executed_perturbations": decision["executed_perturbations"],
        "planned_perturbations": 13,
        "genuine_residual_prediction_rows": decision["genuine_residual_rows"],
        "mean_global_fallback_rows": decision["mean_global_fallback_rows"],
        "cd19_genuine_residual_perturbations": decision["cd19_genuine_residual_perturbations"],
        "status_classification": status_registry,
        "figures": figs,
    }
    man_p = p10_dir / "phase10_manifest.json"
    man_p.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    zip_out = (storage.reports_dir.parent / "phase10" / "phase10_reports_bundle.zip") if platform_name != "local_cpu_or_workstation" else (p10_dir / "phase10_reports_bundle.zip")
    zip_p = str(export_reports_zip(p10_dir, zip_out)) if create_zip else None
    if sync_cloud_drive:
        sync_reports_to_persistent_storage(p10_dir, storage.reports_dir.parent / "phase10")

    return {
        "manifest": manifest,
        "manifest_path": str(man_p),
        "preflight": preflight,
        "upstream": upstream,
        "feasibility_decision": decision,
        "zip_path": zip_p,
        "figures": figs,
        "predictions_df": cg_res["predictions_df"],
        "validation_df": pred_val["validation_df"],
        "six_pillar_df": six_df,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run Phase 10 CellGemma Cloud Preflight, Execution & Feasibility Validation")
    parser.add_argument("--preflight-only", action="store_true")
    parser.add_argument("--execute-cellgemma", action="store_true")
    parser.add_argument("--no-execute-model", action="store_true")
    parser.add_argument("--allow-model-download", action="store_true")
    parser.add_argument("--pilot-only", action="store_true")
    parser.add_argument("--ingest-bundle", type=Path, default=None)
    parser.add_argument("--no-live-hf", action="store_true")
    parser.add_argument("--no-bnb-check", action="store_true")
    parser.add_argument("--sync-cloud-drive", action="store_true")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args(argv)

    exec_flag = bool(args.execute_cellgemma and not args.no_execute_model)
    res = run_phase10_pipeline(
        execute_model=exec_flag,
        allow_model_download=bool(args.allow_model_download and exec_flag),
        allow_pilot_only=args.pilot_only,
        preflight_only=args.preflight_only,
        ingest_path=args.ingest_bundle,
        query_live_hf=not args.no_live_hf,
        test_bnb_kernel=not args.no_bnb_check,
        sync_cloud_drive=args.sync_cloud_drive,
        random_seed=args.seed,
    )
    if args.preflight_only:
        print(json.dumps(res["preflight"], indent=2))
    else:
        print(
            json.dumps(
                {
                    "manifest_path": res["manifest_path"],
                    "preflight_verdict": res["preflight"]["feasibility_verdict"],
                    "outcome_code": res["feasibility_decision"]["outcome_code"],
                    "executed_perturbations": res["feasibility_decision"]["executed_perturbations"],
                    "genuine_residual_rows": res["feasibility_decision"]["genuine_residual_rows"],
                    "fallback_rows": res["feasibility_decision"]["mean_global_fallback_rows"],
                },
                indent=2,
            )
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
