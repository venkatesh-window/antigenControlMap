"""Phase 12 CellGemma Cloud Inference Recovery, Execution, Strict Gate & 5-Outcome Validation."""

from __future__ import annotations

import argparse
from dataclasses import replace
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
from typing import Any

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
    PHASE7_PILOT_IDS,
    build_phase5_perturbation_tasks,
    run_phase9_cellgemma_inference,
)
from src.cellgemma.target_visibility import OFFICIAL_TOP_K
from src.cellgemma.upstream_audit import run_phase10_preflight
from src.cloud.cloud_checkpoint import CheckpointManager
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION, detect_cloud_platform
from src.cloud.cloud_storage import export_reports_zip, resolve_cloud_storage_paths, sync_reports_to_persistent_storage
from src.pillars.phase10_execution import validate_and_ingest_phase10_cloud_results
from src.validation.phase7_statistical_validation import run_phase7_pseudoreplication_and_cohort_audit
from src.validation.phase9_validation_and_ranking import (
    compute_phase9_six_pillar_ranking,
    validate_phase9_predictions_against_ball,
)

PHASE12_OUTCOMES: tuple[str, ...] = (
    "OUTCOME_A_GENUINE_CELLGEMMA_INFERENCE_COMPLETED",
    "OUTCOME_B_MODEL_LOADED_BUT_NO_GENUINE_TARGET_RESIDUAL",
    "OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE",
    "OUTCOME_D_MODEL_OR_ADAPTER_INCOMPATIBLE",
    "OUTCOME_E_PILOT_EXECUTION_FAILED",
)


def _git_cmd(repo_root: Path, *args: str) -> str:
    try:
        r = subprocess.run(["git", *args], cwd=str(repo_root), capture_output=True, text=True, timeout=6, check=False)
        return r.stdout.strip()
    except Exception:
        return ""


def audit_previous_phases_and_phase11_presence(settings: AppSettings | None = None) -> dict[str, Any]:
    """Audit Section 1 prerequisites factually without assuming Phase 11 exists unless confirmed on disk/Git."""
    cfg = settings or get_settings()
    root = cfg.project_root
    head_sha = _git_cmd(root, "rev-parse", "HEAD") or "unknown"
    origin_sha = _git_cmd(root, "rev-parse", "origin/main") or "unknown"
    git_log = _git_cmd(root, "log", "--oneline", "-n", "12").splitlines()

    phase11_files = [
        str(p.relative_to(root)).replace("\\", "/")
        for p in root.rglob("*phase11*")
        if ".git" not in p.parts and ".venv" not in p.parts
    ]
    ledger_files = [
        str(p.relative_to(root)).replace("\\", "/")
        for p in root.rglob("*ledger*")
        if ".git" not in p.parts and ".venv" not in p.parts
    ]
    phase11_in_git = any("phase 11" in ln.lower() or "phase11" in ln.lower() for ln in git_log)

    return {
        "audited_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "head_commit": head_sha,
        "origin_main_commit": origin_sha,
        "recent_commits": git_log[:10],
        "phase10_modules_verified": {
            "upstream_audit_py": (root / "src" / "cellgemma" / "upstream_audit.py").exists(),
            "preflight_notebook": (root / "notebooks" / "phase10_preflight.ipynb").exists(),
            "cloud_notebook": (root / "notebooks" / "phase10_cloud_execution.ipynb").exists(),
            "model_loader_py": (root / "src" / "cellgemma" / "model_loader.py").exists(),
            "target_visibility_py": (root / "src" / "cellgemma" / "target_visibility.py").exists(),
            "portable_gse153670_baseline": (root / "config" / "ball_primary_baseline_gse153670.json").exists(),
            "phase10_execution_py": (root / "src" / "pillars" / "phase10_execution.py").exists(),
        },
        "phase11_status": {
            "phase11_implemented": bool(phase11_files or phase11_in_git),
            "phase11_files_found": phase11_files,
            "evidence_ledger_files_found": ledger_files,
            "phase11_in_git_history": phase11_in_git,
            "factual_note": (
                "Phase 11 commits and artifacts found."
                if (phase11_files or phase11_in_git)
                else "Phase 11 (evidence ledger / reproducibility report) is NOT present in Git history or repository files; verified baseline is Phase 10 commit HEAD."
            ),
        },
    }


def evaluate_phase12_decision(
    *,
    preflight: dict[str, Any],
    load_info: dict[str, Any],
    model_loaded: bool,
    pred_df: pd.DataFrame,
    pilot_gate: dict[str, Any],
    error_log: dict[str, Any] | None,
) -> dict[str, Any]:
    """Classify the definitive Phase 12 outcome strictly across the 5 allowed OUTCOME_A..E codes."""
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
    cd19_gen_pids = (
        int(gen_res_df[gen_res_df["target_antigen"] == "CD19"]["perturbation_id"].nunique())
        if not gen_res_df.empty
        else 0
    )

    hw_rep = preflight.get("hardware_report") or {}
    cuda_ok = bool(hw_rep.get("cuda_available", False))
    verdict = str(preflight.get("feasibility_verdict", ""))
    err_type = str((error_log or {}).get("error_type") or "")
    err_msg = str((error_log or {}).get("error_message") or (error_log or {}).get("note") or "")

    # Check 5 mutually exclusive outcomes accurately
    has_pilot_failure = bool(
        pred_df is not None
        and not pred_df.empty
        and "experiment_stage" in pred_df.columns
        and ((pred_df["experiment_stage"] == "pilot") & (pred_df["execution_status"] == "failed_runtime")).any()
    )
    if has_pilot_failure or (model_loaded and n_exec_pids == 0) or (model_loaded and not bool(pilot_gate.get("passed", False)) and n_exec_pids < 2):
        outcome = "OUTCOME_E_PILOT_EXECUTION_FAILED"
        cloud_status = "failed_runtime"
        reason = (
            f"Model loaded onto GPU, but Pilot A/B failed GO/NO-GO validation ({err_type} {err_msg or pilot_gate.get('reason', '')}).".strip()
        )
    elif n_exec_pids > 0 and len(gen_res_df) > 0 and cd19_gen_pids > 0:
        outcome = "OUTCOME_A_GENUINE_CELLGEMMA_INFERENCE_COMPLETED"
        cloud_status = "executed_in_cloud"
        reason = (
            f"Genuine CellGemma inference executed {n_exec_pids}/13 perturbations ({len(gen_res_df)} genuine Stage 1 residual rows, "
            f"{cd19_gen_pids} with active CD19 residual emission; {len(fb_df)} mean-global fallback rows separated strictly). "
            "Out-of-context caveats (jurkat T-ALL / tahoe solid tumor != B-ALL) apply."
        )
    elif n_exec_pids > 0 and (len(gen_res_df) == 0 or cd19_gen_pids == 0):
        outcome = "OUTCOME_B_MODEL_LOADED_BUT_NO_GENUINE_TARGET_RESIDUAL"
        cloud_status = "executed_in_cloud"
        reason = (
            f"CellGemma loaded ({load_info.get('precision', 'unknown')}) and ran {n_exec_pids} perturbation(s), "
            f"but emitted 0 genuine CD19 Stage 1 residuals ({len(fb_df)} mean-global fallback rows). "
            "Fallback outputs are NOT perturbation-specific restoration predictions."
        )
    elif (not cuda_ok) or verdict in {"BLOCKED_LOCAL_CPU_NO_GPU", "BLOCKED_DISK_INSUFFICIENT"}:
        outcome = "OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE"
        cloud_status = "deferred"
        reason = (
            f"No compatible free cloud GPU attached on this runtime ({verdict or 'no CUDA GPU'}): "
            f"{'; '.join(preflight.get('blockers') or ['CUDA unavailable locally'])}. Preserving existing offline results at INR 0."
        )
    else:
        # CUDA GPU WAS available, but transformers/bnb/Gemma4/loader adapter failed
        outcome = "OUTCOME_D_MODEL_OR_ADAPTER_INCOMPATIBLE"
        cloud_status = "skipped_model_incompatible" if verdict in {"BLOCKED_UNSUPPORTED_PASCAL_SM60", "BLOCKED_TRANSFORMERS_VERSION"} else "failed_runtime"
        reason = (
            f"CUDA GPU detected ({preflight.get('gpu_model')}), but Gemma 4 / BitsAndBytes adapter or model loading failed "
            f"({verdict}; {err_type}: {err_msg}). Preserving previous research outputs safely."
        )

    return {
        "decided_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "outcome_code": outcome,
        "cloud_execution_status": cloud_status,
        "preflight_verdict": verdict,
        "model_loaded": bool(model_loaded),
        "pilot_passed": bool(pilot_gate.get("passed", False)),
        "executed_perturbations": n_exec_pids,
        "planned_perturbations": 13,
        "genuine_residual_rows": int(len(gen_res_df)),
        "cd19_genuine_residual_perturbations": cd19_gen_pids,
        "mean_global_fallback_rows": int(len(fb_df)),
        "b_all_decoder_exists": False,
        "reason": reason,
    }


def validate_phase12_predictions(
    *,
    pred_df: pd.DataFrame,
    sample_level_ball_df: pd.DataFrame,
    settings: AppSettings,
    p12_dir: Path,
    expected_revision: str = PINNED_CELLGEMMA_REVISION,
) -> dict[str, Any]:
    """Run all Section 7 prediction-integrity & biological-comparability checks without conflating contexts."""
    allowed_pids = {t["perturbation_id"] for t in build_phase5_perturbation_tasks(settings=settings)}
    exec_df = pred_df[pred_df["execution_status"] == "executed"] if (pred_df is not None and not pred_df.empty) else pd.DataFrame()

    # Run integrity assertions cleanly into machine-readable audit dict
    revs_ok = True if exec_df.empty else (set(exec_df["model_revision"].astype(str)) == {expected_revision})
    pids_ok = bool(pred_df.empty or set(pred_df["perturbation_id"].astype(str)).issubset(allowed_pids))
    antigens_ok = bool(pred_df.empty or set(pred_df["target_antigen"].astype(str)).issubset(set(ANTIGEN_GENES)))
    statuses_ok = bool(pred_df.empty or set(pred_df["execution_status"].astype(str)).issubset(PHASE6_VALID_STATUSES))
    no_dups = bool(pred_df.empty or int(pred_df.duplicated(subset=["perturbation_id", "target_antigen"]).sum()) == 0)

    finite_ok = True
    if not exec_df.empty:
        ex_v = pd.to_numeric(exec_df["predicted_expression"], errors="coerce")
        lfc_v = pd.to_numeric(exec_df["predicted_log2_fc"], errors="coerce")
        finite_ok = bool(ex_v.notna().all() and np.all(np.isfinite(ex_v.to_numpy(dtype=float))) and lfc_v.notna().all() and np.all(np.isfinite(lfc_v.to_numpy(dtype=float))))

    non_exec_df = pred_df[pred_df["execution_status"] != "executed"] if (pred_df is not None and not pred_df.empty) else pd.DataFrame()
    nan_preserved_ok = bool(non_exec_df.empty or (non_exec_df["predicted_expression"].isna().all() and non_exec_df["predicted_log2_fc"].isna().all()))

    stage_rep_dir = p12_dir / "_tmp_val"
    stage_rep_dir.mkdir(parents=True, exist_ok=True)
    iso_cfg = replace(settings, reports_dir=stage_rep_dir)
    val_out = validate_phase9_predictions_against_ball(
        cellgemma_predictions_df=pred_df,
        sample_level_ball_df=sample_level_ball_df,
        settings=iso_cfg,
    )
    val_df = val_out["validation_df"].copy()
    val_df["b_all_context_compatible"] = False
    val_df["independent_validation_claim_allowed"] = False
    val_df["surface_restoration_claim_allowed"] = False
    val_csv = p12_dir / "phase12_validation_metrics.csv"
    val_df.to_csv(val_csv, index=False)
    shutil.rmtree(stage_rep_dir, ignore_errors=True)

    checks = {
        "model_revision_pinned_match": revs_ok,
        "valid_perturbation_identities": pids_ok,
        "valid_antigen_identities": antigens_ok,
        "valid_execution_statuses": statuses_ok,
        "zero_duplicate_records": no_dups,
        "all_executed_outputs_finite": finite_ok,
        "unexecuted_outputs_preserved_as_nan": nan_preserved_ok,
        "b_all_context_compatibility": False,
        "surface_restoration_claim_allowed": False,
    }

    md_lines = [
        "# Phase 12 Prediction Integrity & Context-Compatibility Validation Report",
        "",
        f"- **Generated UTC:** {datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"- **Model & Pinned Revision Checked:** `{MODEL_ID}` @ `{expected_revision}`",
        f"- **Executed Perturbations Found:** `{int(exec_df['perturbation_id'].nunique()) if not exec_df.empty else 0} / 13`",
        "",
        "## 1. Structural & Data-Integrity Audit",
        "",
        "| Check | Passed | Note |",
        "| --- | --- | --- |",
        f"| Model & decoder revision verification | `{revs_ok}` | Pinned revision `{expected_revision}` |",
        f"| Perturbation & 6-antigen identity verification | `{pids_ok and antigens_ok}` | 13 planned tasks x 6 target antigens |",
        f"| Valid execution statuses | `{statuses_ok}` | Strict Phase 6-12 enum |",
        f"| Zero duplicate `(perturbation_id, target_antigen)` | `{no_dups}` | Verified priority deduplication |",
        f"| All executed predictions finite | `{finite_ok}` | Zero NaN/Inf allowed inside `executed` rows |",
        f"| Unavailable outputs kept strictly `NaN` | `{nan_preserved_ok}` | Never coerced to zero |",
        "",
        "## 2. Scientific Context-Comparability & Independent B-ALL Validation Boundary",
        "",
        "- **B-ALL Decoder Availability:** `False`. Nearest upstream decoders are `jurkat` (T-ALL CRISPRi) and `tahoe` (solid-tumor small molecules).",
        "- **Cross-Context Rule:** Direction agreement in unrelated cell types (T-ALL or solid tumor lines) does **NOT** establish independent B-ALL validation, nor does RNA expression establish cell-surface CD19 restoration.",
    ]
    if exec_df.empty:
        md_lines.extend(
            [
                "- **Current Cloud Validation Status:** `not_executed` (`0` genuine cloud predictions exist; all paired validation correlation/error metrics remain `NaN`).",
            ]
        )
    else:
        md_lines.extend(
            [
                "- **Cross-Context Validation Table (`strict_genuine_residual_only` vs `full_output_including_fallback`):** Saved cleanly in `phase12_validation_metrics.csv` with `independent_validation_claim_allowed = False` (out-of-context decoder caveat).",
            ]
        )
    val_md = p12_dir / "phase12_validation_report.md"
    val_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {
        "checks": checks,
        "validation_df": val_df,
        "validation_csv": str(val_csv),
        "validation_md": str(val_md),
    }


def _generate_phase12_figure(
    *,
    p12_dir: Path,
    preflight: dict[str, Any],
    decision: dict[str, Any],
    six_df: pd.DataFrame,
) -> list[str]:
    fig_dir = p12_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.0), dpi=160)

    # Panel A: Phase 12 Perturbation Statuses & Resource Envelope
    labels = ["Unquantized\nEmbed+PLE", "4-bit NF4\nStatic Model", "Est. Peak\n4-bit (+KV)", "Colab T4\n(15 GiB)", "Kaggle T4x2\n(30 GiB)"]
    vals = [6.999, 9.071, 12.2, 15.0, 30.0]
    cols = ["#475569", "#0284c7", "#d97706", "#0f766e", "#047857"]
    x = np.arange(len(labels))
    ax1.bar(x, vals, color=cols, edgecolor="#0f172a", linewidth=0.7)
    for xi, vi in zip(x, vals):
        ax1.text(xi, vi + 0.5, f"{vi:.2f} GiB", ha="center", fontsize=8)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8)
    ax1.set_ylim(0, 34)
    ax1.set_ylabel("VRAM Requirement vs Cloud Limit (GiB)")
    ax1.set_title(
        f"A. Phase 12 Execution Outcome:\n{decision['outcome_code']}",
        fontsize=9.0,
    )

    if six_df is not None and not six_df.empty:
        top6 = six_df.head(6).iloc[::-1]
        y2 = np.arange(len(top6))
        h = 0.35
        idx_col = "phase9_index" if "phase9_index" in top6.columns else "phase8_index"
        ax2.barh(y2 - h / 2, top6["phase8_index"], height=h, color="#64748b", label="Phase 8-10 Baseline")
        ax2.barh(y2 + h / 2, top6[idx_col], height=h, color="#0f766e", label="Phase 12 Index (Cap <= 0.70)")
        ax2.axvline(0.70, color="#dc2626", linestyle="--", linewidth=1.2, label="Surface-Proof Ceiling (0.70)")
        ax2.set_yticks(y2)
        ax2.set_yticklabels(top6["gene_symbol"], fontsize=9)
        ax2.set_xlim(0, 0.78)
        ax2.set_xlabel("Integrated Six-Pillar Score (Surface Rescue Proven = False)")
        ax2.set_title("B. Candidate Ranking Integrity (Out-of-Context Guarded)", fontsize=9.2)
        ax2.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.48, -0.18), ncol=2, frameon=True)

    fig.tight_layout()
    p_fig = fig_dir / "phase12_recovery_and_decision.png"
    fig.savefig(p_fig, bbox_inches="tight")
    plt.close(fig)
    return [str(p_fig)]


def run_phase12_pipeline(
    *,
    settings: AppSettings | None = None,
    execute_model: bool = False,
    allow_model_download: bool = False,
    allow_pilot_only: bool = False,
    explicit_snapshot_download: bool = False,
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
    """Orchestrate Phase 12 audit, preflight, controlled execution/ingestion, validation, and bundle export."""
    random.seed(random_seed)
    np.random.seed(random_seed)
    os.environ["PYTHONHASHSEED"] = str(random_seed)

    cfg = settings or get_settings()
    p12_dir = cfg.reports_dir / "phase12"
    p12_dir.mkdir(parents=True, exist_ok=True)
    platform_name = detect_cloud_platform()
    storage = resolve_cloud_storage_paths(platform_name=platform_name, settings=cfg)
    p12_ckpt_dir = storage.checkpoints_dir / "phase12"
    ckpt = CheckpointManager(p12_ckpt_dir, random_seed=random_seed)

    prev_audit = audit_previous_phases_and_phase11_presence(cfg)
    (p12_dir / "phase12_previous_phase_audit.json").write_text(json.dumps(prev_audit, indent=2) + "\n", encoding="utf-8")

    pre = run_phase10_preflight(
        settings=cfg,
        query_live_hf=query_live_hf,
        test_bnb_kernel=test_bnb_kernel,
        models_cache_dir=storage.models_dir,
        save_outputs=False,
    )
    preflight = pre["preflight"]
    upstream = pre["upstream"]
    (p12_dir / "phase12_upstream_audit.json").write_text(json.dumps(upstream, indent=2) + "\n", encoding="utf-8")
    (p12_dir / "phase12_preflight_report.json").write_text(json.dumps(preflight, indent=2) + "\n", encoding="utf-8")
    (p12_dir / "phase12_hardware_report.json").write_text(json.dumps(preflight["hardware_report"], indent=2) + "\n", encoding="utf-8")

    ckpt.save_stage(
        "phase12_stage1_preflight",
        status="completed",
        outputs=[p12_dir / "phase12_preflight_report.json", p12_dir / "phase12_hardware_report.json"],
    )

    if preflight_only:
        return {
            "previous_audit": prev_audit,
            "preflight": preflight,
            "upstream": upstream,
            "preflight_only": True,
            "reports_dir": str(p12_dir),
        }

    auto_imp_csv = p12_dir / "cloud_imports" / "phase12_predictions.csv"
    eff_ingest_file: Path | None = ingest_path if ingest_path is not None else (auto_imp_csv if auto_imp_csv.exists() else None)
    ingested_meta: dict[str, Any] = {}
    dedup_removed = 0
    staged_ingest_csv: Path | None = None
    err_log_path = p12_dir / "phase12_model_load_error_log.json"

    with tempfile.TemporaryDirectory(prefix="p12_stage_") as tmp_dir:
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
            staged_ingest_csv = Path(tmp_dir) / "validated_p12_ingested.csv"
            ing_res["cleaned_df"].to_csv(staged_ingest_csv, index=False)

        eff_exec = bool(execute_model and preflight["preflight_feasible"])
        eff_dl = bool(allow_model_download and eff_exec)
        cg_res = run_phase9_cellgemma_inference(
            settings=iso_cfg,
            execute_model=eff_exec,
            allow_model_download=eff_dl,
            allow_pilot_only=allow_pilot_only,
            explicit_snapshot_download=explicit_snapshot_download,
            query_live_hf=query_live_hf,
            fetch_decoder_jsons=fetch_decoder_jsons,
            top_k=top_k,
            random_seed=random_seed,
            models_cache_dir=storage.models_dir,
            checkpoint_dir=p12_ckpt_dir / "cellgemma_tasks",
            ingest_predictions_csv=staged_ingest_csv,
            error_log_path=err_log_path,
            run_visibility_audit=run_visibility_audit,
        )

        p7_s_p = iso_cfg.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv"
        sample_df = pd.read_csv(p7_s_p) if p7_s_p.exists() else run_phase7_pseudoreplication_and_cohort_audit(settings=iso_cfg)["sample_level_df"]

        val_res = validate_phase12_predictions(
            pred_df=cg_res["predictions_df"],
            sample_level_ball_df=sample_df,
            settings=iso_cfg,
            p12_dir=p12_dir,
        )
        six_df = compute_phase9_six_pillar_ranking(
            settings=iso_cfg,
            cellgemma_predictions_df=cg_res["predictions_df"],
            validation_df=val_res["validation_df"],
        )

        stage_rep = tmp_rep / "phase9"
        for src_name, dst_name in (
            ("phase9_pilot_gate.json", "phase12_pilot_gate.json"),
            ("phase9_cellgemma_predictions.csv", "phase12_predictions.csv"),
            ("phase9_stage1_emission_summary.csv", "phase12_stage1_emission_summary.csv"),
            ("phase9_six_pillar_comparison.csv", "phase12_six_pillar_comparison.csv"),
        ):
            sp = stage_rep / src_name
            if sp.exists():
                shutil.copy2(sp, p12_dir / dst_name)

    error_log = json.loads(err_log_path.read_text(encoding="utf-8")) if err_log_path.exists() else {}
    if not error_log and cg_res["manifest"].get("status_note") and not cg_res["cellgemma_inference_executed"]:
        error_log = {"status": cg_res["pilot_gate"].get("status", "deferred"), "note": cg_res["manifest"].get("status_note")}

    load_info = cg_res["manifest"].get("load_info") or {}
    if not load_info and "phase12_model_loading_report.json" in ingested_meta:
        load_info = ingested_meta["phase12_model_loading_report.json"]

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
    (p12_dir / "phase12_model_loading_report.json").write_text(json.dumps(model_loading_report, indent=2) + "\n", encoding="utf-8")

    decision = evaluate_phase12_decision(
        preflight=preflight,
        load_info=load_info,
        model_loaded=bool(cg_res["model_loaded"]),
        pred_df=cg_res["predictions_df"],
        pilot_gate=cg_res["pilot_gate"],
        error_log=error_log,
    )

    figs = _generate_phase12_figure(
        p12_dir=p12_dir,
        preflight=preflight,
        decision=decision,
        six_df=six_df,
    )

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    status_classification = {
        "previous_phase10_audit": "tested_locally",
        "previous_phase11_evidence_ledger": "not_executed" if not prev_audit["phase11_status"]["phase11_implemented"] else "implemented",
        "phase12_preflight_and_recovery_adapter": "tested_locally",
        "cellgemma_weights_download": "executed_in_cloud" if cg_res["weights_downloaded"] else "not_executed",
        "cellgemma_model_load": "executed_in_cloud" if cg_res["model_loaded"] else "not_executed",
        "cellgemma_live_cloud_inference": decision["cloud_execution_status"],
        "genuine_stage1_residual_predictions": "executed_in_cloud" if decision["genuine_residual_rows"] > 0 else "not_executed",
        "ball_prediction_eligibility": (
            "eligible_for_review"
            if bool(cg_res.get("ball_prediction_eligible", False))
            else "not_executed"
        ),
        "independent_ball_prediction_validation": "not_executed",
        "surface_cd19_and_wetlab_validation": "not_executed",
    }

    exec_status_payload = {
        "generated_at_utc": now_utc,
        "git_head_pre_commit": prev_audit["head_commit"],
        "platform": platform_name,
        "random_seed": random_seed,
        "model_id": MODEL_ID,
        "model_revision": PINNED_CELLGEMMA_REVISION,
        "phase11_implemented": prev_audit["phase11_status"]["phase11_implemented"],
        "preflight": preflight,
        "model_loading_report": model_loading_report,
        "pilot_gate": cg_res["pilot_gate"],
        "ball_prediction_eligible": bool(cg_res.get("ball_prediction_eligible", False)),
        "ball_eligibility_gate": cg_res.get("ball_eligibility_gate"),
        "decision": decision,
        "validation_checks": val_res["checks"],
        "status_classification": status_classification,
        "figures": figs,
    }
    exec_json = p12_dir / "phase12_execution_status.json"
    exec_json.write_text(json.dumps(exec_status_payload, indent=2) + "\n", encoding="utf-8")

    # Section 8 exact markdown execution summary
    pred_df = cg_res["predictions_df"]
    pA = pred_df[(pred_df["perturbation_id"] == PHASE7_PILOT_IDS[0]) & (pred_df["target_antigen"] == "CD19")] if not pred_df.empty else pd.DataFrame()
    pB = pred_df[(pred_df["perturbation_id"] == PHASE7_PILOT_IDS[1]) & (pred_df["target_antigen"] == "CD19")] if not pred_df.empty else pd.DataFrame()
    pA_st = str(pA["prediction_category"].iloc[0]) if not pA.empty else "not_executed"
    pB_st = str(pB["prediction_category"].iloc[0]) if not pB.empty else "not_executed"

    cloud_md_lines = [
        "# Phase 12 CellGemma Cloud Execution & Recovery Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Detected Platform:** `{platform_name}` (`GPU={preflight.get('gpu_model') or 'None'}` | `Total VRAM={preflight.get('total_vram_gb')}` | `Free VRAM={preflight.get('free_vram_gb')}`)",
        f"- **Phase 11 Status Found in Git/Files:** `{prev_audit['phase11_status']['phase11_implemented']}` ({prev_audit['phase11_status']['factual_note']})",
        f"- **Model & Pinned Revision:** `{MODEL_ID}` @ `{PINNED_CELLGEMMA_REVISION}`",
        f"- **Preflight Verdict (Zero Weight Download):** `{preflight.get('feasibility_verdict')}` (`preflight_feasible={preflight.get('preflight_feasible')}`)",
        f"- **Weights Downloaded / Loaded:** `{cg_res['weights_downloaded']}` / `{cg_res['model_loaded']}`",
        f"- **Download / Load Timings (s):** `download={load_info.get('download_duration_seconds')}` | `load={load_info.get('model_load_duration_seconds')}`",
        f"- **Pilot A (`CRISPR_KD_ZNF143_jurkat`, out-of-context T-ALL):** `CD19={pA_st}` (Source rank `#{pA['cd19_source_rank'].iloc[0] if not pA.empty else '?'}`)",
        f"- **Pilot B (`DRUG_Panobinostat_tahoe`, out-of-context solid tumor):** `CD19={pB_st}` (Source rank `#{pB['cd19_source_rank'].iloc[0] if not pB.empty else '?'}`)",
        f"- **7-Criterion Technical Pilot Gate (execution only; not B-ALL validity):** `{cg_res['pilot_gate'].get('decision')}` (`passed={cg_res['pilot_gate'].get('passed')}`)",
        f"- **B-ALL Prediction Eligibility Gate:** `{(cg_res.get('ball_eligibility_gate') or {}).get('decision', 'NOT_ELIGIBLE_FOR_BALL_PREDICTION')}` (`eligible={bool(cg_res.get('ball_prediction_eligible', False))}`)",
        f"- **Executed Perturbations:** `{decision['executed_perturbations']} / 13` (`genuine_residual={decision['genuine_residual_rows']}`, `mean_global_fallback={decision['mean_global_fallback_rows']}`)",
        f"- **Final Phase 12 Decision:** `{decision['outcome_code']}`",
        f"- **Decision Evidence:** {decision['reason']}",
    ]
    cloud_md = p12_dir / "phase12_cloud_execution_report.md"
    cloud_md.write_text("\n".join(cloud_md_lines) + "\n", encoding="utf-8")

    ckpt.save_stage(
        "phase12_stage2_complete",
        status="completed" if decision["executed_perturbations"] > 0 else "deferred",
        outputs=[exec_json, p12_dir / "phase12_predictions.csv", cloud_md],
    )

    zip_out = p12_dir / "phase12_reports_bundle.zip"
    zip_p = str(export_reports_zip(p12_dir, zip_out)) if create_zip else None
    if sync_cloud_drive:
        sync_reports_to_persistent_storage(p12_dir, storage.reports_dir.parent / "phase12")

    return {
        "execution_status": exec_status_payload,
        "execution_status_path": str(exec_json),
        "cloud_execution_md": str(cloud_md),
        "validation_md": val_res["validation_md"],
        "previous_audit": prev_audit,
        "preflight": preflight,
        "decision": decision,
        "zip_path": zip_p,
        "figures": figs,
        "predictions_df": pred_df,
        "validation_df": val_res["validation_df"],
        "six_pillar_df": six_df,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run Phase 12 CellGemma Cloud Recovery, Execution & Validation")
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
    res = run_phase12_pipeline(
        execute_model=exec_flag,
        allow_model_download=bool(args.allow_model_download and exec_flag),
        allow_pilot_only=args.pilot_only,
        explicit_snapshot_download=exec_flag,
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
                    "execution_status_path": res["execution_status_path"],
                    "outcome_code": res["decision"]["outcome_code"],
                    "preflight_verdict": res["preflight"]["feasibility_verdict"],
                    "executed_perturbations": res["decision"]["executed_perturbations"],
                    "genuine_residual_rows": res["decision"]["genuine_residual_rows"],
                    "fallback_rows": res["decision"]["mean_global_fallback_rows"],
                    "zip_path": res.get("zip_path"),
                },
                indent=2,
            )
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
