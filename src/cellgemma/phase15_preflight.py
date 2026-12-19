"""Phase 15 free-cloud GPU preflight, environment logger & strict cloud-bundle ingestion."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import platform
import shutil
import subprocess
from typing import Any
import zipfile

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.cellgemma.decoder_registry import MODEL_ID
from src.cellgemma.upstream_audit import VERIFIED_SAFETENSORS_BREAKDOWN, _run_tiny_bnb_nf4_sanity_check
from src.cloud.cloud_runtime import (
    MIN_TRANSFORMERS_FOR_GEMMA4,
    PINNED_CELLGEMMA_REVISION,
    audit_phase7_runtime,
)
from src.cloud.cloud_storage import resolve_cloud_storage_paths

PILOT_PERTURBATION_IDS: tuple[str, ...] = ("CRISPR_KD_ZNF143_jurkat", "DRUG_Panobinostat_tahoe")
PILOT_ANTIGENS_7: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "GPNMB")
ALLOWED_INGEST_STATUSES: frozenset[str] = frozenset({
    "executed",
    "failed",
    "failed_runtime",
    "skipped",
    "skipped_missing_input",
    "skipped_model_incompatible",
    "skipped_hardware",
    "unsupported",
    "not_executed",
    "NOT EXECUTED",
    "UNSUPPORTED",
})
ALLOWED_PRED_CATEGORIES: frozenset[str] = frozenset({
    "genuine_stage1_residual_prediction",
    "mean_global_fallback_only",
    "not_executed",
    "unsupported",
    "failed",
    "failed_inference",
    "skipped_missing_input",
    "skipped_model_incompatible",
    "skipped_hardware",
})


def normalize_phase15_prediction_schema(df: pd.DataFrame) -> pd.DataFrame:
    """Align inference_engine output columns to the Phase 15 ingestion schema without fabricating values."""
    out = df.copy()
    alias_pairs = (
        ("stage1_emitted_in_target", "stage1_emitted_target"),
        ("b_all_context_match", "b_all_decoder_match"),
        ("gpu_vram_peak_gb", "gpu_vram_peak_gib"),
        ("executed_at_utc", "prediction_timestamp_utc"),
        ("decoder_context", "decoder_training_context"),
    )
    for src_col, dst_col in alias_pairs:
        if src_col in out.columns and dst_col not in out.columns:
            out[dst_col] = out[src_col]

    if "mean_global_fallback_used" not in out.columns and "prediction_category" in out.columns:
        fb_vals: list[bool | None] = []
        exec_col = out["execution_status"].astype(str) if "execution_status" in out.columns else pd.Series([""] * len(out))
        for st, cat in zip(exec_col, out["prediction_category"].astype(str)):
            if st == "executed":
                fb_vals.append(cat == "mean_global_fallback_only")
            else:
                fb_vals.append(None)
        out["mean_global_fallback_used"] = fb_vals

    if "random_seed" not in out.columns:
        out["random_seed"] = pd.NA

    return out


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _probe_nvidia_smi() -> dict[str, Any]:
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=name,memory.total,memory.free,driver_version,compute_cap", "--format=csv,noheader,nounits"],
            text=True,
            stderr=subprocess.DEVNULL,
            timeout=6,
        ).strip()
        if not out:
            return {"detected": False}
        gpus = []
        for line in out.splitlines():
            parts = [p.strip() for p in line.split(",")]
            gpus.append({
                "name": parts[0],
                "total_vram_gib": round(float(parts[1]) / 1024.0, 2),
                "free_vram_gib": round(float(parts[2]) / 1024.0, 2),
                "driver_version": parts[3] if len(parts) > 3 else None,
                "compute_cap": parts[4] if len(parts) > 4 else None,
            })
        return {"detected": True, "gpu_count": len(gpus), "gpus": gpus}
    except Exception:
        return {"detected": False}


def _git_head(repo_root: Path) -> str:
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=str(repo_root), text=True, stderr=subprocess.DEVNULL, timeout=5).strip()
    except Exception:
        return "unknown"


def run_phase15_preflight(
    *,
    settings: AppSettings | None = None,
    test_bnb_kernel: bool = True,
    models_cache_dir: Path | None = None,
    save_outputs: bool = True,
) -> dict[str, Any]:
    """Run zero-weight-download preflight audit for Colab Free, Kaggle Free, or local workstation."""
    cfg = settings or get_settings()
    out_dir = cfg.reports_dir / "phase15"
    out_dir.mkdir(parents=True, exist_ok=True)

    plat = "google_colab" if Path("/content").exists() else ("kaggle_notebook" if Path("/kaggle/working").exists() else "local_cpu_or_workstation")
    storage = resolve_cloud_storage_paths(platform_name=plat, settings=cfg)
    cache_dir = models_cache_dir or storage.models_dir
    hw = audit_phase7_runtime(settings=cfg, target_path=cache_dir, save_report=False)
    nvsmi = _probe_nvidia_smi()

    cuda_ok = bool(hw.get("cuda_available", False))
    total_vram = float(hw.get("total_gpu_vram_gb") or 0.0)
    free_vram = float(hw.get("free_gpu_vram_gb") or 0.0)
    cc_str = hw.get("cuda_compute_capability")
    cc_float = float(cc_str) if cc_str else 0.0
    disk_gb = float(hw.get("disk_free_gb") or 0.0)
    ram_gb = float(hw.get("system_ram_total_gb") or 0.0)
    gemma4_ok = bool((hw.get("phase6_model_compatibility") or {}).get("gemma4_transformers_compatible", False))

    bnb_ok = False
    bnb_note = "Skipped (no CUDA GPU)."
    if test_bnb_kernel and cuda_ok and cc_float >= 7.0:
        bnb_ok, bnb_note = _run_tiny_bnb_nf4_sanity_check()
    elif cuda_ok and cc_float < 7.0:
        bnb_note = f"Compute capability SM {cc_str} < 7.0; modern 4-bit BitsAndBytes NF4 unsupported."

    blockers: list[str] = []
    if not cuda_ok:
        blockers.append(f"PyTorch CUDA unavailable (torch={hw['packages'].get('torch')}).")
        if nvsmi.get("detected"):
            g0 = nvsmi["gpus"][0]
            blockers.append(
                f"Physical GPU {g0['name']} has only {g0['total_vram_gib']} GiB VRAM "
                f"(free={g0['free_vram_gib']} GiB; compute_cap={g0.get('compute_cap')}), below 9.071 GiB static / ~12.2 GiB peak 4-bit NF4 requirement."
            )
    elif cc_float < 7.0:
        blockers.append(f"GPU compute capability SM {cc_str} < 7.0 (avoid Pascal P100; select Colab T4 SM 7.5 or Kaggle T4 x2).")
    elif max(free_vram, 0.0) < 12.2 and total_vram < 13.5:
        blockers.append(f"Insufficient GPU VRAM (total={total_vram:.2f} GiB, free={free_vram:.2f} GiB; need >=13.5 GiB free or >=22 GiB BF16).")
    elif cuda_ok and free_vram > 0.0 and free_vram < 12.2:
        blockers.append(f"Free VRAM ({free_vram:.2f} GiB) below ~12.2 GiB estimated 4-bit NF4 peak with KV cache.")

    if not gemma4_ok:
        blockers.append(str((hw.get("phase6_model_compatibility") or {}).get("gemma4_compatibility_note") or f"transformers >= {MIN_TRANSFORMERS_FOR_GEMMA4} required."))
    for pkg in ("accelerate", "bitsandbytes", "safetensors", "huggingface_hub"):
        if not hw["packages"].get(pkg):
            blockers.append(f"Required ML package '{pkg}' is not installed.")
    if test_bnb_kernel and cuda_ok and cc_float >= 7.0 and not bnb_ok and not bool(hw["cellgemma_feasibility"].get("bf16_supported")):
        blockers.append(f"BitsAndBytes tiny NF4 sanity check failed: {bnb_note}")
    if disk_gb < 22.0:
        blockers.append(f"Free disk at {cache_dir} ({disk_gb:.2f} GB) < 22.0 GB threshold for 15.46 GB shards.")
    if ram_gb < 11.5:
        blockers.append(f"System RAM ({ram_gb:.2f} GB) < 11.5 GB staging minimum.")

    feasible = len(blockers) == 0
    if feasible:
        if hw.get("cuda_bf16_supported") and total_vram >= 22.0:
            verdict = "READY_NATIVE_BF16"
        elif int(hw.get("gpu_count") or 1) >= 2:
            verdict = "READY_MULTI_GPU_4BIT_NF4_FP16"
        else:
            verdict = "READY_SINGLE_T4_4BIT_NF4_FP16"
    elif not cuda_ok and nvsmi.get("detected"):
        verdict = "BLOCKED_LOCAL_CPU_TORCH_AND_LOW_VRAM_GPU"
    elif not cuda_ok:
        verdict = "BLOCKED_NO_CUDA_GPU"
    elif cc_float > 0.0 and cc_float < 7.0:
        verdict = "BLOCKED_UNSUPPORTED_PASCAL_SM60"
    elif not gemma4_ok:
        verdict = "BLOCKED_TRANSFORMERS_VERSION"
    else:
        verdict = "BLOCKED_HARDWARE_OR_LIBRARY_REQUIREMENTS"

    preflight = {
        "preflight_at_utc": _utc_now(),
        "platform": plat,
        "ephemeral_cache_dir": str(cache_dir),
        "weights_downloaded": False,
        "model_id": MODEL_ID,
        "pinned_revision": PINNED_CELLGEMMA_REVISION,
        "preflight_feasible": feasible,
        "feasibility_verdict": verdict,
        "b_all_decoder_exists": False,
        "blockers": blockers,
        "nvidia_smi": nvsmi,
        "torch_cuda_available": cuda_ok,
        "gpu_model": hw.get("gpu_name"),
        "gpu_count": hw.get("gpu_count"),
        "total_vram_gib": hw.get("total_gpu_vram_gb"),
        "free_vram_gib": hw.get("free_gpu_vram_gb"),
        "cuda_compute_capability": cc_str,
        "native_bf16": bool(hw.get("cuda_bf16_supported", False)),
        "system_ram_gb": ram_gb,
        "ephemeral_disk_free_gb": disk_gb,
        "bnb_tiny_nf4_sanity_passed": bnb_ok,
        "bnb_tiny_nf4_sanity_note": bnb_note,
        "estimated_memory_gib": {
            "bf16_weights": VERIFIED_SAFETENSORS_BREAKDOWN["total_gib"],
            "unquantized_ple_and_embed": VERIFIED_SAFETENSORS_BREAKDOWN["unquantized_total_gib"],
            "nf4_static": VERIFIED_SAFETENSORS_BREAKDOWN["estimated_4bit_nf4_static_total_gib"],
            "nf4_est_peak_with_kv": VERIFIED_SAFETENSORS_BREAKDOWN["estimated_peak_vram_with_kv_gib"],
            "bf16_est_peak_with_kv": 21.5,
        },
        "packages": hw.get("packages"),
        "git_head": _git_head(cfg.project_root),
    }

    env_info = {
        "captured_at_utc": _utc_now(),
        "os": platform.platform(),
        "python_version": platform.python_version(),
        "cpu_count": hw.get("cpu_count"),
        "system_ram_total_gb": hw.get("system_ram_total_gb"),
        "system_ram_available_gb": hw.get("system_ram_available_gb"),
        "disk_free_gb": disk_gb,
        "packages": hw.get("packages"),
        "nvidia_smi": nvsmi,
        "git_head": _git_head(cfg.project_root),
    }

    # Build unexecuted Pilot A + Pilot B table cleanly when preflight blocks local execution
    if save_outputs:
        (out_dir / "phase15_local_preflight_log.json").write_text(json.dumps(preflight, indent=2) + "\n", encoding="utf-8")
        (out_dir / "phase15_environment_info.json").write_text(json.dumps(env_info, indent=2) + "\n", encoding="utf-8")
        if not feasible:
            _write_blocked_pilot_tables(out_dir, preflight)

    return preflight


def _write_blocked_pilot_tables(out_dir: Path, preflight: dict[str, Any]) -> None:
    reason = "; ".join(preflight.get("blockers") or ["Preflight failed."])
    specs = [
        ("CRISPR_KD_ZNF143_jurkat", "crispr_genetic", "ZNF143", "jurkat", "Jurkat (T-ALL leukemic cell line)", "OUT_OF_CONTEXT_T_ALL_VS_B_ALL"),
        ("DRUG_Panobinostat_tahoe", "small_molecule", "PANOBINOSTAT", "tahoe", "Tahoe-100M (102 solid lines; 0 B-ALL lines)", "OUT_OF_CONTEXT_SOLID_VS_B_ALL"),
    ]
    rows: list[dict[str, Any]] = []
    for pid, ptype, tgt, dec, ctx, warn in specs:
        for ag in PILOT_ANTIGENS_7:
            rows.append({
                "perturbation_id": pid,
                "perturbation_type": ptype,
                "perturbation_target": tgt,
                "decoder": dec,
                "decoder_training_context": ctx,
                "baseline_id": "GSE153670_PreCART19_BM_RAW",
                "context_match": warn,
                "b_all_decoder_match": False,
                "target_antigen": ag,
                "input_expression_log1p": np.nan,
                "predicted_expression": np.nan,
                "predicted_log2_fc": np.nan,
                "prediction_category": "not_executed",
                "stage1_emitted_target": None,
                "mean_global_fallback_used": None,
                "random_seed": None,
                "runtime_seconds": np.nan,
                "gpu_vram_peak_gib": np.nan,
                "prediction_timestamp_utc": None,
                "execution_status": "NOT EXECUTED",
                "status_reason": reason,
                "model_id": MODEL_ID,
                "model_revision": PINNED_CELLGEMMA_REVISION,
            })
    pd.DataFrame(rows).to_csv(out_dir / "phase15_pilot_predictions.csv", index=False)
    manifest = {
        "generated_at_utc": _utc_now(),
        "model_id": MODEL_ID,
        "model_revision": PINNED_CELLGEMMA_REVISION,
        "execution_status": "NOT EXECUTED",
        "outcome_code": preflight["feasibility_verdict"],
        "weights_downloaded": False,
        "model_loaded": False,
        "b_all_decoder_exists": False,
        "pilots_planned": 2,
        "pilots_executed": 0,
        "prediction_rows": len(rows),
        "non_null_predictions": 0,
        "genuine_stage1_residual_rows": 0,
        "mean_global_fallback_rows": 0,
        "cloud_execution_note": (
            "Local agent environment cannot access user Google Colab or Kaggle accounts. "
            "Run notebooks/phase15_colab_cellgemma_pilot.ipynb or notebooks/phase15_kaggle_cellgemma_pilot.ipynb "
            "on a free T4 GPU, then import the ZIP via `python -m src.cellgemma.phase15_preflight --ingest-bundle <zip>`."
        ),
        "blockers": preflight["blockers"],
    }
    (out_dir / "phase15_inference_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def ingest_phase15_cloud_bundle(
    bundle_path: Path,
    *,
    settings: AppSettings | None = None,
    expected_revision: str = PINNED_CELLGEMMA_REVISION,
    write_outputs: bool = True,
) -> dict[str, Any]:
    """Validate and ingest a genuine Colab/Kaggle Phase 15 ZIP bundle or CSV, rejecting malformed/fabricated rows."""
    cfg = settings or get_settings()
    src = Path(bundle_path)
    if not src.exists():
        raise FileNotFoundError(f"Cloud bundle not found: {src}")

    raw_df: pd.DataFrame | None = None
    meta: dict[str, Any] = {}
    if src.suffix.lower() == ".zip":
        with zipfile.ZipFile(src, "r") as zf:
            names = [n for n in zf.namelist() if ".." not in n and not n.startswith(("/", "\\"))]
            csvs = [n for n in names if n.endswith("phase15_pilot_predictions.csv") or n.endswith("cellgemma_predictions.csv")]
            if not csvs:
                raise ValueError(f"No Phase 15 predictions CSV found in archive: {src}")
            with zf.open(csvs[0]) as fh:
                raw_df = pd.read_csv(fh)
            for jn in names:
                if jn.endswith(".json"):
                    try:
                        with zf.open(jn) as fh:
                            meta[Path(jn).name] = json.loads(fh.read().decode("utf-8"))
                    except Exception:
                        pass
    else:
        raw_df = pd.read_csv(src)

    if raw_df is None or raw_df.empty:
        raise ValueError("Imported Phase 15 predictions CSV is empty.")

    raw_df = normalize_phase15_prediction_schema(raw_df)

    req_cols = {
        "perturbation_id", "target_antigen", "decoder", "model_revision",
        "execution_status", "prediction_category", "predicted_expression", "predicted_log2_fc",
    }
    missing = sorted(req_cols - set(raw_df.columns))
    if missing:
        raise ValueError(f"Malformed predictions CSV missing columns: {missing}")

    bad_status = sorted(set(raw_df["execution_status"].astype(str)) - ALLOWED_INGEST_STATUSES)
    if bad_status:
        raise ValueError(f"Invalid execution_status value(s): {bad_status}")
    bad_cat = sorted(set(raw_df["prediction_category"].astype(str)) - ALLOWED_PRED_CATEGORIES)
    if bad_cat:
        raise ValueError(f"Invalid prediction_category value(s): {bad_cat}")

    # Enforce strict revision & finiteness for executed rows, and never allow fallback labeled as genuine residual
    exec_mask = raw_df["execution_status"].astype(str) == "executed"
    if exec_mask.any():
        revs = set(raw_df.loc[exec_mask, "model_revision"].astype(str))
        if revs != {expected_revision}:
            raise ValueError(f"Revision mismatch in executed rows: expected {expected_revision}, got {sorted(revs)}")
        ex_v = pd.to_numeric(raw_df.loc[exec_mask, "predicted_expression"], errors="coerce")
        lfc_v = pd.to_numeric(raw_df.loc[exec_mask, "predicted_log2_fc"], errors="coerce")
        if ex_v.isna().any() or not np.all(np.isfinite(ex_v.to_numpy(dtype=float))):
            raise ValueError("Executed rows contain non-finite predicted_expression values.")
        if lfc_v.isna().any() or not np.all(np.isfinite(lfc_v.to_numpy(dtype=float))):
            raise ValueError("Executed rows contain non-finite predicted_log2_fc values.")
        if "mean_global_fallback_used" in raw_df.columns:
            bad_fb = raw_df.loc[
                exec_mask
                & (raw_df["mean_global_fallback_used"].astype(str).str.lower() == "true")
                & (raw_df["prediction_category"].astype(str) == "genuine_stage1_residual_prediction")
            ]
            if not bad_fb.empty:
                raise ValueError("Rejected fabricated label: mean_global_fallback_used=True cannot be labeled genuine_stage1_residual_prediction.")

    dedup_key = [c for c in ("perturbation_id", "target_antigen", "random_seed") if c in raw_df.columns]
    n_dups = int(raw_df.duplicated(subset=dedup_key).sum())
    cleaned = raw_df.drop_duplicates(subset=dedup_key, keep="first").reset_index(drop=True)

    # Guard: NEVER silently label out-of-context decoders as B-ALL matched
    if "b_all_decoder_match" in cleaned.columns:
        ooc = cleaned["decoder"].astype(str).str.lower().isin({"jurkat", "tahoe", "k562", "hepg2", "rpe1", "sciplex", "l1000", "norman", "vcc", "parse", "dong", "tisch", "emeraldbay"})
        cleaned.loc[ooc, "b_all_decoder_match"] = False

    exec_df = cleaned[cleaned["execution_status"].astype(str) == "executed"]
    summary = {
        "ingested_at_utc": _utc_now(),
        "source_path": str(src),
        "raw_rows": int(len(raw_df)),
        "dedup_removed_rows": n_dups,
        "retained_rows": int(len(cleaned)),
        "executed_rows": int(len(exec_df)),
        "genuine_residual_rows": int((exec_df["prediction_category"] == "genuine_stage1_residual_prediction").sum()) if not exec_df.empty else 0,
        "mean_global_fallback_rows": int((exec_df["prediction_category"] == "mean_global_fallback_only").sum()) if not exec_df.empty else 0,
        "metadata_files": sorted(meta.keys()),
    }
    if write_outputs:
        out_dir = cfg.reports_dir / "phase15" / "cloud_ingested"
        out_dir.mkdir(parents=True, exist_ok=True)
        cleaned.to_csv(out_dir / "phase15_ingested_predictions.csv", index=False)
        (out_dir / "phase15_ingestion_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return {"summary": summary, "cleaned_df": cleaned, "metadata": meta}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Phase 15 CellGemma Free Cloud Preflight & Bundle Ingestion")
    parser.add_argument("--ingest-bundle", type=Path, default=None)
    parser.add_argument("--no-bnb-check", action="store_true")
    args = parser.parse_args(argv)
    if args.ingest_bundle is not None:
        res = ingest_phase15_cloud_bundle(args.ingest_bundle)
        print(json.dumps(res["summary"], indent=2))
    else:
        res = run_phase15_preflight(test_bnb_kernel=not args.no_bnb_check)
        print(json.dumps({
            "verdict": res["feasibility_verdict"],
            "feasible": res["preflight_feasible"],
            "weights_downloaded": res["weights_downloaded"],
            "blockers": res["blockers"],
        }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
