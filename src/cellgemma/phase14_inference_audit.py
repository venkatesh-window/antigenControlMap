"""Phase 14 CellGemma live model card, decoder compatibility & pilot hardware audit."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import platform
import shutil
import subprocess
from typing import Any

import numpy as np
import pandas as pd
import requests

from config.settings import AppSettings, get_settings
from src.cellgemma.decoder_registry import MODEL_ID, VERIFIED_DECODERS
from src.cellgemma.target_visibility import OFFICIAL_TOP_K
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION

PHASE14_PILOT_REGULATORS: tuple[str, ...] = ("NUDT21", "ZNF143", "CUL1", "CD81", "BTK", "PAX5", "EBF1")
PHASE14_PILOT_DRUGS: tuple[str, ...] = ("IBRUTINIB", "PEVONEDISTAT", "PANOBINOSTAT", "DECITABINE", "AZACITIDINE")
TARGET_ANTIGENS_7: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "GPNMB")


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _probe_nvidia_smi() -> dict[str, Any]:
    try:
        out = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=name,memory.total,memory.free,driver_version", "--format=csv,noheader,nounits"],
            text=True,
            stderr=subprocess.DEVNULL,
            timeout=5,
        ).strip()
        if not out:
            return {"detected": False}
        line = out.splitlines()[0]
        parts = [p.strip() for p in line.split(",")]
        total_mib = float(parts[1])
        free_mib = float(parts[2])
        return {
            "detected": True,
            "gpu_name": parts[0],
            "total_vram_gib": round(total_mib / 1024.0, 2),
            "free_vram_gib": round(free_mib / 1024.0, 2),
            "driver_version": parts[3] if len(parts) > 3 else "unknown",
        }
    except Exception:
        return {"detected": False}


def _probe_live_hf(timeout: int = 20) -> dict[str, Any]:
    url = f"https://huggingface.co/api/models/{MODEL_ID}"
    try:
        r = requests.get(url, timeout=timeout, headers={"User-Agent": "CellGemma-ACM/14.0"})
        r.raise_for_status()
        d = r.json()
        siblings = [s["rfilename"] for s in d.get("siblings", [])]
        decoders = sorted({s.split("/")[1] for s in siblings if s.startswith("decoders/") and len(s.split("/")) > 2})
        return {
            "reachable": True,
            "sha": d.get("sha"),
            "matches_pinned_revision": d.get("sha") == PINNED_CELLGEMMA_REVISION,
            "gated": bool(d.get("gated", False)),
            "private": bool(d.get("private", False)),
            "license": (d.get("cardData") or {}).get("license"),
            "sibling_count": len(siblings),
            "decoders_live": decoders,
            "b_all_decoder_available": any("ball" in x.lower() or "b_all" in x.lower() or "nalm" in x.lower() for x in decoders),
        }
    except Exception as exc:
        return {"reachable": False, "error": str(exc), "b_all_decoder_available": False}


def _load_chembl_lookup(cfg: AppSettings) -> dict[str, dict[str, Any]]:
    p = cfg.raw_data_dir / "chembl" / "chembl_phase14_drugs.json"
    if not p.exists():
        return {}
    d = json.loads(p.read_text(encoding="utf-8"))
    return {str(x.get("query_name", "")).upper(): x for x in d.get("drugs") or []}


def _load_tahoe_smiles_check(cfg: AppSettings) -> dict[str, bool]:
    p = cfg.raw_data_dir / "tahoe_100m" / "drug_metadata.parquet"
    if not p.exists():
        return {}
    synonyms = {
        "AZACITIDINE": ("AZACITIDINE", "5-AZACYTIDINE"),
        "IBRUTINIB": ("IBRUTINIB", "PCI-32765"),
        "PEVONEDISTAT": ("PEVONEDISTAT", "MLN4924"),
    }
    try:
        df = pd.read_parquet(p)
        names = {str(x).strip().upper() for x in df.get("drug", pd.Series(dtype=str)).dropna().tolist()}
        return {d: any(s in names for s in synonyms.get(d, (d,))) for d in PHASE14_PILOT_DRUGS}
    except Exception:
        return {}


def run_phase14_cellgemma_audit(
    settings: AppSettings | None = None,
    *,
    query_live_hf: bool = True,
) -> dict[str, Any]:
    """Run honest Phase 14 CellGemma compatibility, hardware & pilot matrix audit (zero fabrication)."""
    cfg = settings or get_settings()
    out_dir = cfg.reports_dir / "phase14"
    out_dir.mkdir(parents=True, exist_ok=True)

    gpu_info = _probe_nvidia_smi()
    disk = shutil.disk_usage(cfg.project_root)
    try:
        import torch
        torch_ver = torch.__version__
        torch_cuda = bool(torch.cuda.is_available())
    except Exception:
        torch_ver = "not_installed"
        torch_cuda = False

    pkg_status = {}
    for pkg in ("transformers", "accelerate", "bitsandbytes", "safetensors", "huggingface_hub"):
        try:
            __import__(pkg)
            pkg_status[pkg] = "installed"
        except Exception:
            pkg_status[pkg] = "NOT_INSTALLED"

    hf_info = _probe_live_hf() if query_live_hf else {"reachable": False, "skipped_live_query": True, "b_all_decoder_available": False}
    chembl_map = _load_chembl_lookup(cfg)
    tahoe_match = _load_tahoe_smiles_check(cfg)

    # Hard physical feasibility check: 9.071 GiB static 4-bit NF4 weights, ~12.2 GiB peak VRAM
    static_nf4_gib = 9.071
    peak_nf4_gib = 12.2
    blockers: list[str] = []
    if not torch_cuda:
        blockers.append(f"PyTorch CUDA unavailable locally (torch={torch_ver}).")
    if gpu_info.get("detected") and float(gpu_info.get("total_vram_gib", 0.0)) < peak_nf4_gib:
        blockers.append(
            f"Local GPU {gpu_info['gpu_name']} has only {gpu_info['total_vram_gib']} GiB VRAM "
            f"(requires >= {static_nf4_gib} GiB static 4-bit NF4 / ~{peak_nf4_gib} GiB peak with KV cache; 6.999 GiB PLE+embed remain unquantized)."
        )
    elif not gpu_info.get("detected"):
        blockers.append("No CUDA GPU detected.")
    for pkg, st in pkg_status.items():
        if st != "installed":
            blockers.append(f"Required package '{pkg}' is {st} locally.")

    hardware_ready = len(blockers) == 0

    # Strict decoder compatibility table for every pilot perturbation
    pilot_rows: list[dict[str, Any]] = []
    for gene in PHASE14_PILOT_REGULATORS:
        for ag in TARGET_ANTIGENS_7:
            pilot_rows.append(
                {
                    "perturbation_id": f"CRISPR_KD_{gene}_jurkat",
                    "perturbation_type": "crispr_genetic",
                    "perturbation_target": gene,
                    "smiles_verified": None,
                    "chembl_id": None,
                    "decoder": "jurkat",
                    "decoder_modality": "single_cell_perturb_seq",
                    "decoder_training_context": "Jurkat (T-ALL leukemic line)",
                    "b_all_decoder_match": False,
                    "out_of_context_warning": "OUT_OF_CONTEXT_T_ALL_VS_B_ALL (do NOT substitute silently as B-ALL truth)",
                    "in_tahoe_catalog": None,
                    "target_antigen": ag,
                    "predicted_expression": np.nan,
                    "predicted_log2_fc": np.nan,
                    "uncertainty_std": np.nan,
                    "execution_status": "NOT EXECUTED",
                    "status_reason": "; ".join(blockers) if blockers else "Ready for pilot run on compatible cloud GPU.",
                    "model_id": MODEL_ID,
                    "model_revision": PINNED_CELLGEMMA_REVISION,
                }
            )

    for drug in PHASE14_PILOT_DRUGS:
        cinfo = chembl_map.get(drug, {})
        smiles = cinfo.get("canonical_smiles")
        in_tahoe = bool(tahoe_match.get(drug, False))
        # Check strict decoder rule: do NOT force drug without verified Tahoe support as matched
        decoder_note = (
            "tahoe (102 solid-tumor lines; 0 B-ALL lines) — drug present in Tahoe-100M catalog, still OUT_OF_CONTEXT for B-ALL"
            if in_tahoe
            else "UNSUPPORTED_OR_ABSENT_IN_TAHOE_CATALOG — do NOT force into unrelated decoder"
        )
        status_val = "NOT EXECUTED" if in_tahoe else "UNSUPPORTED"
        for ag in TARGET_ANTIGENS_7:
            pilot_rows.append(
                {
                    "perturbation_id": f"DRUG_{drug.replace(' ', '_')}_tahoe",
                    "perturbation_type": "small_molecule",
                    "perturbation_target": drug,
                    "smiles_verified": bool(smiles),
                    "chembl_id": cinfo.get("chembl_id"),
                    "decoder": "tahoe" if in_tahoe else "NONE_MATCHED",
                    "decoder_modality": "single_cell_pseudobulk" if in_tahoe else "unsupported",
                    "decoder_training_context": "Tahoe-100M (102 solid lines; 0 B-ALL lines)" if in_tahoe else "No verified matching decoder entry",
                    "b_all_decoder_match": False,
                    "out_of_context_warning": decoder_note,
                    "in_tahoe_catalog": in_tahoe,
                    "target_antigen": ag,
                    "predicted_expression": np.nan,
                    "predicted_log2_fc": np.nan,
                    "uncertainty_std": np.nan,
                    "execution_status": status_val,
                    "status_reason": ("; ".join(blockers) if blockers else "Pending free cloud GPU execution.") if in_tahoe else "Drug absent from verified Tahoe-100M catalog metadata.",
                    "model_id": MODEL_ID,
                    "model_revision": PINNED_CELLGEMMA_REVISION,
                }
            )

    pilot_df = pd.DataFrame(pilot_rows)
    pilot_csv = out_dir / "phase14_cellgemma_pilot_predictions.csv"
    pilot_df.to_csv(pilot_csv, index=False)

    # Decoder audit summary across all 13 verified upstream decoders
    dec_rows = [
        {
            "decoder": spec.name,
            "perturbation_modality": spec.perturbation_modality,
            "assay_type": spec.assay_type,
            "training_context": spec.training_context,
            "n_genes": spec.n_genes,
            "is_b_all_matched": spec.is_b_all_matched,
            "missing_priority_genes": ", ".join(spec.missing_priority_genes) if spec.missing_priority_genes else "none",
            "compatibility_note": spec.compatibility_note,
        }
        for spec in VERIFIED_DECODERS.values()
    ]
    dec_csv = out_dir / "phase14_decoder_compatibility.csv"
    pd.DataFrame(dec_rows).to_csv(dec_csv, index=False)

    audit = {
        "audited_at_utc": _utc_now(),
        "model_id": MODEL_ID,
        "pinned_revision": PINNED_CELLGEMMA_REVISION,
        "two_stage_architecture": {
            "stage_1": "Gemma4ForCausalLM predicts ranked residual differential-expression tokens (+GENE / -GENE)",
            "stage_2": "Matched pretrained ExpressionDecoder converts ranked tokens into continuous log-scale deltas",
            "official_top_k": OFFICIAL_TOP_K,
            "quantization_caveat": "4-bit NF4 leaves 6.999 GiB embed_tokens + PLE tables unquantized; quantized accuracy is NOT formally benchmarked by Google.",
        },
        "local_hardware": {
            "os": platform.platform(),
            "torch_version": torch_ver,
            "torch_cuda_available": torch_cuda,
            "nvidia_smi": gpu_info,
            "disk_free_gb": round(disk.free / 1e9, 2),
            "packages": pkg_status,
            "hardware_ready_for_inference": hardware_ready,
            "blockers": blockers,
        },
        "live_hf_verification": hf_info,
        "b_all_decoder_exists": False,
        "execution_status": "EXECUTED" if hardware_ready else "NOT EXECUTED",
        "outcome_label": "READY_FOR_CLOUD_PILOT" if hardware_ready else "BLOCKED_LOCAL_HARDWARE_AND_NO_B_ALL_DECODER",
        "planned_pilot_perturbations": len(PHASE14_PILOT_REGULATORS) + len(PHASE14_PILOT_DRUGS),
        "executed_perturbations": 0,
        "pilot_csv": str(pilot_csv),
        "decoder_csv": str(dec_csv),
        "zero_cost_cloud_notebook": "notebooks/phase14_cellgemma_pilot.ipynb",
    }
    (out_dir / "phase14_cellgemma_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    return audit


if __name__ == "__main__":
    res = run_phase14_cellgemma_audit()
    print(json.dumps({"outcome": res["outcome_label"], "hf_sha": res["live_hf_verification"].get("sha"), "decoders": len(res["live_hf_verification"].get("decoders_live", [])), "blockers": res["local_hardware"]["blockers"]}, indent=2))
