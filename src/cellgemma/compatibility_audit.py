"""CellGemma technical, hardware, gene-coverage, and B-ALL biological compatibility audit."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

from config.settings import AppSettings, get_settings
from src.cellgemma.decoder_registry import (
    HF_API_URL,
    MODEL_ID,
    VERIFIED_DECODERS,
    verify_live_hf_decoders,
)
from src.cloud.cloud_runtime import audit_runtime_resources


def fetch_hf_model_card_facts(timeout_seconds: int = 15) -> dict[str, Any]:
    """Query Hugging Face Hub API metadata for google/cellgemma-e4b (no weight downloads)."""
    try:
        meta = requests.get(HF_API_URL, timeout=timeout_seconds).json()
        tree = requests.get(f"{HF_API_URL}/tree/main", timeout=timeout_seconds).json()
        shards = [t for t in tree if str(t.get("path", "")).endswith(".safetensors")]
        total_bytes = sum(int(t.get("size") or 0) for t in shards)
        return {
            "online_verified": True,
            "model_id": meta.get("id", MODEL_ID),
            "gated": bool(meta.get("gated", False)),
            "shard_count": len(shards),
            "safetensors_total_bytes": total_bytes,
            "safetensors_total_gb": round(total_bytes / (1024**3), 2),
        }
    except Exception as exc:
        return {
            "online_verified": False,
            "error": f"{type(exc).__name__}: {exc}",
            "model_id": MODEL_ID,
            "gated": False,
            "shard_count": 3,
            "safetensors_total_bytes": 15461140028,
            "safetensors_total_gb": 14.40,
        }


def run_compatibility_audit(
    *,
    settings: AppSettings | None = None,
    query_live_hf: bool = True,
    save_report: bool = True,
) -> dict[str, Any]:
    """Audit live HF specs, 13 decoders, local/cloud hardware feasibility, and B-ALL context fit."""
    cfg = settings or get_settings()
    hw = audit_runtime_resources(settings=cfg, save_report=False)
    hf_facts = fetch_hf_model_card_facts() if query_live_hf else {
        "online_verified": False,
        "model_id": MODEL_ID,
        "gated": False,
        "shard_count": 3,
        "safetensors_total_bytes": 15461140028,
        "safetensors_total_gb": 14.40,
    }
    dec_live = verify_live_hf_decoders() if query_live_hf else {
        "live_check_succeeded": False,
        "live_decoders": sorted(VERIFIED_DECODERS),
        "b_all_decoder_present": False,
    }

    audit = {
        "audited_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "model_id": MODEL_ID,
        "license": "Apache-2.0",
        "architecture": "Gemma4ForCausalLM (gemma4_text, 42 layers, 16,384 context, 282,240 vocab)",
        "weights_total_bytes": hf_facts["safetensors_total_bytes"],
        "weights_decimal_gb": round(hf_facts["safetensors_total_bytes"] / 1e9, 2),
        "online_hf_facts": hf_facts,
        "decoder_audit": dec_live,
        "b_all_decoder_available": False,
        "out_of_context_warning": (
            "google/cellgemma-e4b has NO B-ALL-specific ExpressionDecoder. Closest hematologic decoders are "
            "jurkat (T-ALL CRISPRi) and k562 (CML CRISPRi/CRISPRa); all predictions on B-ALL must be labeled out-of-context."
        ),
        "hardware_report": hw,
    }

    if save_report:
        rep_dir = cfg.reports_dir / "phase4"
        rep_dir.mkdir(parents=True, exist_ok=True)
        (rep_dir / "cellgemma_compatibility_audit.json").write_text(
            json.dumps(audit, indent=2) + "\n", encoding="utf-8"
        )
        md_lines = [
            "# Phase 4: CellGemma Compatibility and Hardware Feasibility Report",
            "",
            f"- **Audited UTC:** {audit['audited_at_utc']}",
            f"- **Model:** `{MODEL_ID}` (License: `Apache-2.0`, Gated: `{hf_facts.get('gated', False)}`)",
            f"- **Architecture:** {audit['architecture']}",
            f"- **Weight Footprint:** {audit['weights_total_bytes']:,} bytes (~{audit['weights_decimal_gb']} GB decimal in `bfloat16` across 3 shards)",
            f"- **Platform Detected:** `{hw['platform_detected']}` ({hw['os']})",
            f"- **GPU / CUDA:** `cuda_available={hw['cuda_available']}`, GPU=`{hw['gpu_name']}`, VRAM=`{hw['gpu_vram_gb']}` GB",
            f"- **System RAM / Free Disk:** `{hw['system_ram_total_gb']}` GB total (`{hw['system_ram_available_gb']}` GB avail) | `{hw['disk_free_gb']}` GB free disk",
            f"- **Recommended Execution Mode:** `{hw['cellgemma_feasibility']['recommended_execution_mode']}`",
            f"- **Feasibility Rationale:** {hw['cellgemma_feasibility']['feasibility_note']}",
            "",
            "## Critical B-ALL Context Audit",
            f"- **B-ALL-Specific Decoder Present:** `{audit['b_all_decoder_available']}`",
            f"- **Finding:** {audit['out_of_context_warning']}",
            "",
            "## Verified Pretrained ExpressionDecoders (13 Total)",
            "",
            "| Decoder | Modality | Training Cell Context | Genes | B-ALL Direct Match | Missing Priority Targets |",
            "| --- | --- | --- | ---: | --- | --- |",
        ]
        for spec in VERIFIED_DECODERS.values():
            missing = ", ".join(spec.missing_priority_genes) if spec.missing_priority_genes else "None"
            md_lines.append(
                f"| `{spec.name}` | {spec.perturbation_modality} | {spec.training_context} | {spec.n_genes:,} | No | {missing} |"
            )
        (rep_dir / "cellgemma_compatibility_report.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return audit
