"""Phase 10 Live Pinned CellGemma Upstream Inspection & Lightweight Cloud Preflight Audit."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import struct
from typing import Any

import requests

from config.settings import AppSettings, get_settings
from src.cellgemma.decoder_registry import MODEL_ID
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION, audit_phase7_runtime
from src.cloud.cloud_storage import resolve_cloud_storage_paths

VERIFIED_SAFETENSORS_BREAKDOWN = {
    "total_tensors": 665,
    "shard_count": 3,
    "shards": [
        "model-00001-of-00003.safetensors",
        "model-00002-of-00003.safetensors",
        "model-00003-of-00003.safetensors",
    ],
    "total_bytes": 15461062740,
    "total_gib": 14.399,
    "total_gb": 15.461,
    "embed_tokens_bytes": 1445068800,
    "embed_tokens_gib": 1.346,
    "embed_tokens_per_layer_bytes": 6069288960,
    "embed_tokens_per_layer_gib": 5.652,
    "norms_and_scalars_bytes": 1120340,
    "norms_and_scalars_gib": 0.001,
    "unquantized_total_gib": 6.999,
    "quantizable_linear_raw_gib": 7.400,
    "estimated_4bit_nf4_linear_gib": 2.072,
    "estimated_4bit_nf4_static_total_gib": 9.071,
    "estimated_peak_vram_with_kv_gib": 12.2,
}


def inspect_pinned_upstream_cellgemma(
    *,
    model_revision: str = PINNED_CELLGEMMA_REVISION,
    query_live_hf: bool = True,
    inspect_shard_headers: bool = False,
    timeout_seconds: int = 20,
) -> dict[str, Any]:
    """Verify upstream CellGemma config, generation params, tokenizer setup & safetensors footprint (zero full download)."""
    base_url = f"https://huggingface.co/{MODEL_ID}/raw/{model_revision}"
    live_ok = False
    hf_config: dict[str, Any] = {}
    gen_config: dict[str, Any] = {}
    tok_config: dict[str, Any] = {}
    index_meta: dict[str, Any] = {}
    live_shard_breakdown: dict[str, Any] | None = None
    errors: list[str] = []

    if query_live_hf:
        try:
            r_cfg = requests.get(f"{base_url}/config.json", timeout=timeout_seconds)
            r_cfg.raise_for_status()
            hf_config = r_cfg.json()

            r_gen = requests.get(f"{base_url}/generation_config.json", timeout=timeout_seconds)
            if r_gen.ok:
                gen_config = r_gen.json()

            r_tok = requests.get(f"{base_url}/tokenizer_config.json", timeout=timeout_seconds)
            if r_tok.ok:
                tok_config = r_tok.json()

            r_idx = requests.get(f"{base_url}/model.safetensors.index.json", timeout=timeout_seconds)
            if r_idx.ok:
                idx_d = r_idx.json()
                index_meta = {
                    "metadata": idx_d.get("metadata"),
                    "tensor_count": len(idx_d.get("weight_map") or {}),
                    "shards": sorted(set((idx_d.get("weight_map") or {}).values())),
                }
            live_ok = True
        except Exception as exc:
            errors.append(f"{type(exc).__name__}: {exc}")

        if live_ok and inspect_shard_headers:
            try:
                shards = index_meta.get("shards") or VERIFIED_SAFETENSORS_BREAKDOWN["shards"]
                groups = {"embed_tokens": 0, "embed_tokens_per_layer": 0, "per_layer_proj": 0, "norm": 0, "linear": 0, "other": 0}
                total_b = 0
                for sh in shards:
                    s_url = f"https://huggingface.co/{MODEL_ID}/resolve/{model_revision}/{sh}"
                    r0 = requests.get(s_url, headers={"Range": "bytes=0-7"}, timeout=timeout_seconds, allow_redirects=True)
                    r0.raise_for_status()
                    hlen = struct.unpack("<Q", r0.content)[0]
                    r1 = requests.get(s_url, headers={"Range": f"bytes=8-{8 + hlen - 1}"}, timeout=timeout_seconds, allow_redirects=True)
                    r1.raise_for_status()
                    hdr = json.loads(r1.content.decode("utf-8"))
                    for k, meta in hdr.items():
                        if k == "__metadata__":
                            continue
                        off0, off1 = meta["data_offsets"]
                        nb = off1 - off0
                        total_b += nb
                        if k == "model.embed_tokens.weight":
                            groups["embed_tokens"] += nb
                        elif k == "model.embed_tokens_per_layer.weight":
                            groups["embed_tokens_per_layer"] += nb
                        elif "per_layer" in k and "norm" not in k:
                            groups["per_layer_proj"] += nb
                        elif "norm" in k:
                            groups["norm"] += nb
                        elif k.endswith(".weight") and len(meta["shape"]) == 2:
                            groups["linear"] += nb
                        else:
                            groups["other"] += nb
                unq = (groups["embed_tokens"] + groups["embed_tokens_per_layer"] + groups["norm"] + groups["other"]) / (1024**3)
                lin = (groups["linear"] + groups["per_layer_proj"]) / (1024**3)
                live_shard_breakdown = {
                    "total_bytes": total_b,
                    "unquantized_gib": round(unq, 3),
                    "quantizable_linear_raw_gib": round(lin, 3),
                    "estimated_4bit_nf4_static_gib": round(unq + lin * 0.28, 3),
                }
            except Exception as exc:
                errors.append(f"HeaderRangeProbeError: {exc}")

    return {
        "inspected_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "model_id": MODEL_ID,
        "pinned_revision": model_revision,
        "live_hf_query_succeeded": live_ok,
        "verified_config": {
            "architectures": hf_config.get("architectures") or ["Gemma4ForCausalLM"],
            "model_type": hf_config.get("model_type") or "gemma4_text",
            "dtype": hf_config.get("dtype") or "bfloat16",
            "num_hidden_layers": hf_config.get("num_hidden_layers") or 42,
            "hidden_size": hf_config.get("hidden_size") or 2560,
            "hidden_size_per_layer_input": hf_config.get("hidden_size_per_layer_input") or 256,
            "vocab_size": hf_config.get("vocab_size") or 282240,
            "vocab_size_per_layer_input": hf_config.get("vocab_size_per_layer_input") or 282240,
            "tie_word_embeddings": hf_config.get("tie_word_embeddings", True),
            "sliding_window": hf_config.get("sliding_window") or 512,
            "num_attention_heads": hf_config.get("num_attention_heads") or 8,
            "num_key_value_heads": hf_config.get("num_key_value_heads") or 2,
            "num_kv_shared_layers": hf_config.get("num_kv_shared_layers") or 18,
            "max_position_embeddings": hf_config.get("max_position_embeddings") or 131072,
            "model_card_context_limit": 16384,
            "quantization_config_in_repo": hf_config.get("quantization_config"),
        },
        "official_stage1_inference_spec": {
            "prompt_wrapper": "<bos><|turn>user\\n{prompt}<turn|>\\n<|turn>model\\n",
            "add_special_tokens": False,
            "top_k": 1000,
            "do_sample": True,
            "temperature": 0.7,
            "max_new_tokens": 8192,
            "tokenizer_class": tok_config.get("tokenizer_class") or "GemmaTokenizer",
            "min_transformers_version": gen_config.get("transformers_version") or "5.18.0",
        },
        "official_stage2_decoder_spec": {
            "class_name": "ExpressionDecoder",
            "input_dim": 12,
            "hidden_dims": [32, 32, 32],
            "mean_delta_file": "mean_delta_global.json",
            "baseline_transform": "max(0, control + mean_delta_global)",
        },
        "safetensors_memory_breakdown": live_shard_breakdown or VERIFIED_SAFETENSORS_BREAKDOWN,
        "index_metadata": index_meta,
        "quantization_and_offload_constraints": {
            "unquantized_ple_and_embeddings_gib": 6.999,
            "note": (
                "Default 4-bit BitsAndBytes NF4 leaves embed_tokens (1.346 GiB) and embed_tokens_per_layer (5.652 GiB) "
                "unquantized in FP16/BF16, making static 4-bit weights ~9.071 GiB (9.74 GB SI). Turing T4 (SM 7.5) lacks "
                "native BF16 and must force torch.float16. Single-GPU T4 (15.0 GiB total / ~14.7 GiB usable) can fit static "
                "weights plus compressed GQA+sliding KV cache (~12.2 GiB peak), unless allocator fragmentation or CPU offload triggers."
            ),
        },
        "query_errors": errors,
    }


def _run_tiny_bnb_nf4_sanity_check() -> tuple[bool, str]:
    """Test tiny 64x64 4-bit NF4 Linear forward pass on active CUDA GPU without downloading any HuggingFace model."""
    try:
        import bitsandbytes as bnb  # type: ignore[import-not-found]
        import torch

        if not torch.cuda.is_available() or torch.cuda.device_count() == 0:
            return False, "No CUDA device available for BitsAndBytes NF4 kernel check."
        layer = bnb.nn.Linear4bit(64, 64, bias=False, quant_type="nf4", compute_dtype=torch.float16).to("cuda:0")
        x = torch.randn((1, 64), dtype=torch.float16, device="cuda:0")
        with torch.no_grad():
            y = layer(x)
        ok = bool(torch.isfinite(y).all().item())
        del layer, x, y
        torch.cuda.empty_cache()
        return ok, "Tiny NF4 4-bit CUDA kernel sanity pass succeeded." if ok else "Non-finite output from NF4 test."
    except Exception as exc:
        return False, f"{type(exc).__name__}: {exc}"


def run_phase10_preflight(
    *,
    settings: AppSettings | None = None,
    query_live_hf: bool = True,
    test_bnb_kernel: bool = True,
    models_cache_dir: Path | None = None,
    model_revision: str = PINNED_CELLGEMMA_REVISION,
    save_outputs: bool = True,
) -> dict[str, Any]:
    """Execute lightweight zero-weight-download preflight audit for Colab Free / Kaggle Free / Local CPU."""
    cfg = settings or get_settings()
    p10_dir = cfg.reports_dir / "phase10"
    p10_dir.mkdir(parents=True, exist_ok=True)

    storage = resolve_cloud_storage_paths(platform_name="google_colab" if Path("/content").exists() else ("kaggle_notebook" if Path("/kaggle/working").exists() else "local_cpu_or_workstation"), settings=cfg)
    cache_probe = models_cache_dir or storage.models_dir
    hw = audit_phase7_runtime(settings=cfg, target_path=cache_probe, save_report=False)
    upstream = inspect_pinned_upstream_cellgemma(
        model_revision=model_revision,
        query_live_hf=query_live_hf,
        inspect_shard_headers=False,
    )

    feas = hw["cellgemma_feasibility"]
    p6m = hw.get("phase6_model_compatibility", {})
    cuda_ok = bool(hw.get("cuda_available", False))
    gemma4_ok = bool(p6m.get("gemma4_transformers_compatible", False))
    disk_gb = float(hw.get("disk_free_gb") or 0.0)
    ram_gb = float(hw.get("system_ram_total_gb") or 0.0)
    total_vram = float(hw.get("total_gpu_vram_gb") or 0.0)
    cc_str = hw.get("cuda_compute_capability")
    cc_float = float(cc_str) if cc_str else 0.0

    bnb_ok = False
    bnb_note = "Skipped (no CUDA GPU)."
    if test_bnb_kernel and cuda_ok and cc_float >= 7.0:
        bnb_ok, bnb_note = _run_tiny_bnb_nf4_sanity_check()
    elif cuda_ok and cc_float < 7.0:
        bnb_note = f"CUDA compute capability SM {cc_str} < 7.0 (Pascal P100 cannot run modern 4-bit BitsAndBytes kernels)."

    blockers: list[str] = []
    if not cuda_ok:
        blockers.append("No CUDA GPU detected.")
    elif cc_float < 7.0:
        blockers.append(f"Unsupported GPU compute capability SM {cc_str} (< 7.0); use Colab T4 (SM 7.5) or Kaggle T4 x2.")
    elif total_vram < 11.5:
        blockers.append(f"Total GPU VRAM ({total_vram:.2f} GiB) below 11.5 GiB 4-bit NF4 minimum.")
    if not gemma4_ok:
        blockers.append(str(p6m.get("gemma4_compatibility_note") or "Incompatible transformers (need >=5.18.0 for Gemma4ForCausalLM)."))
    if test_bnb_kernel and cuda_ok and not bnb_ok and not feas.get("bf16_supported"):
        blockers.append(f"BitsAndBytes tiny 4-bit NF4 sanity test failed: {bnb_note}")
    if disk_gb < 22.0:
        blockers.append(f"Ephemeral disk free space at {cache_probe} ({disk_gb:.2f} GB) < 22.0 GB required for 15.46 GB shards.")
    if ram_gb < 11.5 and not feas.get("bf16_supported"):
        blockers.append(f"System RAM ({ram_gb:.2f} GB) too tight for shard staging.")

    preflight_feasible = len(blockers) == 0 and bool(feas.get("quantized_4bit_supported") or feas.get("bf16_supported"))
    if preflight_feasible:
        if feas.get("bf16_supported") and hw.get("cuda_bf16_supported"):
            verdict = "READY_NATIVE_BF16"
        elif int(hw.get("gpu_count") or 1) >= 2:
            verdict = "READY_MULTI_GPU_4BIT_NF4_FP16"
        else:
            verdict = "READY_SINGLE_T4_4BIT_NF4_FP16"
    elif not cuda_ok:
        verdict = "BLOCKED_LOCAL_CPU_NO_GPU"
    elif cc_float > 0.0 and cc_float < 7.0:
        verdict = "BLOCKED_UNSUPPORTED_PASCAL_SM60"
    elif not gemma4_ok:
        verdict = "BLOCKED_TRANSFORMERS_VERSION"
    elif disk_gb < 22.0:
        verdict = "BLOCKED_DISK_INSUFFICIENT"
    else:
        verdict = "BLOCKED_RESOURCE_OR_QUANT_CHECK"

    preflight = {
        "preflight_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "platform": hw["platform_detected"],
        "ephemeral_cache_dir": str(cache_probe),
        "weights_downloaded": False,
        "preflight_feasible": preflight_feasible,
        "feasibility_verdict": verdict,
        "blockers": blockers,
        "bnb_tiny_nf4_sanity_passed": bnb_ok,
        "bnb_tiny_nf4_sanity_note": bnb_note,
        "gpu_model": hw.get("gpu_name"),
        "gpu_count": hw.get("gpu_count"),
        "total_vram_gb": hw.get("total_gpu_vram_gb"),
        "per_gpu_vram_gb": hw.get("gpu_vram_gb"),
        "free_vram_gb": hw.get("free_gpu_vram_gb"),
        "per_gpu_free_vram_gb": hw.get("per_gpu_free_vram_gb"),
        "cuda_compute_capability": hw.get("cuda_compute_capability"),
        "native_bf16": hw.get("cuda_bf16_supported"),
        "system_ram_gb": hw.get("system_ram_total_gb"),
        "ephemeral_disk_free_gb": hw.get("disk_free_gb"),
        "packages": hw.get("packages"),
        "estimated_4bit_static_gib": VERIFIED_SAFETENSORS_BREAKDOWN["estimated_4bit_nf4_static_total_gib"],
        "estimated_peak_vram_gib": VERIFIED_SAFETENSORS_BREAKDOWN["estimated_peak_vram_with_kv_gib"],
        "pinned_revision_verified_live": upstream["live_hf_query_succeeded"],
        "pinned_revision": model_revision,
        "hardware_report": hw,
    }

    if save_outputs:
        (p10_dir / "phase10_upstream_requirements.json").write_text(json.dumps(upstream, indent=2) + "\n", encoding="utf-8")
        (p10_dir / "phase10_preflight_report.json").write_text(json.dumps(preflight, indent=2) + "\n", encoding="utf-8")

    return {"preflight": preflight, "upstream": upstream}
