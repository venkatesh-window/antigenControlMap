"""Lazy PyTorch/Transformers CellGemma loader and official ExpressionDecoder architecture."""

from __future__ import annotations

from dataclasses import dataclass
import gc
import json
from pathlib import Path
from typing import Any

import torch
from torch import nn
from torch.nn import functional as F

from config.settings import AppSettings, get_settings
from src.cellgemma.decoder_registry import MODEL_ID, validate_decoder_name
from src.cloud.cloud_runtime import (
    PINNED_CELLGEMMA_REVISION,
    audit_runtime_resources,
    check_gemma4_transformers_support,
)


class ExpressionDecoder(nn.Module):
    """Exact Stage 2 MLP decoder from google/cellgemma-e4b keeping baseline + delta >= 0."""

    def __init__(self, input_dim: int, hidden_dims: list[int], max_exp_arg: float = 88.0) -> None:
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers: list[nn.Module] = [self.bn0]
        d = input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features: torch.Tensor, control_expression: torch.Tensor) -> torch.Tensor:
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


@dataclass
class LoadedDecoderBundle:
    """Loaded Stage 2 decoder weights + metadata."""

    decoder_name: str
    decoder: ExpressionDecoder
    mean_deltas: dict[str, float]
    genes: list[str]


def load_expression_decoder(
    decoder_name: str,
    *,
    cache_dir: Path | None = None,
    allow_download: bool = False,
    model_revision: str = PINNED_CELLGEMMA_REVISION,
) -> LoadedDecoderBundle:
    """Load named ExpressionDecoder (<= ~1 MB weights + mean_delta_global.json) without double decoders/ nesting."""
    spec = validate_decoder_name(decoder_name)
    if cache_dir is not None:
        base_dir = Path(cache_dir)
        # Avoid double decoders/decoders/<name> nesting whether caller passes .../models/decoders or .../models.
        if base_dir.name == "decoders":
            dl_root = base_dir.parent
            local_dir = base_dir / spec.name
        else:
            dl_root = base_dir
            nested_dir = base_dir / "decoders" / spec.name
            flat_dir = base_dir / spec.name
            local_dir = flat_dir if (flat_dir / "config.json").exists() else nested_dir
        cfg_p = local_dir / "config.json"
        w_p = local_dir / "model.safetensors"
        d_p = local_dir / "mean_delta_global.json"
    else:
        dl_root = None
        cfg_p = w_p = d_p = Path("__missing__")

    if not (cfg_p.exists() and w_p.exists() and d_p.exists()):
        if not allow_download:
            raise FileNotFoundError(
                f"Decoder {spec.name!r} artifacts not cached locally and allow_download=False."
            )
        from huggingface_hub import hf_hub_download  # type: ignore[import-not-found]

        dl_dir_arg = str(dl_root) if dl_root is not None else None
        cfg_p = Path(
            hf_hub_download(
                MODEL_ID,
                f"decoders/{spec.name}/config.json",
                revision=model_revision,
                local_dir=dl_dir_arg,
            )
        )
        w_p = Path(
            hf_hub_download(
                MODEL_ID,
                f"decoders/{spec.name}/model.safetensors",
                revision=model_revision,
                local_dir=dl_dir_arg,
            )
        )
        d_p = Path(
            hf_hub_download(
                MODEL_ID,
                f"decoders/{spec.name}/mean_delta_global.json",
                revision=model_revision,
                local_dir=dl_dir_arg,
            )
        )

    import safetensors.torch  # type: ignore[import-not-found]

    cfg_json = json.loads(cfg_p.read_text(encoding="utf-8"))
    mean_deltas = {str(k).upper(): float(v) for k, v in json.loads(d_p.read_text(encoding="utf-8")).items()}
    decoder = ExpressionDecoder(cfg_json["input_dim"], list(cfg_json["hidden_dims"]))
    decoder.load_state_dict(safetensors.torch.load_file(str(w_p)))
    decoder.eval()
    return LoadedDecoderBundle(
        decoder_name=spec.name,
        decoder=decoder,
        mean_deltas=mean_deltas,
        genes=sorted(mean_deltas.keys()),
    )


def download_cellgemma_snapshot_to_ephemeral_cache(
    *,
    models_cache_dir: Path | None = None,
    model_revision: str = PINNED_CELLGEMMA_REVISION,
    allow_download: bool = False,
) -> dict[str, Any]:
    """Download pinned CellGemma shards to ephemeral VM cache and record standalone download duration."""
    if not allow_download:
        raise PermissionError("Refusing CellGemma snapshot download when allow_download=False.")
    import time
    from huggingface_hub import snapshot_download  # type: ignore[import-not-found]

    t0 = time.perf_counter()
    snap_dir = snapshot_download(
        MODEL_ID,
        revision=model_revision,
        cache_dir=str(models_cache_dir) if models_cache_dir else None,
        allow_patterns=["*.json", "*.safetensors", "*.txt", "*.model"],
    )
    return {
        "model_id": MODEL_ID,
        "model_revision": model_revision,
        "snapshot_dir": str(snap_dir),
        "download_duration_seconds": round(float(time.perf_counter() - t0), 2),
    }


def resolve_model_input_device(model: Any) -> torch.device:
    """Resolve input embedding device safely for single-GPU and multi-GPU device_map='auto' sharding."""
    get_emb = getattr(model, "get_input_embeddings", None)
    if callable(get_emb):
        try:
            emb = get_emb()
            weight = getattr(emb, "weight", None)
            if weight is not None and getattr(weight, "device", None) is not None:
                if weight.device.type != "meta":
                    return weight.device
        except Exception:
            pass
    hf_map = getattr(model, "hf_device_map", None)
    if isinstance(hf_map, dict):
        for key in ("model.embed_tokens", "embed_tokens", "model.language_model.embed_tokens"):
            if key in hf_map:
                raw_dev = hf_map[key]
                lbl = f"cuda:{raw_dev}" if isinstance(raw_dev, int) else str(raw_dev).strip().lower()
                if lbl.isdigit():
                    lbl = f"cuda:{int(lbl)}"
                if lbl not in {"meta", "disk"}:
                    return torch.device(lbl)
    try:
        for param in model.parameters():
            if getattr(param, "device", None) is not None and param.device.type != "meta":
                return param.device
    except Exception:
        pass
    dev = getattr(model, "device", None)
    if isinstance(dev, torch.device) and dev.type != "meta":
        return dev
    return torch.device("cpu")


def apply_turing_fp32_overflow_workaround(model: Any) -> dict[str, Any]:
    """Apply a hardware-specific workaround for Turing (SM < 8.0) 4-bit NF4 FP16 overflow.

    IMPORTANT: This is a hardware-specific numerical workaround observed on Tesla T4
    (commit 0a82c40: unpatched 4bit_nf4_fp16 produced 1,975,680/1,975,680 NaN logits in
    Gemma4TextMLP/per_layer_projection). It is NOT a general model correction.
    """
    import types

    backbone = getattr(model, "model", None)
    layers = getattr(backbone, "layers", None) if backbone is not None else None
    if layers is None or len(layers) == 0:
        raise RuntimeError(
            "Cannot apply Turing FP32 overflow workaround: model.model.layers is missing or empty."
        )

    def _fp32_safe_mlp_forward(self: Any, x: torch.Tensor) -> torch.Tensor:
        gate = self.act_fn(self.gate_proj(x)).float()
        up = self.up_proj(x).float()
        product = gate * up
        if hasattr(self.down_proj, "compute_dtype"):
            old_dtype = self.down_proj.compute_dtype
            try:
                self.down_proj.compute_dtype = torch.float32
                return self.down_proj(product)
            finally:
                self.down_proj.compute_dtype = old_dtype
        w = getattr(self.down_proj, "weight", None)
        if w is not None:
            product = product.to(device=w.device, dtype=w.dtype)
        return self.down_proj(product)

    mlp_count = 0
    proj_count = 0
    for layer in layers:
        mlp = getattr(layer, "mlp", None)
        if mlp is not None and hasattr(mlp, "gate_proj") and hasattr(mlp, "up_proj") and hasattr(mlp, "down_proj"):
            mlp.forward = types.MethodType(_fp32_safe_mlp_forward, mlp)
            mlp_count += 1
        plp = getattr(layer, "per_layer_projection", None)
        if plp is not None and hasattr(plp, "compute_dtype"):
            plp.compute_dtype = torch.float32
            proj_count += 1

    lm_head = getattr(model, "lm_head", None)
    lm_head_patched = False
    if lm_head is not None and hasattr(lm_head, "weight"):
        def _safe_lm_head_forward(self: Any, hidden_states: torch.Tensor) -> torch.Tensor:
            hs = hidden_states.to(device=self.weight.device, dtype=self.weight.dtype)
            return F.linear(hs, self.weight, getattr(self, "bias", None))

        lm_head.forward = types.MethodType(_safe_lm_head_forward, lm_head)
        lm_head_patched = True

    if mlp_count == 0 or not lm_head_patched:
        raise RuntimeError(
            f"Incomplete Turing FP32 workaround (mlp_layers_patched={mlp_count}, lm_head_cast_applied={lm_head_patched})."
        )

    return {
        "applied": True,
        "workaround_type": "hardware_specific_turing_fp16_overflow_workaround",
        "is_general_model_correction": False,
        "mlp_layers_patched": mlp_count,
        "per_layer_projections_patched": proj_count,
        "lm_head_cast_applied": lm_head_patched,
    }


def verify_model_logits_finite(
    model: Any,
    tokenizer: Any,
    *,
    prompt: str = "Test",
    logits_to_keep: int = 8,
) -> dict[str, Any]:
    """Run one bounded-memory inference_mode forward pass and abort loudly if any logit is NaN or Inf."""
    from src.validation.phase26_stage1_prep import (
        release_gpu_temporaries,
        validate_finite_logits_bounded,
    )

    dev = resolve_model_input_device(model)
    inputs = None
    try:
        raw_inputs = tokenizer(prompt, return_tensors="pt", add_special_tokens=False)
        inputs = {k: (v.to(dev) if hasattr(v, "to") else v) for k, v in raw_inputs.items()}
        try:
            info = validate_finite_logits_bounded(
                model,
                inputs,
                logits_to_keep=logits_to_keep,
                target_label="load_smoke_check",
            )
            return info
        except RuntimeError as exc:
            if "Non-finite logits detected" in str(exc):
                raise RuntimeError(f"Model logits failed finiteness check ({exc}). Aborting inference.") from exc
            raise
    finally:
        del inputs
        release_gpu_temporaries(torch_mod=torch)


def load_cellgemma_stage1_model(
    *,
    settings: AppSettings | None = None,
    allow_download: bool = False,
    prefer_4bit: bool = True,
    models_cache_dir: Path | None = None,
    model_revision: str = PINNED_CELLGEMMA_REVISION,
    error_log_path: Path | None = None,
    prevent_repeat_failure_retry: bool = True,
    explicit_snapshot_download: bool = False,
    apply_t4_fp32_workaround: bool | None = None,
    verify_finite_logits: bool = True,
    execution_strategy: str = "single_best_gpu",
) -> tuple[Any, Any, dict[str, Any]]:
    """Lazily load google/cellgemma-e4b ONLY when hardware, transformers>=5.18, and permission checks pass."""
    if not allow_download:
        raise PermissionError(
            "Refusing automatic download of 15.46 GB CellGemma weights (allow_download=False)."
        )

    hw = audit_runtime_resources(settings=settings, target_path=models_cache_dir, save_report=False)
    feas = hw["cellgemma_feasibility"]
    if not (feas["bf16_supported"] or feas["quantized_4bit_supported"]):
        raise RuntimeError(
            f"Hardware check blocked CellGemma model loading: {feas['feasibility_note']}"
        )

    gemma4_ok, gemma4_note = check_gemma4_transformers_support()
    if not gemma4_ok:
        raise RuntimeError(f"Incompatible model architecture environment: {gemma4_note}")

    use_native_bf16 = bool(hw.get("cuda_bf16_supported", False))
    compute_dtype = torch.bfloat16 if use_native_bf16 else torch.float16
    use_4bit = bool(prefer_4bit and feas["quantized_4bit_supported"]) or (not feas["bf16_supported"] and feas["quantized_4bit_supported"])
    cc_str = hw.get("cuda_compute_capability")
    try:
        cc_float = float(cc_str) if cc_str else 0.0
    except (TypeError, ValueError):
        cc_float = 0.0
    should_apply_fp32_workaround = (
        bool(apply_t4_fp32_workaround)
        if apply_t4_fp32_workaround is not None
        else bool(use_4bit and compute_dtype == torch.float16 and 0.0 < cc_float < 8.0)
    )
    gpu_count = int(hw.get("gpu_count") or 0)
    from src.validation.phase26_stage1_prep import (
        ESTIMATED_4BIT_STATIC_WEIGHTS_GIB,
        ESTIMATED_LARGEST_SINGLE_MODULE_GIB,
        build_multi_gpu_memory_plan,
        inspect_model_device_placement,
        query_cuda_devices,
    )

    memory_plan: dict[str, Any] | None = None
    participating_gpu_ids: list[int] = []
    max_memory: dict[int | str, str] = {}
    if torch.cuda.is_available() and gpu_count > 0:
        cuda_devices = query_cuda_devices(torch)
        est_static = ESTIMATED_4BIT_STATIC_WEIGHTS_GIB if use_4bit else 15.5
        memory_plan = build_multi_gpu_memory_plan(
            cuda_devices,
            execution_strategy=execution_strategy,
            ram_free_gib=hw.get("system_ram_available_gb"),
            estimated_static_weights_gib=est_static,
            estimated_largest_module_gib=ESTIMATED_LARGEST_SINGLE_MODULE_GIB,
        )
        if not memory_plan["eligible"]:
            raise RuntimeError(
                f"GPU placement preflight blocked CellGemma model loading ({execution_strategy}): {memory_plan['blockers']}"
            )
        participating_gpu_ids = list(memory_plan["participating_gpu_ids"])
        max_memory = dict(memory_plan["max_memory"])
        dev_map: Any = "auto"
        # Evaluate Turing workaround against participating GPU(s) (handles heterogeneous hosts).
        if apply_t4_fp32_workaround is None:
            part_ccs = []
            for d in cuda_devices:
                if int(d["index"]) in participating_gpu_ids:
                    try:
                        part_ccs.append(float(d["compute_capability"]))
                    except (TypeError, ValueError):
                        pass
            if part_ccs:
                should_apply_fp32_workaround = bool(
                    use_4bit and compute_dtype == torch.float16 and any(0.0 < cc < 8.0 for cc in part_ccs)
                )
    else:
        dev_map = {"": 0} if gpu_count == 1 else "auto"
    cfg_fingerprint = (
        f"{MODEL_ID}@{model_revision}|4bit={use_4bit}|dtype={compute_dtype}|strategy={execution_strategy}|"
        f"fp32_wa={should_apply_fp32_workaround}|gpus={gpu_count}|part={participating_gpu_ids}|host={hw.get('gpu_name')}"
    )

    if prevent_repeat_failure_retry and error_log_path is not None and error_log_path.exists():
        try:
            prev_err = json.loads(error_log_path.read_text(encoding="utf-8"))
            if prev_err.get("config_fingerprint") == cfg_fingerprint and prev_err.get("error_type"):
                raise RuntimeError(
                    f"Skipping duplicate load after identical recorded failure ({prev_err.get('error_type')}: {prev_err.get('error_message')}). "
                    "Clear error_log_path to force retry."
                )
        except RuntimeError:
            raise
        except Exception:
            pass

    from datetime import datetime, timezone
    import time
    import traceback

    def _cuda_mem_snapshot() -> tuple[float | None, float | None, float | None]:
        if not (torch.cuda.is_available() and torch.cuda.device_count() > 0):
            return None, None, None
        n_d = torch.cuda.device_count()
        alloc = round(sum(float(torch.cuda.memory_allocated(i)) for i in range(n_d)) / (1024**3), 2)
        resv = round(sum(float(torch.cuda.memory_reserved(i)) for i in range(n_d)) / (1024**3), 2)
        free_list: list[float] = []
        for i in range(n_d):
            try:
                fb, _ = torch.cuda.mem_get_info(i)
                free_list.append(float(fb) / (1024**3))
            except Exception:
                pass
        free_gb = round(sum(free_list), 2) if free_list else None
        return free_gb, alloc, resv

    pre_free_gb, pre_alloc_gb, _ = _cuda_mem_snapshot()
    dl_secs: float | None = None
    from transformers import AutoModelForCausalLM, AutoTokenizer  # type: ignore[import-not-found]

    t0 = time.perf_counter()
    t_load_start = t0
    model = None
    tokenizer = None
    fp32_wa_info: dict[str, Any] = {
        "applied": False,
        "workaround_type": "hardware_specific_turing_fp16_overflow_workaround",
        "is_general_model_correction": False,
    }
    finite_check_info: dict[str, Any] = {"checked": False}
    try:
        cache_kw: dict[str, Any] = {"cache_dir": str(models_cache_dir)} if models_cache_dir else {}
        if explicit_snapshot_download:
            dl_res = download_cellgemma_snapshot_to_ephemeral_cache(
                models_cache_dir=models_cache_dir,
                model_revision=model_revision,
                allow_download=True,
            )
            dl_secs = float(dl_res["download_duration_seconds"])
            cache_kw["local_files_only"] = True

        t_load_start = time.perf_counter()
        tokenizer = AutoTokenizer.from_pretrained(MODEL_ID, revision=model_revision, **cache_kw)

        if use_4bit:
            from transformers import BitsAndBytesConfig  # type: ignore[import-not-found]

            bnb_cfg = BitsAndBytesConfig(
                load_in_4bit=True,
                bnb_4bit_quant_type="nf4",
                bnb_4bit_compute_dtype=compute_dtype,
                bnb_4bit_use_double_quant=True,
            )
            mm_kw: dict[str, Any] = (
                {"max_memory": max_memory}
                if (dev_map == "auto" and max_memory and hw["packages"].get("accelerate") is not None)
                else {}
            )
            model = AutoModelForCausalLM.from_pretrained(
                MODEL_ID,
                revision=model_revision,
                device_map=dev_map,
                dtype=compute_dtype,
                low_cpu_mem_usage=True,
                quantization_config=bnb_cfg,
                **mm_kw,
                **cache_kw,
            ).eval()
            precision = f"4bit_nf4_{'bf16' if compute_dtype == torch.bfloat16 else 'fp16'}"
        else:
            mm_kw = (
                {"max_memory": max_memory}
                if (dev_map == "auto" and max_memory and hw["packages"].get("accelerate") is not None)
                else {}
            )
            model = AutoModelForCausalLM.from_pretrained(
                MODEL_ID,
                revision=model_revision,
                device_map=dev_map,
                dtype=compute_dtype,
                low_cpu_mem_usage=True,
                **mm_kw,
                **cache_kw,
            ).eval()
            precision = "bfloat16" if compute_dtype == torch.bfloat16 else "float16"

        device_placement = inspect_model_device_placement(
            model,
            participating_gpu_ids=participating_gpu_ids,
            torch_mod=torch,
        )
        if use_4bit and device_placement["offloaded_to_cpu_or_disk"]:
            raise RuntimeError(
                f"4-bit NF4 model offloaded module(s) to CPU/disk: {device_placement['offloaded_to_cpu_or_disk'][:10]}"
            )
        if should_apply_fp32_workaround:
            fp32_wa_info = apply_turing_fp32_overflow_workaround(model)
        if verify_finite_logits:
            finite_check_info = verify_model_logits_finite(model, tokenizer)
    except Exception as exc:
        if error_log_path is not None:
            error_log_path.parent.mkdir(parents=True, exist_ok=True)
            err_payload = {
                "recorded_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "config_fingerprint": cfg_fingerprint,
                "error_type": type(exc).__name__,
                "error_message": str(exc),
                "traceback": traceback.format_exc(),
                "fp32_workaround": fp32_wa_info,
                "hardware": {
                    "gpu_name": hw.get("gpu_name"),
                    "total_gpu_vram_gb": hw.get("total_gpu_vram_gb"),
                    "pre_load_free_vram_gb": pre_free_gb,
                    "system_ram_total_gb": hw.get("system_ram_total_gb"),
                },
            }
            error_log_path.write_text(json.dumps(err_payload, indent=2) + "\n", encoding="utf-8")
        del model
        del tokenizer
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        raise

    model_load_secs = round(float(time.perf_counter() - t_load_start), 2)
    load_secs = round(float(time.perf_counter() - t0), 2)
    post_free_gb, gpu_alloc_gb, gpu_reserved_gb = _cuda_mem_snapshot()
    vram_consumed_gb = (
        round(max(0.0, float(pre_free_gb) - float(post_free_gb)), 2)
        if (pre_free_gb is not None and post_free_gb is not None)
        else gpu_alloc_gb
    )
    load_info = {
        "model_id": MODEL_ID,
        "model_revision": model_revision,
        "precision": precision,
        "device_map": dev_map,
        "execution_strategy": execution_strategy,
        "max_memory_requested": max_memory,
        "memory_plan": memory_plan,
        "device_placement": device_placement,
        "multi_gpu_sharding_active": device_placement["multi_gpu_sharding_active"],
        "download_duration_seconds": dl_secs,
        "model_load_duration_seconds": model_load_secs,
        "load_duration_seconds": load_secs,
        "gpu_name": hw.get("gpu_name"),
        "gpu_vram_gb": hw.get("gpu_vram_gb"),
        "total_gpu_vram_gb": hw.get("total_gpu_vram_gb"),
        "pre_load_free_vram_gb": pre_free_gb,
        "pre_load_allocated_gb": pre_alloc_gb,
        "post_load_free_vram_gb": post_free_gb,
        "vram_consumed_gb": vram_consumed_gb,
        "cuda_compute_capability": hw.get("cuda_compute_capability"),
        "gpu_allocated_gb": gpu_alloc_gb,
        "gpu_reserved_gb": gpu_reserved_gb,
        "transformers_version": hw["packages"].get("transformers"),
        "torch_version": hw["packages"].get("torch"),
        "fp32_workaround": fp32_wa_info,
        "finite_logits_check": finite_check_info,
    }
    return model, tokenizer, load_info


def run_controlled_model_loading_smoke_test(
    *,
    settings: AppSettings | None = None,
    allow_download: bool = False,
    models_cache_dir: Path | None = None,
    model_revision: str = PINNED_CELLGEMMA_REVISION,
) -> dict[str, Any]:
    """Verify Stage 1 tokenizer/model loading cleanly on cloud GPU and release VRAM before pilot starts."""
    model = None
    tokenizer = None
    try:
        model, tokenizer, load_info = load_cellgemma_stage1_model(
            settings=settings,
            allow_download=allow_download,
            models_cache_dir=models_cache_dir,
            model_revision=model_revision,
        )
        eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
        cd19_ids = tokenizer.encode("CD19", add_special_tokens=False)
        dev_str = str(getattr(model, "device", "unknown"))
        return {
            "loaded": True,
            "load_info": load_info,
            "eot_token_id": eot_id,
            "cd19_single_token_count": len(cd19_ids),
            "cd19_token_ids": cd19_ids,
            "device": dev_str,
            "vram_released_after_smoke": True,
        }
    finally:
        del model
        del tokenizer
        gc.collect()
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
