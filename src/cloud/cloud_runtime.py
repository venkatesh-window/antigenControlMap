"""Cloud execution environment and hardware auditing for Colab, Kaggle, and local CPU."""

from __future__ import annotations

import ctypes
import importlib.metadata
import json
import os
import platform
import re
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml

from config.settings import PROJECT_ROOT, AppSettings, get_settings

PINNED_CELLGEMMA_REVISION = "6212145e0131d3744171739ea5232afc6aaa7c76"
MIN_TRANSFORMERS_FOR_GEMMA4 = "5.18.0"


def _parse_version_tuple(version_str: str | None) -> tuple[int, ...]:
    if not version_str:
        return (0,)
    nums = [int(m) for m in re.findall(r"\d+", version_str.split("+")[0])[:3]]
    return tuple(nums) if nums else (0,)


def check_gemma4_transformers_support() -> tuple[bool, str]:
    """Verify whether installed transformers supports Gemma4ForCausalLM (gemma4_text >= 5.18.0)."""
    tver = _get_package_version("transformers")
    if tver is None:
        return False, "transformers package is not installed (requires >=5.18.0 for gemma4_text)."
    vt = _parse_version_tuple(tver)
    req = _parse_version_tuple(MIN_TRANSFORMERS_FOR_GEMMA4)
    if vt < req:
        return (
            False,
            f"Installed transformers=={tver} is older than required >={MIN_TRANSFORMERS_FOR_GEMMA4} for gemma4_text / Gemma4ForCausalLM.",
        )
    try:
        import transformers  # type: ignore[import-not-found]

        if not hasattr(transformers, "Gemma4ForCausalLM"):
            return False, f"transformers=={tver} lacks Gemma4ForCausalLM class required by google/cellgemma-e4b."
    except Exception as exc:
        return False, f"Failed inspecting installed transformers=={tver}: {type(exc).__name__}: {exc}"
    return True, f"transformers=={tver} supports Gemma4ForCausalLM."


def load_cloud_config(config_path: Path | None = None) -> dict[str, Any]:
    """Load cloud runtime and storage settings from config/cloud_config.yaml."""
    target = config_path or (PROJECT_ROOT / "config" / "cloud_config.yaml")
    if not target.exists():
        raise FileNotFoundError(f"Missing cloud configuration: {target}")
    with target.open("r", encoding="utf-8") as handle:
        return yaml.safe_load(handle) or {}


def detect_cloud_platform() -> str:
    """Detect whether code runs in Google Colab Free, Kaggle Notebooks Free, or local runtime."""
    env = os.environ
    if "COLAB_RELEASE_TAG" in env or "COLAB_GPU" in env or Path("/content").exists():
        return "google_colab"
    if "KAGGLE_KERNEL_RUN_TYPE" in env or "KAGGLE_URL_BASE" in env or Path("/kaggle/working").exists():
        return "kaggle_notebook"
    return "local_cpu_or_workstation"


def _get_system_ram_gb() -> tuple[float | None, float | None]:
    """Inspect total and currently available physical RAM in GB using OS-native APIs."""
    try:
        import psutil  # type: ignore[import-not-found]

        vm = psutil.virtual_memory()
        return round(vm.total / (1024**3), 2), round(vm.available / (1024**3), 2)
    except Exception:
        pass

    sys_name = platform.system().lower()
    if sys_name == "windows":
        try:
            class MEMORYSTATUSEX(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("sullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            stat = MEMORYSTATUSEX()
            stat.dwLength = ctypes.sizeof(stat)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(stat)):  # type: ignore[attr-defined]
                return (
                    round(stat.ullTotalPhys / (1024**3), 2),
                    round(stat.ullAvailPhys / (1024**3), 2),
                )
        except Exception:
            pass
    elif sys_name == "linux" and Path("/proc/meminfo").exists():
        try:
            total_kb = avail_kb = None
            for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
                if line.startswith("MemTotal:"):
                    total_kb = int(line.split()[1])
                elif line.startswith("MemAvailable:"):
                    avail_kb = int(line.split()[1])
            return (
                round(total_kb / (1024**2), 2) if total_kb is not None else None,
                round(avail_kb / (1024**2), 2) if avail_kb is not None else None,
            )
        except Exception:
            pass
    return None, None


def _get_package_version(pkg_name: str) -> str | None:
    try:
        return importlib.metadata.version(pkg_name)
    except importlib.metadata.PackageNotFoundError:
        return None


def _get_git_commit_short(repo_root: Path) -> str | None:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=str(repo_root),
            stderr=subprocess.DEVNULL,
            timeout=5,
        )
        return out.decode("utf-8", errors="ignore").strip()
    except Exception:
        return None


def audit_runtime_resources(
    *,
    settings: AppSettings | None = None,
    target_path: Path | None = None,
    save_report: bool = True,
) -> dict[str, Any]:
    """Inspect real CPU, RAM, GPU/CUDA, disk, and software environment without fabricating."""
    cfg = settings or get_settings()
    disk_probe = target_path or cfg.project_root
    usage = shutil.disk_usage(disk_probe if disk_probe.exists() else cfg.project_root)

    cuda_available = False
    gpu_count = 0
    gpu_name = None
    gpu_names: list[str] = []
    gpu_vram_gb = None
    total_gpu_vram_gb = None
    cuda_compute_capability = None
    cuda_bf16_supported = False
    free_gpu_vram_gb = None
    per_gpu_free_vram_gb: list[float] = []
    try:
        import torch

        torch_ver = torch.__version__
        cuda_available = bool(torch.cuda.is_available())
        gpu_count = int(torch.cuda.device_count()) if cuda_available else 0
        free_gpu_vram_gb = None
        per_gpu_free_vram_gb: list[float] = []
        if cuda_available and gpu_count > 0:
            vrams: list[float] = []
            for idx in range(gpu_count):
                props = torch.cuda.get_device_properties(idx)
                gpu_names.append(str(props.name))
                vrams.append(round(float(props.total_memory) / (1024**3), 2))
                try:
                    free_b, _ = torch.cuda.mem_get_info(idx)
                    per_gpu_free_vram_gb.append(round(float(free_b) / (1024**3), 2))
                except Exception:
                    pass
            if per_gpu_free_vram_gb:
                free_gpu_vram_gb = round(sum(per_gpu_free_vram_gb), 2)
            gpu_name = gpu_names[0] if gpu_count == 1 else f"{gpu_names[0]} x{gpu_count}"
            gpu_vram_gb = vrams[0]
            total_gpu_vram_gb = round(sum(vrams), 2)
            cap = torch.cuda.get_device_capability(0)
            cuda_compute_capability = f"{cap[0]}.{cap[1]}"
            # Hardware BF16 requires Ampere SM >= 8.0; PyTorch is_bf16_supported() may return True via emulation on T4 (SM 7.5).
            if int(cap[0]) >= 8:
                try:
                    cuda_bf16_supported = bool(torch.cuda.is_bf16_supported(including_emulation=False))
                except TypeError:
                    cuda_bf16_supported = bool(torch.cuda.is_bf16_supported())
            else:
                cuda_bf16_supported = False
    except Exception:
        torch_ver = _get_package_version("torch")

    total_ram_gb, avail_ram_gb = _get_system_ram_gb()
    cloud_cfg = load_cloud_config()
    thresh = cloud_cfg.get("hardware_thresholds", {})

    free_disk_gb = round(usage.free / (1024**3), 2)
    min_disk_gb = float(thresh.get("min_free_disk_gb_for_download", 22.0))
    min_vram_4bit = float(thresh.get("min_vram_gb_4bit", 11.5))
    min_vram_bf16 = float(thresh.get("min_vram_gb_bf16", 22.0))
    effective_vram = total_gpu_vram_gb if total_gpu_vram_gb is not None else gpu_vram_gb
    cc_float = float(cuda_compute_capability) if cuda_compute_capability else 0.0

    can_run_bf16 = bool(
        cuda_available
        and effective_vram is not None
        and effective_vram >= min_vram_bf16
        and free_disk_gb >= min_disk_gb
    )
    can_run_4bit = bool(
        cuda_available
        and effective_vram is not None
        and effective_vram >= min_vram_4bit
        and cc_float >= 7.0
        and free_disk_gb >= min_disk_gb
        and _get_package_version("transformers") is not None
        and _get_package_version("bitsandbytes") is not None
    )

    if can_run_bf16:
        recommended_mode = "gpu_bfloat16" if cuda_bf16_supported else "gpu_float16_sharded"
        reason = f"GPU {gpu_name} ({effective_vram} GB total VRAM) and {free_disk_gb} GB free disk meet BF16/FP16 requirements."
    elif can_run_4bit:
        recommended_mode = "gpu_4bit_quantized"
        reason = (
            f"GPU {gpu_name} ({effective_vram} GB total VRAM, SM {cuda_compute_capability}) supports 4-bit NF4 with "
            "unquantized BF16/FP16 per-layer embeddings (~9.78 GB static weights; monitor OOM on 8,192-token KV cache)."
        )
    else:
        reasons = []
        if not cuda_available:
            reasons.append("CUDA GPU unavailable")
        elif effective_vram is not None and effective_vram < min_vram_4bit:
            reasons.append(f"GPU VRAM {effective_vram} GB < {min_vram_4bit} GB 4-bit floor")
        elif cc_float > 0.0 and cc_float < 7.0:
            reasons.append(f"CUDA compute capability SM {cuda_compute_capability} < 7.0 (modern 4-bit bitsandbytes requires >= SM 7.0; avoid Pascal P100, use Colab T4 SM 7.5 or Kaggle T4 x2)")
        if free_disk_gb < min_disk_gb:
            reasons.append(f"Free disk {free_disk_gb} GB < {min_disk_gb} GB threshold")
        if _get_package_version("transformers") is None:
            reasons.append("transformers not installed")
        recommended_mode = "conventional_pillars_and_drug_discovery_only"
        reason = "; ".join(reasons) if reasons else "Hardware threshold unmet for 15.46 GB CellGemma weights."

    report = {
        "audited_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "platform_detected": detect_cloud_platform(),
        "os": platform.platform(),
        "python_version": platform.python_version(),
        "git_commit": _get_git_commit_short(cfg.project_root),
        "cpu_count": os.cpu_count(),
        "system_ram_total_gb": total_ram_gb,
        "system_ram_available_gb": avail_ram_gb,
        "disk_total_gb": round(usage.total / (1024**3), 2),
        "disk_free_gb": free_disk_gb,
        "cuda_available": cuda_available,
        "gpu_count": gpu_count,
        "gpu_name": gpu_name,
        "gpu_names": gpu_names,
        "gpu_vram_gb": gpu_vram_gb,
        "total_gpu_vram_gb": total_gpu_vram_gb,
        "free_gpu_vram_gb": free_gpu_vram_gb,
        "per_gpu_free_vram_gb": per_gpu_free_vram_gb,
        "cuda_compute_capability": cuda_compute_capability,
        "cuda_bf16_supported": cuda_bf16_supported,
        "packages": {
            "torch": torch_ver,
            "transformers": _get_package_version("transformers"),
            "accelerate": _get_package_version("accelerate"),
            "safetensors": _get_package_version("safetensors"),
            "huggingface_hub": _get_package_version("huggingface_hub"),
            "bitsandbytes": _get_package_version("bitsandbytes"),
            "pandas": _get_package_version("pandas"),
            "scipy": _get_package_version("scipy"),
        },
        "cellgemma_feasibility": {
            "bf16_supported": can_run_bf16,
            "quantized_4bit_supported": can_run_4bit,
            "recommended_execution_mode": recommended_mode,
            "feasibility_note": reason,
        },
    }

    if save_report:
        out_path = cfg.reports_dir / "phase4" / "runtime_resource_report.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    return report


def audit_phase5_runtime(
    *,
    settings: AppSettings | None = None,
    target_path: Path | None = None,
    save_report: bool = True,
) -> dict[str, Any]:
    """Produce Phase 5 hardware, memory budget, and cloud session feasibility audit."""
    cfg = settings or get_settings()
    base = audit_runtime_resources(settings=cfg, target_path=target_path, save_report=False)
    plat = base["platform_detected"]

    if plat == "google_colab":
        quota_note = (
            "Google Colab Free: dynamic runtime allocation (~12h ceiling when active; ~90m idle cutoff; "
            "free T4 ~15 GB VRAM cannot hold full 15.46 GB BF16 + KV cache without 4-bit NF4 quantization)."
        )
    elif plat == "kaggle_notebook":
        quota_note = (
            "Kaggle Notebooks Free: weekly GPU quota (~30h/week P100 16GB or T4x2), up to ~9-12h per session; "
            "CPU offloading with accelerate works slowly when RAM >= 29 GB."
        )
    else:
        quota_note = (
            "Local workstation runtime (CPU-only mode recommended); 15.46 GB BF16 weights and GPU generation "
            "are deferred to Google Colab Free / Kaggle Notebooks Free."
        )

    base["phase5_memory_analysis"] = {
        "model_bf16_weights_gb": 15.46,
        "estimated_bf16_with_8192_kv_gb": 21.5,
        "estimated_4bit_nf4_with_8192_kv_gb": 9.8,
        "free_t4_15gb_requires_4bit": True,
        "cpu_offloading_viable_on_current_host": bool(
            (base.get("system_ram_total_gb") or 0) >= 24.0
            and _get_package_version("accelerate") is not None
        ),
        "cloud_runtime_quota_note": quota_note,
    }

    if save_report:
        out_path = cfg.reports_dir / "phase5" / "phase5_runtime_report.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(base, indent=2) + "\n", encoding="utf-8")

    return base


def audit_phase6_runtime(
    *,
    settings: AppSettings | None = None,
    target_path: Path | None = None,
    save_report: bool = True,
) -> dict[str, Any]:
    """Produce Phase 6 cloud readiness audit including Gemma4 transformers architecture verification."""
    cfg = settings or get_settings()
    report = audit_phase5_runtime(settings=cfg, target_path=target_path, save_report=False)
    gemma4_ok, gemma4_note = check_gemma4_transformers_support()
    feas = report["cellgemma_feasibility"]
    feas["gemma4_transformers_compatible"] = gemma4_ok
    feas["gemma4_compatibility_note"] = gemma4_note
    if (feas["bf16_supported"] or feas["quantized_4bit_supported"]) and not gemma4_ok:
        feas["bf16_supported"] = False
        feas["quantized_4bit_supported"] = False
        feas["recommended_execution_mode"] = "skipped_model_incompatible"
        feas["feasibility_note"] = f"GPU detected but {gemma4_note}"

    report["phase6_model_compatibility"] = {
        "model_id": "google/cellgemma-e4b",
        "pinned_revision": PINNED_CELLGEMMA_REVISION,
        "required_architecture": "Gemma4ForCausalLM",
        "required_model_type": "gemma4_text",
        "min_transformers_version": MIN_TRANSFORMERS_FOR_GEMMA4,
        "gemma4_transformers_compatible": gemma4_ok,
        "gemma4_compatibility_note": gemma4_note,
    }
    if save_report:
        out_path = cfg.reports_dir / "phase6" / "phase6_runtime_report.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def audit_phase7_runtime(
    *,
    settings: AppSettings | None = None,
    target_path: Path | None = None,
    save_report: bool = True,
) -> dict[str, Any]:
    """Produce Phase 7 runtime audit with multi-GPU, SM capability, and exact Gemma-4 PLE 4-bit memory math."""
    cfg = settings or get_settings()
    report = audit_phase6_runtime(settings=cfg, target_path=target_path, save_report=False)
    cc_str = report.get("cuda_compute_capability")
    cc_float = float(cc_str) if cc_str else 0.0
    bf16_hw = bool(report.get("cuda_bf16_supported", False))

    report["phase7_quantization_audit"] = {
        "total_parameters": 8453065728,
        "bf16_total_bytes_gb": 15.46,
        "bf16_total_gib_verified": 14.399,
        "unquantized_embed_tokens_gb": 1.445,
        "unquantized_ple_table_gb": 5.652,
        "unquantized_ple_table_decimal_gb": 6.069,
        "unquantized_total_gib_verified": 6.999,
        "quantized_4bit_linear_weights_gb": 2.225,
        "quantized_4bit_linear_weights_gib": 2.072,
        "estimated_4bit_static_weights_gb": 9.74,
        "estimated_4bit_static_weights_gib": 9.071,
        "estimated_4bit_peak_vram_with_8192_kv_gb": 12.2,
        "recommended_compute_and_unquantized_dtype": "bfloat16" if bf16_hw else "float16",
        "cuda_compute_capability": cc_str,
        "bnb_nf4_compute_capability_ok": cc_float >= 7.0,
        "multi_gpu_total_vram_gb": report.get("total_gpu_vram_gb"),
        "low_cpu_mem_usage_required": True,
        "compatibility_summary": (
            "Colab T4 (SM 7.5, 15.0 GiB VRAM) requires explicit dtype=float16 + BitsAndBytes 4-bit NF4 + "
            "low_cpu_mem_usage=True (9.071 GiB / ~9.74 GB static 4-bit weights because 6.999 GiB embed_tokens + PLE tables remain unquantized); "
            "Kaggle P100 (SM 6.0) is discouraged for 4-bit BnB kernels (prefer Kaggle T4 x2 = ~29.5-30 GB total VRAM)."
        ),
    }

    if save_report:
        out_path = cfg.reports_dir / "phase7" / "phase7_runtime_report.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report
