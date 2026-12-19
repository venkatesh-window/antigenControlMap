"""Automated unit, telemetry, five-outcome decision, notebook, and Streamlit tests for Phase 12."""

from __future__ import annotations

import ast
from dataclasses import dataclass, replace
import json
from pathlib import Path
import re
import shutil
import sys
from types import SimpleNamespace
import zipfile

import pandas as pd
import pytest

from config.settings import AppSettings, get_settings
import src.cellgemma.model_loader as ml_mod
import src.cloud.cloud_runtime as cr_mod
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION, audit_runtime_resources
from src.pillars.phase12_execution import (
    PHASE12_OUTCOMES,
    audit_previous_phases_and_phase11_presence,
    evaluate_phase12_decision,
    run_phase12_pipeline,
    validate_phase12_predictions,
)

EMOJI_PATTERN = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")


def _isolated_settings(tmp_path: Path) -> AppSettings:
    cfg = get_settings()
    rep = tmp_path / "reports"
    (rep / "phase7").mkdir(parents=True, exist_ok=True)
    (rep / "phase8").mkdir(parents=True, exist_ok=True)
    for rel in (
        Path("phase7") / "phase7_sample_level_ball_validation.csv",
        Path("phase7") / "phase7_antigen_evidence.csv",
        Path("phase8") / "phase8_secondary_antigen_tradeoffs.csv",
        Path("phase8") / "phase8_rna_protein_surface_concordance.csv",
        Path("phase8") / "phase8_six_pillar_comparison.csv",
    ):
        src_p = cfg.reports_dir / rel
        if src_p.exists():
            shutil.copy2(src_p, rep / rel)
    return replace(cfg, reports_dir=rep)


def test_audit_previous_phases_reports_factual_phase11_status() -> None:
    audit = audit_previous_phases_and_phase11_presence()
    assert audit["phase10_modules_verified"]["upstream_audit_py"] is True
    assert audit["phase10_modules_verified"]["preflight_notebook"] is True
    assert audit["phase10_modules_verified"]["portable_gse153670_baseline"] is True
    assert audit["phase11_status"]["phase11_implemented"] is False
    assert audit["phase11_status"]["phase11_files_found"] == []


def test_free_vram_telemetry_and_split_download_vs_load_timing(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    @dataclass
    class _Props:
        name: str
        total_memory: int

    class _CudaMem:
        def __init__(self) -> None:
            self.model_loaded = False

        def is_available(self) -> bool:
            return True

        def device_count(self) -> int:
            return 1

        def get_device_name(self, idx: int) -> str:
            return "Tesla T4"

        def get_device_capability(self, idx: int) -> tuple[int, int]:
            return (7, 5)

        def get_device_properties(self, idx: int) -> _Props:
            return _Props("Tesla T4", int(15.0 * (1024**3)))

        def mem_get_info(self, idx: int) -> tuple[int, int]:
            free_gb = 5.4 if self.model_loaded else 14.5
            return int(free_gb * (1024**3)), int(15.0 * (1024**3))

        def memory_allocated(self, idx: int) -> int:
            return int(9.07 * (1024**3)) if self.model_loaded else 0

        def memory_reserved(self, idx: int) -> int:
            return int(9.35 * (1024**3)) if self.model_loaded else 0

        def is_bf16_supported(self, including_emulation: bool = True) -> bool:
            return bool(including_emulation)

        def empty_cache(self) -> None:
            return None

    fake_cuda = _CudaMem()
    pkgs = {"torch": "2.6.0", "transformers": "5.27.1", "bitsandbytes": "0.51.0", "accelerate": "1.16.0", "safetensors": "0.8.0", "huggingface_hub": "2.7.0", "pandas": "3.0.5", "scipy": "1.18.1"}
    monkeypatch.setattr(cr_mod, "_get_package_version", lambda k: pkgs.get(k))
    fake_torch = SimpleNamespace(__version__="2.6.0", cuda=fake_cuda, float16="float16", bfloat16="bfloat16")
    monkeypatch.setitem(sys.modules, "torch", fake_torch)
    monkeypatch.setattr(ml_mod, "torch", fake_torch, raising=False)

    class _FakeModel:
        def eval(self):
            return self

    def _fake_load(*a, **kw):
        fake_cuda.model_loaded = True
        return _FakeModel()

    fake_tf = SimpleNamespace(
        __version__="5.27.1",
        Gemma4ForCausalLM=object,
        AutoTokenizer=SimpleNamespace(from_pretrained=lambda *a, **kw: object()),
        AutoModelForCausalLM=SimpleNamespace(from_pretrained=_fake_load),
        BitsAndBytesConfig=lambda **kw: kw,
    )
    monkeypatch.setitem(sys.modules, "transformers", fake_tf)
    monkeypatch.setitem(sys.modules, "bitsandbytes", SimpleNamespace(__version__="0.51.0"))
    monkeypatch.setattr(
        ml_mod,
        "download_cellgemma_snapshot_to_ephemeral_cache",
        lambda **kw: {"snapshot_dir": str(tmp_path / "snap"), "download_duration_seconds": 1.25},
    )

    rt = audit_runtime_resources(save_report=False)
    assert rt["free_gpu_vram_gb"] == pytest.approx(14.5, abs=0.05)

    # Bare _FakeModel stub tests VRAM/timing telemetry only (no transformer layers or tokenizer logits).
    _, _, info = ml_mod.load_cellgemma_stage1_model(
        settings=_isolated_settings(tmp_path),
        allow_download=True,
        models_cache_dir=tmp_path / "models",
        explicit_snapshot_download=True,
        apply_t4_fp32_workaround=False,
        verify_finite_logits=False,
    )
    assert info["download_duration_seconds"] == pytest.approx(1.25)
    assert info["model_load_duration_seconds"] >= 0.0
    assert info["pre_load_free_vram_gb"] == pytest.approx(14.5, abs=0.05)
    assert info["post_load_free_vram_gb"] == pytest.approx(5.4, abs=0.05)
    assert info["vram_consumed_gb"] == pytest.approx(9.1, abs=0.05)


def test_phase12_five_outcomes_and_validation_rules(tmp_path: Path) -> None:
    assert len(PHASE12_OUTCOMES) == 5

    # Outcome C: no CUDA
    d_c = evaluate_phase12_decision(
        preflight={"preflight_feasible": False, "feasibility_verdict": "BLOCKED_LOCAL_CPU_NO_GPU", "hardware_report": {"cuda_available": False}},
        load_info={},
        model_loaded=False,
        pred_df=pd.DataFrame(),
        pilot_gate={"passed": False},
        error_log=None,
    )
    assert d_c["outcome_code"] == "OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE"

    # Outcome D: CUDA present but Pascal SM 6.0 / Gemma4 incompatible
    d_d = evaluate_phase12_decision(
        preflight={"preflight_feasible": False, "feasibility_verdict": "BLOCKED_UNSUPPORTED_PASCAL_SM60", "gpu_model": "Tesla P100", "hardware_report": {"cuda_available": True}},
        load_info={},
        model_loaded=False,
        pred_df=pd.DataFrame(),
        pilot_gate={"passed": False},
        error_log={"error_type": "RuntimeError", "error_message": "SM 6.0 unsupported"},
    )
    assert d_d["outcome_code"] == "OUTCOME_D_MODEL_OR_ADAPTER_INCOMPATIBLE"

    # Outcome E: model loaded, Pilot B failed runtime
    pilot_fail_df = pd.DataFrame([
        {"perturbation_id": "CRISPR_KD_ZNF143_jurkat", "experiment_stage": "pilot", "target_antigen": "CD19", "execution_status": "executed", "prediction_category": "genuine_stage1_residual_prediction"},
        {"perturbation_id": "DRUG_Panobinostat_tahoe", "experiment_stage": "pilot", "target_antigen": "CD19", "execution_status": "failed_runtime", "prediction_category": "failed_inference"},
    ])
    d_e = evaluate_phase12_decision(
        preflight={"preflight_feasible": True, "feasibility_verdict": "READY_SINGLE_T4_4BIT_NF4_FP16", "hardware_report": {"cuda_available": True}},
        load_info={"precision": "4bit_nf4_fp16"},
        model_loaded=True,
        pred_df=pilot_fail_df,
        pilot_gate={"passed": False, "reason": "Pilot B crashed"},
        error_log={"error_type": "OutOfMemoryError", "error_message": "CUDA out of memory"},
    )
    assert d_e["outcome_code"] == "OUTCOME_E_PILOT_EXECUTION_FAILED"

    # Outcome B: model loaded + both pilots ran cleanly, but fallback ONLY (no genuine CD19 residual)
    fb_df = pd.DataFrame([
        {
            "perturbation_id": pid,
            "experiment_stage": "pilot",
            "target_antigen": "CD19",
            "execution_status": "executed",
            "prediction_mode": "mean_global_fallback",
            "prediction_category": "mean_global_fallback_only",
            "predicted_expression": 1.1,
            "predicted_log2_fc": 0.05,
            "model_revision": PINNED_CELLGEMMA_REVISION,
            "decoder": dec,
        }
        for pid, dec in (("CRISPR_KD_ZNF143_jurkat", "jurkat"), ("DRUG_Panobinostat_tahoe", "tahoe"))
    ])
    d_b = evaluate_phase12_decision(
        preflight={"preflight_feasible": True, "feasibility_verdict": "READY_SINGLE_T4_4BIT_NF4_FP16", "hardware_report": {"cuda_available": True}},
        load_info={"precision": "4bit_nf4_fp16"},
        model_loaded=True,
        pred_df=fb_df,
        pilot_gate={"passed": True},
        error_log=None,
    )
    assert d_b["outcome_code"] == "OUTCOME_B_MODEL_LOADED_BUT_NO_GENUINE_TARGET_RESIDUAL"

    # Outcome A: genuine Stage 1 residual emitted on CD19 and pilot passed
    gen_df = fb_df.copy()
    gen_df["prediction_category"] = "genuine_stage1_residual_prediction"
    gen_df["prediction_mode"] = "residual_plus_mean_global"
    d_a = evaluate_phase12_decision(
        preflight={"preflight_feasible": True, "feasibility_verdict": "READY_SINGLE_T4_4BIT_NF4_FP16", "hardware_report": {"cuda_available": True}},
        load_info={"precision": "4bit_nf4_fp16"},
        model_loaded=True,
        pred_df=gen_df,
        pilot_gate={"passed": True},
        error_log=None,
    )
    assert d_a["outcome_code"] == "OUTCOME_A_GENUINE_CELLGEMMA_INFERENCE_COMPLETED"

    # Validation checks explicitly enforce out-of-context & non-surface-restoration rules
    iso_cfg = _isolated_settings(tmp_path)
    p7_sample = pd.read_csv(iso_cfg.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv")
    v_res = validate_phase12_predictions(
        pred_df=gen_df,
        sample_level_ball_df=p7_sample,
        settings=iso_cfg,
        p12_dir=tmp_path / "p12_val",
    )
    assert v_res["checks"]["b_all_context_compatibility"] is False
    assert v_res["checks"]["surface_restoration_claim_allowed"] is False
    assert not bool(v_res["validation_df"]["independent_validation_claim_allowed"].any())

    # End-to-end offline execution inside isolated tmp_path must never download weights
    iso_res = run_phase12_pipeline(
        settings=iso_cfg,
        execute_model=False,
        query_live_hf=False,
        test_bnb_kernel=False,
        create_zip=True,
    )
    assert iso_res["decision"]["outcome_code"] == "OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE"
    assert Path(iso_res["zip_path"]).exists()


def test_phase12_exports_notebooks_zero_emoji_and_streamlit_page() -> None:
    from streamlit.testing.v1 import AppTest

    cfg = get_settings()
    p12_dir = cfg.reports_dir / "phase12"
    required = [
        "phase12_cloud_execution_report.md",
        "phase12_execution_status.json",
        "phase12_predictions.csv",
        "phase12_validation_report.md",
        "phase12_hardware_report.json",
        "phase12_reports_bundle.zip",
        "figures/phase12_recovery_and_decision.png",
    ]
    for rel in required:
        assert (p12_dir / rel).exists(), f"Missing Section 8 deliverable: {rel}"

    with zipfile.ZipFile(p12_dir / "phase12_reports_bundle.zip", "r") as zf:
        znames = zf.namelist()
        assert "phase12_predictions.csv" in znames
        assert "phase12_execution_status.json" in znames

    for nb_name in ("phase12_preflight.ipynb", "phase12_cloud_execution.ipynb"):
        nb_p = cfg.project_root / "notebooks" / nb_name
        raw = nb_p.read_text(encoding="utf-8")
        assert not EMOJI_PATTERN.search(raw), f"Emoji detected in {nb_name}"
        nb = json.loads(raw)
        for c in nb["cells"]:
            if c.get("cell_type") == "code":
                src = "".join(c.get("source", []))
                ast.parse("\n".join(ln for ln in src.splitlines() if not ln.strip().startswith("!")))

    for p in (
        cfg.project_root / "config" / "phase12_config.yaml",
        cfg.project_root / "src" / "pillars" / "phase12_execution.py",
        cfg.project_root / "src" / "visualization" / "phase12_views.py",
        cfg.project_root / "dashboard" / "pages" / "phase12_cloud_execution_page.py",
        cfg.project_root / "docs" / "phase12_research_report.md",
    ):
        assert not EMOJI_PATTERN.search(p.read_text(encoding="utf-8")), f"Emoji found in {p}"

    at = AppTest.from_file(str(cfg.project_root / "dashboard" / "pages" / "phase12_cloud_execution_page.py"), default_timeout=20)
    at.run()
    assert not at.exception, f"AppTest exception in phase12_cloud_execution_page.py: {at.exception}"
