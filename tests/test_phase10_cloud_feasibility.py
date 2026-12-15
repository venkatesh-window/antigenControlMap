"""Automated unit, contract, notebook, ingestion, and Streamlit UI tests for Phase 10."""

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
from src.cellgemma.target_visibility import select_best_official_top1k_baseline
import src.cellgemma.upstream_audit as ua_mod
from src.cellgemma.upstream_audit import VERIFIED_SAFETENSORS_BREAKDOWN, run_phase10_preflight
import src.cloud.cloud_runtime as cr_mod
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION
from src.cloud.cloud_storage import resolve_cloud_storage_paths
from src.pillars.phase10_execution import (
    evaluate_phase10_feasibility_decision,
    run_phase10_pipeline,
    validate_and_ingest_phase10_cloud_results,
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
    return replace(cfg, reports_dir=rep, processed_data_dir=tmp_path / "missing_processed")


def test_cloud_storage_kaggle_tmp_fallback_and_portable_gse153670_baseline(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cfg = get_settings()
    orig_exists = Path.exists

    def _mock_exists(self: Path) -> bool:
        s = str(self).replace("\\", "/")
        if s == "/kaggle/tmp":
            return False
        if s == "/tmp":
            return True
        return orig_exists(self)

    created: list[str] = []
    monkeypatch.setattr(Path, "exists", _mock_exists)
    monkeypatch.setattr(Path, "mkdir", lambda self, parents=False, exist_ok=False: created.append(str(self).replace("\\", "/")))

    kaggle = resolve_cloud_storage_paths(platform_name="kaggle_notebook", settings=cfg)
    assert str(kaggle.models_dir).replace("\\", "/") == "/tmp/hf_models_cache"
    assert "/kaggle/working" not in str(kaggle.models_dir).replace("\\", "/")

    # Restore monkeypatch for baseline check without processed parquet
    monkeypatch.undo()
    iso_cfg = _isolated_settings(tmp_path)
    expr_dict, bname, meta = select_best_official_top1k_baseline(iso_cfg)
    assert "GSE153670_PreCART19_BM_RAW" in bname
    assert len(expr_dict) > 15000
    assert expr_dict.get("CD19", 0.0) > 100.0
    assert meta["input_is_log2"] is False


def test_preflight_verdicts_local_t4_and_pascal_p100(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    iso_cfg = _isolated_settings(tmp_path)

    # 1. Local CPU preflight blocks weight download cleanly
    pre_local = run_phase10_preflight(
        settings=iso_cfg,
        query_live_hf=False,
        test_bnb_kernel=False,
        save_outputs=False,
    )
    pf0 = pre_local["preflight"]
    assert pf0["weights_downloaded"] is False
    assert pf0["preflight_feasible"] is False
    assert pf0["feasibility_verdict"] == "BLOCKED_LOCAL_CPU_NO_GPU"
    assert pre_local["upstream"]["safetensors_memory_breakdown"]["total_bytes"] == VERIFIED_SAFETENSORS_BREAKDOWN["total_bytes"]

    # 2. Mocked GPU environments (Colab T4 SM 7.5 vs Pascal P100 SM 6.0)
    @dataclass
    class _Props:
        name: str
        total_memory: int

    class _Cuda:
        def __init__(self, cap: tuple[int, int], mem_gb: float, name: str) -> None:
            self._cap, self._mem, self._name = cap, int(mem_gb * (1024**3)), name

        def is_available(self) -> bool:
            return True

        def device_count(self) -> int:
            return 1

        def get_device_name(self, i: int) -> str:
            return self._name

        def get_device_capability(self, i: int) -> tuple[int, int]:
            return self._cap

        def get_device_properties(self, i: int) -> _Props:
            return _Props(self._name, self._mem)

        def is_bf16_supported(self, including_emulation: bool = True) -> bool:
            return bool(including_emulation)

    pkgs = {"torch": "2.6.0", "transformers": "5.27.1", "bitsandbytes": "0.51.0", "accelerate": "1.16.0", "safetensors": "0.8.0", "huggingface_hub": "2.7.0", "pandas": "3.0.5", "scipy": "1.18.1"}
    monkeypatch.setattr(cr_mod, "_get_package_version", lambda k: pkgs.get(k))
    monkeypatch.setitem(sys.modules, "transformers", SimpleNamespace(__version__="5.27.1", Gemma4ForCausalLM=object))
    monkeypatch.setitem(sys.modules, "bitsandbytes", SimpleNamespace(__version__="0.51.0"))
    monkeypatch.setattr(ua_mod, "_run_tiny_bnb_nf4_sanity_check", lambda: (True, "Mocked tiny NF4 pass"))

    # T4 SM 7.5 (feasible)
    monkeypatch.setitem(sys.modules, "torch", SimpleNamespace(__version__="2.6.0", cuda=_Cuda((7, 5), 15.0, "Tesla T4")))
    pre_t4 = run_phase10_preflight(settings=iso_cfg, query_live_hf=False, test_bnb_kernel=True, save_outputs=False)
    assert pre_t4["preflight"]["preflight_feasible"] is True
    assert pre_t4["preflight"]["feasibility_verdict"] == "READY_SINGLE_T4_4BIT_NF4_FP16"
    assert pre_t4["preflight"]["native_bf16"] is False

    # Pascal P100 SM 6.0 (blocked cleanly)
    monkeypatch.setitem(sys.modules, "torch", SimpleNamespace(__version__="2.6.0", cuda=_Cuda((6, 0), 16.0, "Tesla P100-PCIE")))
    pre_p100 = run_phase10_preflight(settings=iso_cfg, query_live_hf=False, test_bnb_kernel=True, save_outputs=False)
    assert pre_p100["preflight"]["preflight_feasible"] is False
    assert pre_p100["preflight"]["feasibility_verdict"] == "BLOCKED_UNSUPPORTED_PASCAL_SM60"


def test_model_loader_failure_logging_and_repeat_retry_block(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    iso_cfg = _isolated_settings(tmp_path)
    err_log = tmp_path / "err_log.json"

    fake_hw = {
        "gpu_name": "Tesla T4",
        "gpu_vram_gb": 15.0,
        "total_gpu_vram_gb": 15.0,
        "gpu_count": 1,
        "cuda_compute_capability": "7.5",
        "cuda_bf16_supported": False,
        "system_ram_total_gb": 12.7,
        "packages": {"transformers": "5.27.1", "torch": "2.6.0"},
        "cellgemma_feasibility": {"bf16_supported": False, "quantized_4bit_supported": True, "feasibility_note": "ok"},
    }
    monkeypatch.setattr(ml_mod, "audit_runtime_resources", lambda **kw: fake_hw)
    monkeypatch.setattr(ml_mod, "check_gemma4_transformers_support", lambda: (True, "ok"))

    class _BoomTokenizer:
        @staticmethod
        def from_pretrained(*a, **kw):
            raise RuntimeError("Simulated CUDA OOM during weight shard placement")

    monkeypatch.setitem(
        sys.modules,
        "transformers",
        SimpleNamespace(AutoTokenizer=_BoomTokenizer, AutoModelForCausalLM=object, BitsAndBytesConfig=lambda **kw: kw),
    )

    with pytest.raises(RuntimeError, match="Simulated CUDA OOM"):
        ml_mod.load_cellgemma_stage1_model(
            settings=iso_cfg,
            allow_download=True,
            models_cache_dir=tmp_path / "models",
            error_log_path=err_log,
            prevent_repeat_failure_retry=True,
        )
    assert err_log.exists()
    logged = json.loads(err_log.read_text(encoding="utf-8"))
    assert logged["error_type"] == "RuntimeError"
    assert "Simulated CUDA OOM" in logged["traceback"]

    # Subsequent identical retry must refuse before touching download/tokenizer again
    with pytest.raises(RuntimeError, match="Skipping duplicate load after identical recorded failure"):
        ml_mod.load_cellgemma_stage1_model(
            settings=iso_cfg,
            allow_download=True,
            models_cache_dir=tmp_path / "models",
            error_log_path=err_log,
            prevent_repeat_failure_retry=True,
        )


def test_ingestion_validation_rejects_malformed_and_separates_outcomes(tmp_path: Path) -> None:
    iso_cfg = _isolated_settings(tmp_path)

    # 1. Reject wrong revision on executed rows
    bad_rev = pd.DataFrame([
        {
            "perturbation_id": "CRISPR_KD_ZNF143_jurkat",
            "target_antigen": "CD19",
            "execution_status": "executed",
            "prediction_mode": "residual_plus_mean_global",
            "predicted_expression": 1.2,
            "predicted_log2_fc": 0.4,
            "model_revision": "deadbeef00000000",
            "decoder": "jurkat",
        }
    ])
    bad_p = tmp_path / "bad_rev.csv"
    bad_rev.to_csv(bad_p, index=False)
    with pytest.raises(ValueError, match="revision mismatch"):
        validate_and_ingest_phase10_cloud_results(bad_p, settings=iso_cfg)

    # 2. Reject unknown perturbation_id & non-finite value
    bad_pid = bad_rev.copy()
    bad_pid["model_revision"] = PINNED_CELLGEMMA_REVISION
    bad_pid["perturbation_id"] = "FAKE_PERT_X"
    bad_pid.to_csv(tmp_path / "bad_pid.csv", index=False)
    with pytest.raises(ValueError, match="fabricated"):
        validate_and_ingest_phase10_cloud_results(tmp_path / "bad_pid.csv", settings=iso_cfg)

    bad_nan = bad_rev.copy()
    bad_nan["model_revision"] = PINNED_CELLGEMMA_REVISION
    bad_nan["predicted_log2_fc"] = float("nan")
    bad_nan.to_csv(tmp_path / "bad_nan.csv", index=False)
    with pytest.raises(ValueError, match="non-finite"):
        validate_and_ingest_phase10_cloud_results(tmp_path / "bad_nan.csv", settings=iso_cfg)

    # 3. Valid ZIP ingestion + Outcome B (fallback only -> inadequate) vs Outcome A (CD19 residual)
    fb_rows = []
    for ag in ("CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"):
        fb_rows.append(
            {
                "perturbation_id": "DRUG_Panobinostat_tahoe",
                "experiment_stage": "pilot",
                "perturbation_target": "Panobinostat",
                "target_antigen": ag,
                "execution_status": "executed",
                "prediction_mode": "mean_global_fallback",
                "stage1_emitted_in_target": False,
                "stage1_parsed_deg_count": 5,
                "predicted_expression": 1.1,
                "predicted_log2_fc": 0.05,
                "gpu_vram_peak_gb": 11.4,
                "cd19_in_source_prompt": True,
                "model_revision": PINNED_CELLGEMMA_REVISION,
                "decoder": "tahoe",
            }
        )
    # Duplicate row to check deduplication
    fb_rows.append(dict(fb_rows[0]))
    zip_p = tmp_path / "cloud_fb_bundle.zip"
    fb_csv = tmp_path / "phase10_cellgemma_predictions.csv"
    pd.DataFrame(fb_rows).to_csv(fb_csv, index=False)
    with zipfile.ZipFile(zip_p, "w") as zf:
        zf.write(fb_csv, arcname="phase10_cellgemma_predictions.csv")

    ing = validate_and_ingest_phase10_cloud_results(zip_p, settings=iso_cfg)
    assert ing["dedup_removed_count"] == 1
    assert len(ing["cleaned_df"]) == 6
    assert (ing["cleaned_df"]["prediction_category"] == "mean_global_fallback_only").all()

    dec_b = evaluate_phase10_feasibility_decision(
        preflight={"preflight_feasible": True, "feasibility_verdict": "READY_SINGLE_T4_4BIT_NF4_FP16"},
        load_info={"precision": "4bit_nf4_fp16"},
        model_loaded=True,
        pred_df=ing["cleaned_df"],
        pilot_gate={"passed": False},
        validation_df=pd.DataFrame(),
        error_log=None,
    )
    assert dec_b["outcome_code"] == "OUTCOME_B_MODEL_LOADED_RESIDUALS_INADEQUATE"
    assert dec_b["cd19_genuine_residual_perturbations"] == 0

    # Verify Outcome A when CD19 has a genuine residual prediction
    res_df = ing["cleaned_df"].copy()
    res_df.loc[res_df["target_antigen"] == "CD19", "prediction_category"] = "genuine_stage1_residual_prediction"
    dec_a = evaluate_phase10_feasibility_decision(
        preflight={"preflight_feasible": True, "feasibility_verdict": "READY_SINGLE_T4_4BIT_NF4_FP16"},
        load_info={"precision": "4bit_nf4_fp16"},
        model_loaded=True,
        pred_df=res_df,
        pilot_gate={"passed": True},
        validation_df=pd.DataFrame(),
        error_log=None,
    )
    assert dec_a["outcome_code"] == "OUTCOME_A_CELLGEMMA_EXECUTED_WITH_TARGET_RESIDUALS"
    assert dec_a["cd19_genuine_residual_perturbations"] == 1

    # End-to-end offline run inside isolated tmp_path must never modify reports/phase9 and yield Outcome C
    pipe_c = run_phase10_pipeline(
        settings=iso_cfg,
        execute_model=False,
        query_live_hf=False,
        test_bnb_kernel=False,
        create_zip=False,
    )
    assert pipe_c["feasibility_decision"]["outcome_code"] == "OUTCOME_C_CLOUD_HARDWARE_OR_EXECUTION_DEFERRED"
    assert not (iso_cfg.reports_dir / "phase9").exists()


def test_phase10_deliverables_notebooks_zero_emoji_and_streamlit_page() -> None:
    from streamlit.testing.v1 import AppTest

    cfg = get_settings()
    p10_dir = cfg.reports_dir / "phase10"
    required = [
        "phase10_manifest.json",
        "phase10_upstream_requirements.json",
        "phase10_preflight_report.json",
        "phase10_feasibility_decision.json",
        "phase10_runtime_report.json",
        "phase10_model_loading_report.json",
        "phase10_error_log.json",
        "phase10_pilot_gate.json",
        "phase10_cellgemma_predictions.csv",
        "phase10_stage1_emission_summary.csv",
        "phase10_prediction_validation.csv",
        "phase10_six_antigen_tradeoffs.csv",
        "phase10_antigen_evidence_matrix.csv",
        "phase10_six_pillar_comparison.csv",
        "phase10_checkpoint_manifest.json",
        "phase10_summary.md",
        "figures/phase10_feasibility_and_pipeline_summary.png",
    ]
    for rel in required:
        assert (p10_dir / rel).exists(), f"Missing Phase 10 deliverable: {rel}"

    man = json.loads((p10_dir / "phase10_manifest.json").read_text(encoding="utf-8"))
    assert man["model_revision"] == PINNED_CELLGEMMA_REVISION
    assert man["feasibility_decision"]["outcome_code"] == "OUTCOME_C_CLOUD_HARDWARE_OR_EXECUTION_DEFERRED"
    assert man["status_classification"]["wet_lab_surface_restoration_and_cart_killing"] == "not_executed"

    # Verify notebooks syntax, zero emojis & key symbols
    for nb_name in ("phase10_preflight.ipynb", "phase10_cloud_execution.ipynb"):
        nb_p = cfg.project_root / "notebooks" / nb_name
        raw = nb_p.read_text(encoding="utf-8")
        assert not EMOJI_PATTERN.search(raw), f"Emoji detected in {nb_name}"
        nb = json.loads(raw)
        for c in nb["cells"]:
            if c.get("cell_type") == "code":
                src = "".join(c.get("source", []))
                ast.parse("\n".join(ln for ln in src.splitlines() if not ln.strip().startswith("!")))

    for p in (
        cfg.project_root / "config" / "phase10_config.yaml",
        cfg.project_root / "src" / "cellgemma" / "upstream_audit.py",
        cfg.project_root / "src" / "pillars" / "phase10_execution.py",
        cfg.project_root / "src" / "visualization" / "phase10_views.py",
        cfg.project_root / "dashboard" / "pages" / "phase10_feasibility_page.py",
        cfg.project_root / "docs" / "phase10_research_report.md",
    ):
        assert not EMOJI_PATTERN.search(p.read_text(encoding="utf-8")), f"Emoji found in {p}"

    at = AppTest.from_file(str(cfg.project_root / "dashboard" / "pages" / "phase10_feasibility_page.py"), default_timeout=20)
    at.run()
    assert not at.exception, f"AppTest exception in phase10_feasibility_page.py: {at.exception}"
