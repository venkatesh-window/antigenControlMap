"""Isolated tests for Phase 4 cloud infrastructure and resource-gated CellGemma modules."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
import torch

from config.settings import AppSettings
from src.cellgemma.compatibility_audit import run_compatibility_audit
from src.cellgemma.decoder_registry import VERIFIED_DECODERS, validate_decoder_name
from src.cellgemma.gene_mapping import align_expression_to_decoder_genes, rank_top_expressed_genes
from src.cellgemma.inference_engine import run_cellgemma_perturbation_suite
from src.cellgemma.input_formatter import (
    compute_mean_global_baseline,
    build_cellgemma_prompt,
    wrap_gemma4_non_conversational_turn,
)
from src.cellgemma.model_loader import ExpressionDecoder, load_cellgemma_stage1_model
from src.cellgemma.output_parser import parse_residual_deg_tokens, reconstruct_continuous_expression
from src.cellgemma.perturbation_adapter import build_perturbation_spec
from src.cellgemma.uncertainty import summarize_repeated_predictions
from src.cloud.cloud_checkpoint import CheckpointManager
from src.cloud.cloud_data_manager import CloudDataManager
from src.cloud.cloud_runtime import audit_runtime_resources, detect_cloud_platform
from src.cloud.colab_adapter import setup_colab_workspace
from src.cloud.kaggle_adapter import setup_kaggle_workspace


def _isolated_settings(tmp_path: Path) -> AppSettings:
    (tmp_path / "config").mkdir(parents=True, exist_ok=True)
    for d in ("data/raw", "data/processed", "data/registry", "docs", "reports/phase2", "reports/phase3", "reports/phase4", "models", "checkpoints"):
        (tmp_path / d).mkdir(parents=True, exist_ok=True)
    return AppSettings(
        project_root=tmp_path,
        config_path=tmp_path / "config" / "project_config.yaml",
        raw_data_dir=tmp_path / "data" / "raw",
        processed_data_dir=tmp_path / "data" / "processed",
        registry_dir=tmp_path / "data" / "registry",
        reports_dir=tmp_path / "reports",
        docs_dir=tmp_path / "docs",
        ncbi_email="synthetic@example.org",
        ncbi_tool="synthetic_phase4_test",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=tmp_path / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=tmp_path / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=tmp_path / "data" / "registry" / "dataset_summary.md",
    )


def test_cloud_platform_detection_and_runtime_audit(tmp_path: Path, monkeypatch):
    cfg = _isolated_settings(tmp_path)
    monkeypatch.setenv("COLAB_RELEASE_TAG", "release-test")
    monkeypatch.delenv("KAGGLE_KERNEL_RUN_TYPE", raising=False)
    assert detect_cloud_platform() == "google_colab"

    monkeypatch.delenv("COLAB_RELEASE_TAG", raising=False)
    monkeypatch.setenv("KAGGLE_KERNEL_RUN_TYPE", "Interactive")
    assert detect_cloud_platform() == "kaggle_notebook"

    monkeypatch.delenv("KAGGLE_KERNEL_RUN_TYPE", raising=False)
    rt = audit_runtime_resources(settings=cfg, save_report=True)
    assert (cfg.reports_dir / "phase4" / "runtime_resource_report.json").exists()
    assert isinstance(rt["cpu_count"], int)
    assert isinstance(rt["disk_free_gb"], float)
    assert "recommended_execution_mode" in rt["cellgemma_feasibility"]


def test_checkpoint_creation_recovery_and_corruption_detection(tmp_path: Path):
    ckpt = CheckpointManager(tmp_path / "ckpts", random_seed=42)
    artifact = tmp_path / "stage_output.csv"
    artifact.write_text("col\n1\n", encoding="utf-8")

    ckpt.save_stage("stage_synth", status="completed", outputs=[artifact], notes="SYNTH_FIXTURE")
    assert ckpt.is_stage_valid("stage_synth", verify_checksums=True) is True

    # Corrupt artifact -> SHA-256 verification must reject stale checkpoint
    artifact.write_text("col\n999\n", encoding="utf-8")
    assert ckpt.is_stage_valid("stage_synth", verify_checksums=True) is False


def test_cloud_data_manager_and_workspace_adapters(tmp_path: Path):
    cfg = _isolated_settings(tmp_path)
    cdm = CloudDataManager(cfg)
    res = cdm.verify_or_fetch_for_cloud(run_missing_phase2_if_needed=False)
    assert res["audit"]["all_required_present"] is False
    assert len(res["audit"]["missing_required_paths"]) >= 1

    colab_info = setup_colab_workspace(mount_drive=False, settings=cfg)
    assert Path(colab_info["checkpoints_dir"]).exists()

    kaggle_info = setup_kaggle_workspace(
        kaggle_working_dir=tmp_path / "kaggle_root",
        kaggle_input_dir=tmp_path / "empty_input",
        settings=cfg,
    )
    assert Path(kaggle_info["reports_dir"]).exists()


def test_cellgemma_decoders_prompt_and_output_reconstruction(tmp_path: Path):
    assert len(VERIFIED_DECODERS) == 13
    for spec in VERIFIED_DECODERS.values():
        assert spec.is_b_all_matched is False
    with pytest.raises(ValueError, match="Unsupported CellGemma decoder"):
        validate_decoder_name("b_all_nonexistent")

    cfg = _isolated_settings(tmp_path)
    audit = run_compatibility_audit(settings=cfg, query_live_hf=False, save_report=True)
    assert audit["b_all_decoder_available"] is False
    assert (cfg.reports_dir / "phase4" / "cellgemma_compatibility_audit.json").exists()

    genes = ["CD19", "PAX5", "CD22", "SYNTH_X"]
    vec, stats = align_expression_to_decoder_genes({"cd19": 7.5, "PAX5": 5.2, "IGNORED": 2.0}, genes)
    assert stats["matched_gene_count"] == 2
    assert rank_top_expressed_genes(vec, genes, top_k=10).startswith("CD19 PAX5")

    mean_base = compute_mean_global_baseline(vec, genes, {"CD19": 0.4, "PAX5": -10.0})
    assert mean_base[1] == pytest.approx(0.0)  # non-negativity clamped

    # Supported vs unsupported perturbation specs
    assert build_perturbation_spec(perturbation_type="small_molecule", target_or_name="SYNTH_DRUG", smiles="")["supported"] is False
    assert build_perturbation_spec(perturbation_type="small_molecule", target_or_name="SYNTH_DRUG", smiles="CCO")["supported"] is True
    assert build_perturbation_spec(perturbation_type="crispr_kd", target_or_name="ZNF143", kg_sentences={})["supported"] is False
    assert build_perturbation_spec(perturbation_type="unknown_op", target_or_name="X")["supported"] is False

    prompt = build_cellgemma_prompt(
        perturbation_text="Drug name: SYNTH_DRUG\nDrug SMILES: CCO\nConcentration: 0.5 uM",
        genes=genes,
        ctrl_expr=vec,
        baseline_expr=mean_base,
    )
    wrapped = wrap_gemma4_non_conversational_turn(prompt)
    assert wrapped.startswith("<bos><|turn>user\n") and wrapped.endswith("<|turn>model\n")

    # Stage 2 ExpressionDecoder + residual parser + uncertainty summary
    decoder = ExpressionDecoder(input_dim=12, hidden_dims=[32, 32, 32]).eval()
    up, down = parse_residual_deg_tokens("+CD19 -PAX5 +UNKNOWN", {g: i for i, g in enumerate(genes)})
    assert up == ["CD19"] and down == ["PAX5"]
    pred_expr, pred_lfc, counts = reconstruct_continuous_expression(
        generated_text="+CD19 -PAX5",
        genes=genes,
        ctrl_expr=vec,
        baseline_expr=mean_base,
        decoder=decoder,
    )
    assert counts == {"n_up": 1, "n_down": 1}
    assert np.all(pred_expr >= 0.0)
    assert pred_lfc.shape == (len(genes),)

    unc = summarize_repeated_predictions(
        [np.array([1.2, -0.5, 0.2, 0.0]), np.array([1.0, -0.7, -0.1, 0.0])],
        genes,
        ["CD19", "PAX5", "MISSING_GENE"],
    )
    assert unc["CD19"]["sign_agreement_fraction"] == pytest.approx(1.0)
    assert unc["MISSING_GENE"]["in_decoder_vocab"] is False


def test_cellgemma_never_auto_downloads_and_graceful_skip(tmp_path: Path):
    cfg = _isolated_settings(tmp_path)
    with pytest.raises(PermissionError, match="allow_download=False"):
        load_cellgemma_stage1_model(settings=cfg, allow_download=False)

    res = run_cellgemma_perturbation_suite(
        settings=cfg,
        execute_model=False,
        allow_model_download=False,
        query_live_hf=False,
    )
    assert res["cellgemma_inference_executed"] is False
    assert res["weights_downloaded"] is False
    assert Path(res["predictions_csv"]).exists()
    assert Path(res["comparison_csv"]).exists()


def test_cellgemma_handles_cuda_oom_cleanly(tmp_path: Path, monkeypatch):
    cfg = _isolated_settings(tmp_path)

    # Mock feasibility, model, tokenizer, and decoder to test exact RuntimeError OOM branch
    monkeypatch.setattr(
        "src.cellgemma.inference_engine.run_compatibility_audit",
        lambda **kw: {
            "b_all_decoder_available": False,
            "hardware_report": {"cellgemma_feasibility": {"bf16_supported": False, "quantized_4bit_supported": True, "recommended_execution_mode": "gpu_4bit_quantized", "feasibility_note": "mocked"}},
        },
    )

    class _MockInputs(dict):
        def to(self, device):
            return self

    class _MockTok:
        pad_token_id = 0
        eos_token_id = 1

        def encode(self, txt, add_special_tokens=False):
            return [2]

        def convert_tokens_to_ids(self, tok):
            return 2

        def __call__(self, txt, return_tensors="pt", add_special_tokens=False):
            return _MockInputs({"input_ids": torch.tensor([[1, 2]])})

    class _OOMModel:
        device = torch.device("cpu")

        def generate(self, **kw):
            raise RuntimeError("CUDA out of memory in synthetic test")

    class _Bundle:
        genes = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]
        mean_deltas = {g: 0.1 for g in genes}
        decoder = ExpressionDecoder(12, [32])

    monkeypatch.setattr(
        "src.cellgemma.inference_engine.load_cellgemma_stage1_model",
        lambda **kw: (_OOMModel(), _MockTok(), {"model_id": "synthetic", "precision": "4bit"}),
    )
    monkeypatch.setattr(
        "src.cellgemma.inference_engine.load_expression_decoder",
        lambda *a, **kw: _Bundle(),
    )
    monkeypatch.setattr(
        "src.cellgemma.inference_engine.load_or_fetch_kg_sentences",
        lambda *a, **kw: {"ZNF143": "SYNTH_KG_ZNF143", "NUDT21": "SYNTH_KG_NUDT21", "PAX5": "SYNTH_KG_PAX5", "SRSF3": "SYNTH_KG_SRSF3", "SPPL3": "SYNTH_KG_SPPL3"},
    )

    res = run_cellgemma_perturbation_suite(
        settings=cfg,
        execute_model=True,
        allow_model_download=True,
        query_live_hf=False,
    )
    assert res["cellgemma_inference_executed"] is False
    import pandas as pd

    df = pd.read_csv(res["predictions_csv"])
    assert (df["execution_status"] == "failed_oom_or_runtime").any()
