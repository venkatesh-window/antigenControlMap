"""Isolated unit & notebook tests for Phase 5 Cloud & CellGemma inference readiness."""

from __future__ import annotations

import ast
import json
from pathlib import Path

import numpy as np
import pytest

from config.settings import PROJECT_ROOT, AppSettings
from src.cellgemma.decoder_registry import VERIFIED_DECODERS, build_phase5_decoder_compatibility
from src.cellgemma.inference_engine import (
    PHASE5_VALID_STATUSES,
    build_phase5_perturbation_tasks,
    run_phase5_cellgemma_inference,
)
from src.cellgemma.output_parser import validate_stage1_stage2_outputs
from src.cloud.cloud_checkpoint import CheckpointManager
from src.cloud.cloud_runtime import audit_phase5_runtime


def _isolated_p5_settings(tmp_path: Path) -> AppSettings:
    for d in (
        "config",
        "docs",
        "data/raw/reference/cellgemma/decoders",
        "data/raw/reference/drug_apis",
        "data/processed",
        "data/registry",
        "reports/phase4",
        "reports/phase5/figures",
        "models",
        "checkpoints",
    ):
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
        ncbi_tool="synthetic_p5",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=tmp_path / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=tmp_path / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=tmp_path / "data" / "registry" / "dataset_summary.md",
    )


def test_phase5_runtime_and_stage12_validation(tmp_path: Path):
    cfg = _isolated_p5_settings(tmp_path)
    rt = audit_phase5_runtime(settings=cfg, save_report=True)
    assert (cfg.reports_dir / "phase5" / "phase5_runtime_report.json").exists()
    assert "phase5_memory_analysis" in rt
    assert rt["phase5_memory_analysis"]["model_bf16_weights_gb"] == pytest.approx(15.46)

    genes = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]
    ok = validate_stage1_stage2_outputs(
        predicted_expr=np.ones(len(genes), dtype=np.float32),
        predicted_lfc=np.zeros(len(genes), dtype=np.float32),
        genes=genes,
        decoder_input_dim=12,
    )
    assert ok["valid"] is True and ok["all_finite"] is True

    # Non-finite prediction must raise cleanly rather than silently coercing NaN -> 0
    bad = np.array([1.0, np.nan, 1.0, 1.0, 1.0, 1.0], dtype=np.float32)
    with pytest.raises(ValueError, match="Non-finite"):
        validate_stage1_stage2_outputs(
            predicted_expr=bad,
            predicted_lfc=np.zeros(len(genes), dtype=np.float32),
            genes=genes,
            decoder_input_dim=12,
        )

    # Wrong decoder dim must fail cleanly
    with pytest.raises(ValueError, match="input_dim mismatch"):
        validate_stage1_stage2_outputs(
            predicted_expr=np.ones(len(genes), dtype=np.float32),
            predicted_lfc=np.zeros(len(genes), dtype=np.float32),
            genes=genes,
            decoder_input_dim=8,
        )


def test_phase5_cellgemma_hardware_gate_and_missing_smiles_handling(tmp_path: Path):
    cfg = _isolated_p5_settings(tmp_path)
    # Seed partial SMILES cache (Panobinostat present, others missing) -> test honest skipped_missing_input vs skipped_hardware
    (cfg.raw_data_dir / "reference" / "drug_apis" / "pubchem_compounds_cache.json").write_text(
        json.dumps({"PANOBINOSTAT": {"canonical_smiles": "SYNTH_SMILES", "pubchem_cid": 6918837}}),
        encoding="utf-8",
    )
    tasks = build_phase5_perturbation_tasks(settings=cfg)
    assert len(tasks) == 13  # 6 genetic + 7 drugs

    compat = build_phase5_decoder_compatibility(
        cache_dir=cfg.raw_data_dir / "reference" / "cellgemma" / "decoders",
        query_live_hf=False,
        fetch_decoder_jsons=False,
        kg_sentences_map={"ZNF143": "SYNTH KG"},
    )
    assert compat["b_all_decoder_exists"] is False
    assert compat["kg_sentences_genetic_coverage"]["ZNF143"] is True
    assert compat["kg_sentences_genetic_coverage"]["EBF1"] is False

    res = run_phase5_cellgemma_inference(
        settings=cfg,
        execute_model=False,
        allow_model_download=False,
        query_live_hf=False,
        fetch_decoder_jsons=False,
    )
    assert res["cellgemma_inference_executed"] is False
    assert res["weights_downloaded"] is False
    assert res["planned_perturbations"] == 13
    df = res["predictions_df"]
    assert set(df["execution_status"].unique()).issubset(PHASE5_VALID_STATUSES)
    # Compound without verified SMILES -> skipped_missing_input
    decit_rows = df[df["perturbation_target"] == "Decitabine"]
    assert (decit_rows["execution_status"] == "skipped_missing_input").all()
    assert decit_rows["predicted_log2_fc"].isna().all()


def test_phase5_checkpoint_resume_and_notebooks_validity(tmp_path: Path):
    ckpt = CheckpointManager(tmp_path / "p5_ckpt", random_seed=42)
    f = tmp_path / "CRISPR_KD_PAX5_jurkat.json"
    f.write_text(json.dumps([{"target_antigen": "CD19"}]), encoding="utf-8")
    ckpt.save_stage("CRISPR_KD_PAX5_jurkat", status="completed", outputs=[f])
    assert ckpt.is_stage_valid("CRISPR_KD_PAX5_jurkat", verify_checksums=True) is True
    f.unlink()
    assert ckpt.is_stage_valid("CRISPR_KD_PAX5_jurkat", verify_checksums=True) is False

    for rel in ("notebooks/phase5_colab.ipynb", "notebooks/phase5_kaggle.ipynb"):
        nb_p = PROJECT_ROOT / rel
        assert nb_p.exists(), f"Missing {rel}"
        nb = json.loads(nb_p.read_text(encoding="utf-8"))
        assert nb["nbformat"] == 4
        code_cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
        assert len(code_cells) >= 4
        for idx, c in enumerate(code_cells):
            ast.parse("".join(c.get("source", [])), filename=f"{rel}#cell_{idx}")
