"""Isolated unit & notebook tests for Phase 6 Cloud Execution, Gemma4 check, checkpoints & secrets."""

from __future__ import annotations

import ast
import json
from pathlib import Path
import re

import pytest

from config.settings import PROJECT_ROOT, AppSettings
from src.cellgemma.inference_engine import (
    PHASE6_VALID_STATUSES,
    convert_log2_baseline_to_log1p,
    run_phase6_cellgemma_inference,
)
from src.cellgemma.model_loader import load_cellgemma_stage1_model
from src.cloud.cloud_checkpoint import CheckpointManager
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION, audit_phase6_runtime


def _isolated_settings(tmp_path: Path) -> AppSettings:
    for d in (
        "config",
        "docs",
        "data/raw/reference/cellgemma/decoders",
        "data/raw/reference/drug_apis",
        "data/processed",
        "data/registry",
        "reports/phase5",
        "reports/phase6/figures",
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
        ncbi_tool="synthetic_p6",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=tmp_path / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=tmp_path / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=tmp_path / "data" / "registry" / "dataset_summary.md",
    )


def test_phase6_runtime_model_compatibility_and_download_guard(tmp_path: Path):
    cfg = _isolated_settings(tmp_path)
    rt = audit_phase6_runtime(settings=cfg, save_report=True)
    assert (cfg.reports_dir / "phase6" / "phase6_runtime_report.json").exists()
    assert rt["phase6_model_compatibility"]["pinned_revision"] == PINNED_CELLGEMMA_REVISION
    assert rt["phase6_model_compatibility"]["required_model_type"] == "gemma4_text"
    assert rt["phase6_model_compatibility"]["min_transformers_version"] == "5.18.0"

    with pytest.raises(PermissionError, match="allow_download=False"):
        load_cellgemma_stage1_model(settings=cfg, allow_download=False)

    conv = convert_log2_baseline_to_log1p({"CD19": 8.0, "PAX5": 6.0})
    assert abs(sum([np.expm1(v) for v in conv.values()]) - 10000.0) < 1e-3

    # Seed empty drug SMILES cache -> verify honest skipped_missing_input / skipped_hardware separation
    (cfg.raw_data_dir / "reference" / "drug_apis" / "pubchem_compounds_cache.json").write_text("{}", encoding="utf-8")
    res = run_phase6_cellgemma_inference(
        settings=cfg,
        execute_model=True,
        allow_model_download=False,
        query_live_hf=False,
        fetch_decoder_jsons=False,
    )
    assert res["weights_downloaded"] is False
    assert res["cellgemma_inference_executed"] is False
    df = res["predictions_df"]
    assert set(df["execution_status"].unique()).issubset(PHASE6_VALID_STATUSES)
    assert (df["model_revision"] == PINNED_CELLGEMMA_REVISION).all()


def test_phase6_notebooks_checkpoints_and_zero_secrets(tmp_path: Path):
    ckpt = CheckpointManager(tmp_path / "p6_ckpt", random_seed=42)
    f = tmp_path / "DRUG_Panobinostat_tahoe.json"
    f.write_text(json.dumps({"target": "CD19"}), encoding="utf-8")
    ckpt.save_stage("DRUG_Panobinostat_tahoe", status="completed", outputs=[f])
    assert ckpt.is_stage_valid("DRUG_Panobinostat_tahoe", verify_checksums=True) is True
    f.write_text(json.dumps({"target": "TAMPERED"}), encoding="utf-8")
    assert ckpt.is_stage_valid("DRUG_Panobinostat_tahoe", verify_checksums=True) is False

    for rel in ("notebooks/phase6_colab.ipynb", "notebooks/phase6_kaggle.ipynb"):
        nb_p = PROJECT_ROOT / rel
        assert nb_p.exists()
        nb = json.loads(nb_p.read_text(encoding="utf-8"))
        assert nb["nbformat"] == 4
        cells = [c for c in nb.get("cells", []) if c.get("cell_type") == "code"]
        assert len(cells) >= 4
        for idx, c in enumerate(cells):
            ast.parse("".join(c.get("source", [])), filename=f"{rel}#cell_{idx}")

    secret_re = re.compile(r"(ghp_[A-Za-z0-9_]{20,}|hf_[A-Za-z0-9]{20,}|AKIA[0-9A-Z]{16}|BEGIN [A-Z ]*PRIVATE KEY)")
    for folder in ("src", "dashboard", "config", "notebooks"):
        for p in (PROJECT_ROOT / folder).rglob("*"):
            if p.is_file() and p.suffix in {".py", ".yaml", ".yml", ".ipynb"}:
                txt = p.read_text(encoding="utf-8", errors="ignore")
                assert not secret_re.search(txt), f"Unexpected credential pattern in {p}"


import numpy as np  # noqa: E402
