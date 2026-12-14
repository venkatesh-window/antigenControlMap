"""Comprehensive Phase 7 automated tests: cloud guards, pilot gate, pseudoreplication & Streamlit rendering."""

from __future__ import annotations

import ast
import json
from pathlib import Path
import re
import types

import numpy as np
import pandas as pd
import pytest

from config.settings import PROJECT_ROOT, AppSettings
from src.cellgemma.inference_engine import (
    PHASE6_VALID_STATUSES,
    run_phase7_cellgemma_inference,
    subset_and_normalize_to_10k_log1p,
    verify_phase7_perturbation_support,
)
from src.cellgemma.model_loader import ExpressionDecoder, load_cellgemma_stage1_model
from src.cellgemma.output_parser import validate_stage1_stage2_outputs
from src.cloud.cloud_checkpoint import CheckpointManager
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION, audit_phase7_runtime
from src.drug_discovery.phase6_evidence_audit import run_phase6_drug_evidence_audit
from src.pillars.phase7_execution import PHASE7_STATUS_VALUES
from src.validation.phase7_statistical_validation import (
    compute_paired_unit_statistics,
    run_phase7_pseudoreplication_and_cohort_audit,
    validate_phase7_predictions_against_ball,
)
from src.visualization.phase7_views import VALID_PHASE7_STATUS_BADGES

EMOJI_PATTERN = re.compile(
    "[\U0001F300-\U0001F9FF\u2600-\u26FF\u2700-\u27BF]",
    flags=re.UNICODE,
)


def _isolated_settings(tmp_path: Path) -> AppSettings:
    for d in (
        "config",
        "docs",
        "data/raw/reference/cellgemma/decoders",
        "data/raw/reference/drug_apis",
        "data/raw/geo/phase5",
        "data/raw/geo/phase6",
        "data/processed",
        "data/registry",
        "reports/phase5",
        "reports/phase6",
        "reports/phase7/figures",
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
        ncbi_tool="synthetic_p7",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=tmp_path / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=tmp_path / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=tmp_path / "data" / "registry" / "dataset_summary.md",
    )


def test_phase7_model_loading_multi_gpu_and_quantization_guard(tmp_path: Path, monkeypatch):
    cfg = _isolated_settings(tmp_path)
    rt = audit_phase7_runtime(settings=cfg, save_report=True)
    assert rt["phase7_quantization_audit"]["estimated_4bit_static_weights_gb"] == pytest.approx(9.78, abs=0.05)
    assert rt["phase7_quantization_audit"]["unquantized_ple_table_gb"] == pytest.approx(5.637, abs=0.05)

    with pytest.raises(PermissionError, match="allow_download=False"):
        load_cellgemma_stage1_model(settings=cfg, allow_download=False)

    # Simulate Kaggle P100 (SM 6.0) vs Kaggle T4 x2 (2x15 GB = 30 GB SM 7.5)
    class FakeProps:
        def __init__(self, name, mem_gb):
            self.name = name
            self.total_memory = int(mem_gb * (1024**3))

    import torch

    monkeypatch.setattr(torch.cuda, "is_available", lambda: True)
    monkeypatch.setattr(torch.cuda, "device_count", lambda: 1)
    monkeypatch.setattr(torch.cuda, "get_device_properties", lambda idx: FakeProps("Tesla P100", 16.0))
    monkeypatch.setattr(torch.cuda, "get_device_capability", lambda idx: (6, 0))
    monkeypatch.setattr(torch.cuda, "is_bf16_supported", lambda: False)
    rt_p100 = audit_phase7_runtime(settings=cfg, save_report=False)
    assert rt_p100["cellgemma_feasibility"]["quantized_4bit_supported"] is False
    assert rt_p100["phase7_quantization_audit"]["bnb_nf4_compute_capability_ok"] is False

    # Simulate Kaggle T4 x2 (total 30 GB >= 22 GB BF16/FP16 threshold)
    monkeypatch.setattr(torch.cuda, "device_count", lambda: 2)
    monkeypatch.setattr(torch.cuda, "get_device_properties", lambda idx: FakeProps("Tesla T4", 15.0))
    monkeypatch.setattr(torch.cuda, "get_device_capability", lambda idx: (7, 5))
    rt_t4x2 = audit_phase7_runtime(settings=cfg, save_report=False)
    assert rt_t4x2["total_gpu_vram_gb"] == pytest.approx(30.0, abs=0.2)
    assert rt_t4x2["phase7_quantization_audit"]["recommended_compute_and_unquantized_dtype"] == "float16"


def test_phase7_inference_decoder_schema_no_fabrication_and_stage2_validation(tmp_path: Path):
    cfg = _isolated_settings(tmp_path)
    (cfg.raw_data_dir / "reference" / "drug_apis" / "pubchem_compounds_cache.json").write_text("{}", encoding="utf-8")

    # Decoder-first subsetting aligns 10k total solely over decoder genes
    norm_d, stats = subset_and_normalize_to_10k_log1p(
        {"CD19": 8.0, "PAX5": 6.0, "NONCODING_JUNK": 20.0},
        ["CD19", "PAX5", "CD22"],
    )
    assert "NONCODING_JUNK" not in norm_d
    assert abs(sum(np.expm1(list(norm_d.values()))) - 10000.0) < 1e-3
    assert stats["antigen_source_ranks"]["CD19"] == 1

    res = run_phase7_cellgemma_inference(
        settings=cfg,
        execute_model=True,
        allow_model_download=False,
        query_live_hf=False,
        fetch_decoder_jsons=False,
    )
    df = res["predictions_df"]
    assert res["weights_downloaded"] is False
    assert res["cellgemma_inference_executed"] is False
    assert res["pilot_passed"] is False
    assert set(df["execution_status"].unique()).issubset(PHASE6_VALID_STATUSES)
    assert (df["b_all_context_match"] == False).all()  # noqa: E712
    assert (df["is_out_of_context_for_ball"] == True).all()  # noqa: E712
    assert df["predicted_log2_fc"].isna().all()
    assert (df["model_revision"] == PINNED_CELLGEMMA_REVISION).all()
    assert len(df[df["experiment_stage"] == "pilot"]["perturbation_id"].unique()) == 2

    # Invalid NaN/Inf numeric outputs rejected by validator
    with pytest.raises(ValueError, match="Non-finite"):
        validate_stage1_stage2_outputs(
            predicted_expr=np.array([1.0, float("nan")]),
            predicted_lfc=np.array([0.0, 0.0]),
            genes=["CD19", "CD22"],
            decoder_input_dim=12,
        )

    # Checkpoint SHA-256 tamper protection & duplicate stage guard
    ckpt = CheckpointManager(tmp_path / "ck", random_seed=42)
    art = tmp_path / "CRISPR_KD_ZNF143_jurkat.json"
    art.write_text('[{"execution_status":"executed"}]', encoding="utf-8")
    ckpt.save_stage("CRISPR_KD_ZNF143_jurkat", status="completed", outputs=[art])
    assert ckpt.is_stage_valid("CRISPR_KD_ZNF143_jurkat", verify_checksums=True) is True
    art.write_text('[{"execution_status":"CORRUPT"}]', encoding="utf-8")
    assert ckpt.is_stage_valid("CRISPR_KD_ZNF143_jurkat", verify_checksums=True) is False


def test_phase7_pseudobulk_pseudoreplication_prediction_validation_and_drug_audit(tmp_path: Path):
    cfg = _isolated_settings(tmp_path)

    # Paired stats check on synthetic biological units
    st = compute_paired_unit_statistics(np.array([10.0, 12.0, 14.0]), np.array([9.0, 11.0, 13.0]))
    assert st["n_biological_units"] == 3
    assert st["log2_fc_a_vs_b"] == pytest.approx(1.0)

    # Pseudoreplication exclusion test: GSE176418 n=1 vs 1 must be excluded and p=NaN
    import gzip

    rows_176 = ['"","CART_NALM6_c1","CART_NALM6_c2","Tcell_NALM6_c1","Tcell_NALM6_c2"']
    for g in ("CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"):
        rows_176.append(f'"{g}",100,120,80,70')
    with gzip.open(cfg.raw_data_dir / "geo" / "phase6" / "GSE176418_052721_countmatrix_scRNAseq.csv.gz", "wt", encoding="utf-8") as fh:
        fh.write("\n".join(rows_176) + "\n")

    val_aud = run_phase7_pseudoreplication_and_cohort_audit(settings=cfg)
    sdf = val_aud["sample_level_df"]
    g176 = sdf[sdf["dataset_accession"] == "GSE176418"]
    assert not g176.empty
    assert (g176["excluded_from_validation_score"] == True).all()  # noqa: E712
    assert (g176["pseudoreplication_flag"] == "PSEUDOREPLICATED_SINGLE_EXPERIMENT_EXCLUDED").all()
    assert g176["sample_level_p_value"].isna().all()

    # Fewer than 4 paired genes -> omits misleading correlation
    cg_pred = pd.DataFrame(
        [
            {"perturbation_id": "DRUG_Panobinostat_tahoe", "target_antigen": "CD19", "execution_status": "executed", "predicted_log2_fc": 0.3},
            {"perturbation_id": "DRUG_Panobinostat_tahoe", "target_antigen": "CD22", "execution_status": "executed", "predicted_log2_fc": -0.2},
        ]
    )
    sample_exp = pd.DataFrame(
        [
            {"dataset_accession": "GSE78234", "contrast": "Phase7_Panobinostat_LinePseudobulk_BALL", "gene_symbol": "CD19", "log2_fc_a_vs_b": -0.1, "excluded_from_validation_score": False},
            {"dataset_accession": "GSE78234", "contrast": "Phase7_Panobinostat_LinePseudobulk_BALL", "gene_symbol": "CD22", "log2_fc_a_vs_b": 0.2, "excluded_from_validation_score": False},
        ]
    )
    pv = validate_phase7_predictions_against_ball(cellgemma_predictions_df=cg_pred, sample_level_ball_df=sample_exp, settings=cfg)
    pano_r = pv["validation_df"][pv["validation_df"]["perturbation_id"] == "DRUG_Panobinostat_tahoe"].iloc[0]
    assert pano_r["evaluation_status"] == "insufficient_pairs_for_correlation"
    assert pd.isna(pano_r["spearman_r"])

    # Strict 7-tier drug audit preserves Panobinostat non-significant rejection cleanly
    p5_drugs = pd.DataFrame(
        [
            {
                "compound_name": "Panobinostat",
                "is_phase5_focus_compound": True,
                "target_gene": "HDAC1",
                "approved_flag": True,
                "pubchem_cid": "6918837",
                "canonical_smiles": "CC1=C(C2=CC=CC=C2N1)CCNCC3=CC=C(C=C3)C=CC(=O)NO",
                "compound_role_category": "small_molecule",
                "evidence_category": "Mechanistic hypothesis only",
                "phase5_refined_score_0_to_1": 0.318,
                "safety_score_0_to_1": 0.45,
            }
        ]
    )
    p5_drugs.to_csv(cfg.reports_dir / "phase5" / "phase5_drug_candidates.csv", index=False)
    sample_neg = pd.DataFrame(
        [
            {"dataset_accession": "GSE78234", "contrast": "Phase7_Panobinostat_LinePseudobulk_BALL", "gene_symbol": "CD19", "log2_fc_a_vs_b": -0.097, "sample_level_p_value": 0.80, "sample_level_adj_p_value": 0.89},
        ]
    )
    da = run_phase6_drug_evidence_audit(
        expanded_ball_df=sample_neg,
        cellgemma_predictions_df=None,
        settings=cfg,
        output_csv=cfg.reports_dir / "phase7" / "phase7_drug_evidence_audit.csv",
    )
    assert da["audit_df"].iloc[0]["phase6_evidence_tier"] == "Mechanistic hypothesis"
    assert da["audit_df"].iloc[0]["surface_cd19_restoration_proven"] == False  # noqa: E712


def test_phase7_notebooks_statuses_secrets_zero_emoji_and_streamlit():
    # Status vocabulary validation
    man_p = PROJECT_ROOT / "reports" / "phase7" / "phase7_manifest.json"
    if man_p.exists():
        man = json.loads(man_p.read_text(encoding="utf-8"))
        for st_v in (man.get("status_classification") or {}).values():
            assert st_v in PHASE7_STATUS_VALUES
            assert st_v in VALID_PHASE7_STATUS_BADGES

    # Notebooks validity, seed=42, zero secrets
    secret_pat = re.compile(r"(hf_[A-Za-z0-9]{20,}|ghp_[A-Za-z0-9]{20,}|AIza[0-9A-Za-z_-]{35}|AKIA[0-9A-Z]{16})")
    for rel in ("notebooks/phase7_colab.ipynb", "notebooks/phase7_kaggle.ipynb"):
        nb_p = PROJECT_ROOT / rel
        assert nb_p.exists()
        raw_txt = nb_p.read_text(encoding="utf-8")
        assert not secret_pat.search(raw_txt)
        assert not EMOJI_PATTERN.search(raw_txt)
        nb = json.loads(raw_txt)
        assert nb["nbformat"] == 4
        code_cells = [c for c in nb["cells"] if c.get("cell_type") == "code"]
        assert len(code_cells) >= 4
        for cell in code_cells:
            ast.parse("".join(cell["source"]))
        assert "RANDOM_SEED = 42" in raw_txt

    # Render all 5 Phase 7 Streamlit pages cleanly without downloading model weights
    st_testing = pytest.importorskip("streamlit.testing.v1")
    for rel in (
        "dashboard/pages/phase7_overview_page.py",
        "dashboard/pages/phase7_cloud_pilot_page.py",
        "dashboard/pages/phase7_validation_pseudobulk_page.py",
        "dashboard/pages/phase7_antigen_and_drugs_page.py",
        "dashboard/pages/phase7_ranking_and_repro_page.py",
    ):
        pg = PROJECT_ROOT / rel
        assert pg.exists()
        assert not EMOJI_PATTERN.search(pg.read_text(encoding="utf-8"))
        at = st_testing.AppTest.from_file(str(pg), default_timeout=20)
        at.run()
        assert not at.exception, f"{rel} raised: {at.exception}"
