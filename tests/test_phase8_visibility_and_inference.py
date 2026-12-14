"""Phase 8 Automated Tests: CD19 Visibility, Decoder Coverage, Pilot Gate, Validation & UI."""

from __future__ import annotations

from dataclasses import replace
import ast
import json
import re
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from config.settings import get_settings
from src.cellgemma.inference_engine import PHASE7_PILOT_IDS, run_phase8_cellgemma_inference
from src.cellgemma.model_loader import ExpressionDecoder
from src.cellgemma.output_parser import inspect_stage1_target_emissions, reconstruct_continuous_expression
from src.cellgemma.target_visibility import normalize_expression_to_10k_log1p, run_phase8_cd19_visibility_audit
from src.cloud.cloud_runtime import audit_phase7_runtime, audit_runtime_resources
from src.validation.phase7_statistical_validation import validate_phase7_predictions_against_ball
from src.validation.phase8_conventional_benchmark import compute_phase8_conventional_benchmark_and_tradeoffs

REPO_ROOT = Path(__file__).resolve().parents[1]
EMOJI_RE = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")


def test_cd19_visibility_overflow_guard_and_official_top1k_resolution() -> None:
    """Verify raw-count 10k-log1p handles unbounded inputs cleanly and real B-ALL primary baseline puts CD19 <= 1000."""
    # Should never overflow 2**x even when a synthetic high raw count slips into log2 mode
    norm = normalize_expression_to_10k_log1p({"CD19": 50000.0, "GAPDH": 100000.0}, ["CD19", "GAPDH"], input_is_log2=True)
    assert np.isfinite(norm["CD19"]) and np.isfinite(norm["GAPDH"])

    res = run_phase8_cd19_visibility_audit(settings=get_settings(), decoders=("jurkat", "tahoe"))
    vdf = res["visibility_df"]
    assert not vdf.empty
    for dec in ("jurkat", "tahoe"):
        sub_153 = vdf[(vdf["baseline_id"] == "GSE153670_PreCART19_BM_RAW") & (vdf["decoder"] == dec)]
        if not sub_153.empty:
            assert bool(sub_153["cd19_visible_in_source_top1000"].iloc[0]) is True
            assert float(sub_153["cd19_source_rank"].iloc[0]) <= 1000.0
        sub_pool = vdf[(vdf["baseline_id"] == "GSE191007_ROSA_pooled_RAW") & (vdf["decoder"] == dec)]
        if not sub_pool.empty:
            assert bool(sub_pool["cd19_visible_in_source_top1000"].iloc[0]) is False
            assert bool(sub_pool["cd19_visible_at_top2000"].iloc[0]) is True

    mechs = res["summary"]["mechanisms_evaluated"]
    assert mechs["lineage_pure_ball_baseline_selection"]["status"] == "SUPPORTED_OFFICIALLY"
    assert mechs["expand_top_k_beyond_1000"]["status"] == "UNVALIDATED_OUT_OF_DISTRIBUTION_OPTION"
    assert mechs["artificial_cd19_prompt_insertion"]["status"] == "REJECTED_INVALID_RANK_CORRUPTION"


def test_stage1_target_emission_vs_mean_global_fallback_and_decoder_coverage() -> None:
    """Distinguish Stage 1 +CD19/-CD19 residual emissions from zero-residual mean_global fallback."""
    genes = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]
    ctrl = np.array([1.2, 1.0, 0.4, 1.5, 0.8, 0.1], dtype=np.float32)
    baseline = np.array([1.201, 1.0, 0.4, 1.5, 0.8, 0.1], dtype=np.float32)
    dec = ExpressionDecoder(input_dim=12, hidden_dims=[8, 8]).eval()

    emitted = inspect_stage1_target_emissions(generated_text="+CD19 -CD22", genes=genes, target_genes=genes)
    assert emitted["CD19"]["stage1_emitted"] is True
    assert emitted["CD19"]["prediction_mode"] == "stage1_residual_deg"
    assert emitted["MS4A1"]["stage1_emitted"] is False
    assert emitted["MS4A1"]["prediction_mode"] == "mean_global_fallback_no_residual"

    p_expr, p_lfc, _ = reconstruct_continuous_expression(
        generated_text="+MS4A1",  # CD19 NOT emitted
        genes=genes,
        ctrl_expr=ctrl,
        baseline_expr=baseline,
        decoder=dec,
    )
    # Without +CD19/-CD19 in Stage 1 text, residual on CD19 must equal mean_global delta exactly
    assert np.isclose(p_expr[0], baseline[0], atol=1e-6)
    assert np.isclose(p_lfc[0], baseline[0] - ctrl[0], atol=1e-6)


def test_phase8_hardware_gate_blocks_loading_and_preserves_nan(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Missing GPU / Pascal SM 6.0 cleanly gates weight download and yields explicit NaNs (no zeros)."""
    import src.cloud.cloud_runtime as cr
    import torch

    fake_props = SimpleNamespace(name="Tesla P100-PCIE-16GB", total_memory=16 * (1024**3), major=6, minor=0)
    monkeypatch.setattr(torch.cuda, "is_available", lambda: True)
    monkeypatch.setattr(torch.cuda, "device_count", lambda: 1)
    monkeypatch.setattr(torch.cuda, "get_device_properties", lambda idx=0: fake_props)
    monkeypatch.setattr(torch.cuda, "is_bf16_supported", lambda: False)
    monkeypatch.setattr(cr, "check_gemma4_transformers_support", lambda: (True, "mock transformers 5.18.0"))

    rt = audit_runtime_resources(save_report=False)
    assert rt["cellgemma_feasibility"]["quantized_4bit_supported"] is False
    assert "SM 6.0" in rt["cellgemma_feasibility"]["feasibility_note"]

    base_settings = get_settings()
    iso_reports = tmp_path / "reports"
    iso_settings = replace(base_settings, reports_dir=iso_reports)
    res = run_phase8_cellgemma_inference(
        settings=iso_settings,
        execute_model=True,
        allow_model_download=True,
        query_live_hf=False,
        fetch_decoder_jsons=False,
        run_visibility_audit=False,
        checkpoint_dir=tmp_path / "ckpt_p8",
    )
    assert res["weights_downloaded"] is False
    assert res["cellgemma_inference_executed"] is False
    assert res["executed_perturbations"] == 0
    df = res["predictions_df"]
    assert not df.empty
    assert (df["execution_status"] == "skipped_hardware").all()
    assert df["predicted_log2_fc"].isna().all()
    assert (df["prediction_mode"] == "not_executed").all()

    val = validate_phase7_predictions_against_ball(
        cellgemma_predictions_df=df,
        sample_level_ball_df=pd.DataFrame(),
        settings=iso_settings,
        output_csv=iso_reports / "phase8" / "phase8_prediction_validation.csv",
    )
    assert (val["validation_df"]["evaluation_status"] == "not_executed").all()
    assert val["validation_df"]["spearman_r"].isna().all()


def test_phase8_pilot_failure_and_checkpoint_recovery(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """Pilot failure stops remaining 11 perturbations cleanly; mock pilot+suite executes without duplicates on resume."""
    import src.cellgemma.inference_engine as ie

    base_settings = get_settings()
    iso_reports = tmp_path / "reports"
    iso_settings = replace(base_settings, reports_dir=iso_reports)

    monkeypatch.setattr(
        ie,
        "audit_phase7_runtime",
        lambda settings=None, save_report=False: {
            "platform_detected": "colab",
            "cuda_available": True,
            "gpu_name": "Tesla T4",
            "total_gpu_vram_gb": 15.0,
            "system_ram_total_gb": 12.7,
            "disk_free_gb": 50.0,
            "cellgemma_feasibility": {"bf16_supported": False, "quantized_4bit_supported": True, "feasibility_note": "ok"},
            "phase6_model_compatibility": {"gemma4_transformers_compatible": True, "gemma4_compatibility_note": "ok"},
        },
    )
    monkeypatch.setattr(ie, "load_cellgemma_stage1_model", lambda **kw: (object(), object(), {"precision": "4bit_nf4"}))
    monkeypatch.setattr(ie, "load_or_fetch_kg_sentences", lambda *a, **kw: {"ZNF143": "ZNF143 kg sentence."})
    monkeypatch.setattr(ie, "build_phase5_decoder_compatibility", lambda **kw: {"b_all_decoder_exists": False})

    calls: list[str] = []

    def _mock_single_task_fail(**kw):
        t = kw["t"]
        calls.append(t["perturbation_id"])
        ok = t["perturbation_id"] != "DRUG_Panobinostat_tahoe"
        st = "executed" if ok else "failed_runtime"
        rows = [
            {
                "perturbation_id": t["perturbation_id"],
                "experiment_stage": "pilot",
                "perturbation_type": t["perturbation_type"],
                "perturbation_target": t["perturbation_target"],
                "drug_name": t["drug_name"],
                "smiles_verified": "",
                "decoder": t["decoder"],
                "decoder_context": "mock",
                "b_all_context_match": False,
                "is_out_of_context_for_ball": True,
                "target_antigen": ag,
                "execution_status": st,
                "cd19_source_rank": 325,
                "cd19_in_source_prompt": True,
                "antigen_source_rank": 325,
                "antigen_in_source_prompt": True,
                "antigen_in_mean_global_prompt": True,
                "stage1_emitted_in_target": False,
                "stage1_emission_rate": 0.0 if ok else float("nan"),
                "prediction_mode": "mean_global_fallback_no_residual" if ok else "failed_runtime",
                "predicted_expression": 1.2 if ok else float("nan"),
                "predicted_log2_fc": 0.01 if ok else float("nan"),
                "mean_global_baseline_lfc": 0.0001,
                "uncertainty_std": 0.0 if ok else float("nan"),
                "sign_agreement_fraction": 1.0 if ok else float("nan"),
                "n_repeats": 1 if ok else 0,
                "input_data_id": "mock",
                "input_normalization_mode": "mock",
                "top_k": 1000,
                "model_id": "google/cellgemma-e4b",
                "model_revision": "rev",
                "checkpoint_sha256": "abc",
                "gpu_vram_peak_gb": 11.2,
                "executed_at_utc": "now",
                "status_note": "mock",
            }
            for ag in ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]
        ]
        return rows, ok, {}

    monkeypatch.setattr(ie, "_execute_phase8_single_task", _mock_single_task_fail)
    res_fail = run_phase8_cellgemma_inference(
        settings=iso_settings,
        execute_model=True,
        allow_model_download=True,
        allow_pilot_only=False,
        query_live_hf=False,
        fetch_decoder_jsons=False,
        run_visibility_audit=False,
        checkpoint_dir=tmp_path / "ckpt_fail",
    )
    # Only the 2 pilot IDs should have run; remaining 11 must stay not_executed
    assert set(calls) == set(PHASE7_PILOT_IDS)
    assert res_fail["pilot_passed"] is False
    df_f = res_fail["predictions_df"]
    assert len(df_f) == 78
    rest_df = df_f[~df_f["perturbation_id"].isin(PHASE7_PILOT_IDS)]
    assert (rest_df["execution_status"] == "not_executed").all()
    assert rest_df["predicted_log2_fc"].isna().all()

    calls_pass: list[str] = []

    def _mock_single_task_pass(**kw):
        t = kw["t"]
        calls_pass.append(t["perturbation_id"])
        rows = [
            {
                "perturbation_id": t["perturbation_id"],
                "experiment_stage": "pilot" if t["perturbation_id"] in PHASE7_PILOT_IDS else "full_suite",
                "perturbation_type": t["perturbation_type"],
                "perturbation_target": t["perturbation_target"],
                "drug_name": t["drug_name"],
                "smiles_verified": "",
                "decoder": t["decoder"],
                "decoder_context": "mock",
                "b_all_context_match": False,
                "is_out_of_context_for_ball": True,
                "target_antigen": ag,
                "execution_status": "executed",
                "cd19_source_rank": 325,
                "cd19_in_source_prompt": True,
                "antigen_source_rank": 325,
                "antigen_in_source_prompt": True,
                "antigen_in_mean_global_prompt": True,
                "stage1_emitted_in_target": ag == "CD19",
                "stage1_emission_rate": 1.0 if ag == "CD19" else 0.0,
                "prediction_mode": "stage1_residual_deg" if ag == "CD19" else "mean_global_fallback_no_residual",
                "predicted_expression": 1.35,
                "predicted_log2_fc": 0.12 if ag == "CD19" else 0.0,
                "mean_global_baseline_lfc": 0.0001,
                "uncertainty_std": 0.02,
                "sign_agreement_fraction": 1.0,
                "n_repeats": 2,
                "input_data_id": "mock",
                "input_normalization_mode": "mock",
                "top_k": 1000,
                "model_id": "google/cellgemma-e4b",
                "model_revision": "rev",
                "checkpoint_sha256": "abc123",
                "gpu_vram_peak_gb": 11.4,
                "executed_at_utc": "now",
                "status_note": "mock_ok",
            }
            for ag in ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]
        ]
        return rows, True, {}

    monkeypatch.setattr(ie, "_execute_phase8_single_task", _mock_single_task_pass)
    res_pass = run_phase8_cellgemma_inference(
        settings=iso_settings,
        execute_model=True,
        allow_model_download=True,
        allow_pilot_only=False,
        query_live_hf=False,
        fetch_decoder_jsons=False,
        run_visibility_audit=False,
        checkpoint_dir=tmp_path / "ckpt_pass",
    )
    assert res_pass["pilot_passed"] is True
    assert res_pass["executed_perturbations"] == 13
    assert len(calls_pass) == 13
    assert len(res_pass["predictions_df"]) == 78
    assert res_pass["predictions_df"].duplicated(subset=["perturbation_id", "target_antigen"]).sum() == 0


def test_phase8_tradeoffs_concordance_notebooks_dashboard_and_zero_emoji() -> None:
    """Verify real conventional benchmark, valid notebooks, zero emojis/secrets, and all 4 Phase 8 UI pages."""
    for rel in (
        "reports/phase8/phase8_manifest.json",
        "reports/phase8/phase8_secondary_antigen_tradeoffs.csv",
        "reports/phase8/phase8_rna_protein_surface_concordance.csv",
        "reports/phase8/phase8_six_pillar_comparison.csv",
        "reports/phase8/phase8_regulator_antigen_network.csv",
    ):
        assert (REPO_ROOT / rel).exists(), f"Missing Phase 8 deliverable: {rel}"

    tr_df = pd.read_csv(REPO_ROOT / "reports/phase8/phase8_secondary_antigen_tradeoffs.csv")
    mi2_cd22 = tr_df[(tr_df["dataset_accession"] == "GSE221273") & (tr_df["secondary_antigen"] == "CD22")]
    assert mi2_cd22["tradeoff_classification"].iloc[0] == "COLLATERAL_ESCAPE_RISK"
    assert (tr_df["clinical_or_killing_claim_allowed"] == False).all()  # noqa: E712

    conc_df = pd.read_csv(REPO_ROOT / "reports/phase8/phase8_rna_protein_surface_concordance.csv")
    ikz = conc_df[conc_df["gene_symbol"] == "IKZF1"]
    assert bool(ikz["is_canonical_plasma_membrane_receptor"].iloc[0]) is False
    assert "INTRACELLULAR" in str(ikz["multi_omic_concordance_class"].iloc[0])

    six_df = pd.read_csv(REPO_ROOT / "reports/phase8/phase8_six_pillar_comparison.csv")
    assert six_df["gene_symbol"].head(6).tolist() == ["PAX5", "EBF1", "BTK", "ZNF143", "PRDX1", "IKZF1"]
    assert (six_df["surface_protein_restoration_proven"] == False).all()  # noqa: E712
    assert (six_df["phase8_index"] <= 0.70).all()

    # Check notebooks valid JSON + AST
    for nb_name in ("notebooks/phase8_colab.ipynb", "notebooks/phase8_kaggle.ipynb"):
        nb_p = REPO_ROOT / nb_name
        nb = json.loads(nb_p.read_text(encoding="utf-8"))
        for cell in nb["cells"]:
            if cell["cell_type"] == "code":
                ast.parse("".join(cell["source"]))
            assert not EMOJI_RE.search("".join(cell["source"]))

    # Zero emojis & zero secrets across Phase 8 deliverables
    for rel in (
        "src/cellgemma/target_visibility.py",
        "src/validation/phase8_conventional_benchmark.py",
        "src/pillars/phase8_execution.py",
        "src/visualization/phase8_views.py",
        "dashboard/pages/phase8_overview_page.py",
        "dashboard/pages/phase8_visibility_pilot_page.py",
        "dashboard/pages/phase8_benchmark_tradeoffs_page.py",
        "dashboard/pages/phase8_ranking_and_repro_page.py",
    ):
        txt = (REPO_ROOT / rel).read_text(encoding="utf-8")
        assert not EMOJI_RE.search(txt), f"Emoji detected in {rel}"
        assert not re.search(r"(hf_[A-Za-z0-9]{15,}|ghp_[A-Za-z0-9]{15,})", txt), f"Token pattern in {rel}"

    # Render all 4 Phase 8 Streamlit pages cleanly
    from streamlit.testing.v1 import AppTest

    for page_rel in (
        "dashboard/pages/phase8_overview_page.py",
        "dashboard/pages/phase8_visibility_pilot_page.py",
        "dashboard/pages/phase8_benchmark_tradeoffs_page.py",
        "dashboard/pages/phase8_ranking_and_repro_page.py",
    ):
        at = AppTest.from_file(str(REPO_ROOT / page_rel), default_timeout=20)
        at.run()
        assert not at.exception, f"Exception rendering {page_rel}: {at.exception}"
