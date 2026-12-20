"""Automated unit, contract, notebook, and Streamlit UI tests for Phase 9."""

from __future__ import annotations

import ast
from dataclasses import dataclass, replace
import json
from pathlib import Path
import re
import shutil
import sys
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from config.settings import AppSettings, get_settings
from src.cellgemma.inference_engine import (
    _classify_ingested_rows,
    evaluate_phase9_ball_prediction_eligibility_gate,
    evaluate_phase9_pilot_go_no_go_gate,
    run_phase9_cellgemma_inference,
)
import src.cloud.cloud_runtime as cr_mod
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION, audit_phase7_runtime
import src.cloud.cloud_storage as cs_mod
from src.cloud.cloud_storage import resolve_cloud_storage_paths
from src.pillars.phase9_execution import run_phase9_pipeline
from src.validation.phase9_validation_and_ranking import (
    build_phase9_six_antigen_matrices,
    compute_phase9_six_pillar_ranking,
    validate_phase9_predictions_against_ball,
)
from src.visualization.phase9_views import format_nan_honest_table, format_phase9_status_pill

EMOJI_PATTERN = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")


def _isolated_reports_settings(tmp_path: Path) -> AppSettings:
    """Create an isolated AppSettings copying required read-only Phase 7/8 CSV inputs into tmp_path."""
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


def test_cloud_storage_ephemeral_model_cache_protects_drive_quota(monkeypatch: pytest.MonkeyPatch) -> None:
    cfg = get_settings()
    orig_exists = Path.exists

    def _mock_exists(self: Path) -> bool:
        s = str(self).replace("\\", "/")
        if s in {"/content/drive/MyDrive", "/content", "/kaggle/tmp"}:
            return True
        return orig_exists(self)

    created_paths: list[str] = []
    monkeypatch.setattr(Path, "exists", _mock_exists)
    monkeypatch.setattr(Path, "mkdir", lambda self, parents=False, exist_ok=False: created_paths.append(str(self).replace("\\", "/")))

    colab = cs_mod.resolve_cloud_storage_paths(platform_name="google_colab", settings=cfg)
    assert str(colab.models_dir).replace("\\", "/") == "/content/hf_models_cache"
    assert "MyDrive" not in str(colab.models_dir)
    assert "MyDrive" in str(colab.checkpoints_dir).replace("\\", "/")

    kaggle = resolve_cloud_storage_paths(platform_name="kaggle_notebook", settings=cfg)
    assert str(kaggle.models_dir).replace("\\", "/") == "/kaggle/tmp/hf_models_cache"
    assert str(kaggle.working_dir if hasattr(kaggle, "working_dir") else kaggle.checkpoints_dir).replace("\\", "/").startswith("/kaggle/working")
    assert any(p == "/content/hf_models_cache" for p in created_paths)


def test_t4_sm75_rejects_emulated_bf16_and_t4x2_sums_vram(monkeypatch: pytest.MonkeyPatch) -> None:
    @dataclass
    class _FakeProps:
        name: str
        total_memory: int

    class _FakeCuda:
        def __init__(self, count: int, cap: tuple[int, int], mem_gb: float, name: str) -> None:
            self._count = count
            self._cap = cap
            self._mem = int(mem_gb * (1024**3))
            self._name = name

        def is_available(self) -> bool:
            return True

        def device_count(self) -> int:
            return self._count

        def get_device_name(self, idx: int) -> str:
            return self._name

        def get_device_capability(self, idx: int) -> tuple[int, int]:
            return self._cap

        def get_device_properties(self, idx: int) -> _FakeProps:
            return _FakeProps(self._name, self._mem)

        def is_bf16_supported(self, including_emulation: bool = True) -> bool:
            return bool(including_emulation)

    fake_pkg_versions = {
        "torch": "2.6.0",
        "transformers": "5.27.1",
        "bitsandbytes": "0.51.0",
        "accelerate": "1.16.0",
        "safetensors": "0.8.0",
        "huggingface_hub": "2.7.0",
        "pandas": "3.0.5",
        "scipy": "1.18.1",
    }
    monkeypatch.setattr(cr_mod, "_get_package_version", lambda name: fake_pkg_versions.get(name))

    fake_torch_t4 = SimpleNamespace(__version__="2.6.0", cuda=_FakeCuda(1, (7, 5), 15.0, "Tesla T4"))
    fake_tf = SimpleNamespace(__version__="5.27.1", Gemma4ForCausalLM=object)
    fake_bnb = SimpleNamespace(__version__="0.51.0")
    monkeypatch.setitem(sys.modules, "torch", fake_torch_t4)
    monkeypatch.setitem(sys.modules, "transformers", fake_tf)
    monkeypatch.setitem(sys.modules, "bitsandbytes", fake_bnb)

    hw_t4 = audit_phase7_runtime(save_report=False)
    assert hw_t4["cuda_bf16_supported"] is False
    assert hw_t4["gpu_count"] == 1
    assert hw_t4["total_gpu_vram_gb"] == pytest.approx(15.0, abs=0.05)
    assert hw_t4["phase7_quantization_audit"]["recommended_compute_and_unquantized_dtype"] == "float16"
    assert hw_t4["cellgemma_feasibility"]["quantized_4bit_supported"] is True

    fake_torch_t4x2 = SimpleNamespace(__version__="2.6.0", cuda=_FakeCuda(2, (7, 5), 15.0, "Tesla T4"))
    monkeypatch.setitem(sys.modules, "torch", fake_torch_t4x2)
    hw_x2 = audit_phase7_runtime(save_report=False)
    assert hw_x2["gpu_count"] == 2
    assert hw_x2["total_gpu_vram_gb"] == pytest.approx(30.0, abs=0.05)
    assert hw_x2["cuda_bf16_supported"] is False
    assert hw_x2["cellgemma_feasibility"]["quantized_4bit_supported"] is True


def test_pilot_go_no_go_gate_rules() -> None:
    hw_ok = {"gpu_vram_gb": 15.0, "total_gpu_vram_gb": 15.0, "gpu_count": 1}
    good_rows = [
        {
            "perturbation_id": "CRISPR_KD_ZNF143_jurkat",
            "target_antigen": "CD19",
            "decoder": "jurkat",
            "b_all_context_match": False,
            "is_out_of_context_for_ball": True,
            "execution_status": "executed",
            "prediction_category": "genuine_stage1_residual_prediction",
            "stage1_emitted_in_target": True,
            "mean_global_fallback_used": False,
            "predicted_expression": 1.35,
            "predicted_log2_fc": -0.45,
            "stage1_parsed_deg_count": 14,
            "gpu_vram_peak_gb": 12.1,
            "cd19_in_source_prompt": True,
        },
        {
            "perturbation_id": "DRUG_Panobinostat_tahoe",
            "target_antigen": "CD19",
            "decoder": "tahoe",
            "b_all_context_match": False,
            "is_out_of_context_for_ball": True,
            "execution_status": "executed",
            "prediction_category": "mean_global_fallback_only",
            "stage1_emitted_in_target": False,
            "mean_global_fallback_used": True,
            "predicted_expression": 1.05,
            "predicted_log2_fc": 0.12,
            "stage1_parsed_deg_count": 9,
            "gpu_vram_peak_gb": 12.3,
            "cd19_in_source_prompt": True,
        },
    ]
    # A. Technical gate passes with technical-only label (never implies B-ALL scientific validity)
    gate_pass = evaluate_phase9_pilot_go_no_go_gate(
        pilot_rows=good_rows,
        hw_report=hw_ok,
        load_info={"dtype": "float16"},
        model_loaded=True,
    )
    assert gate_pass["passed"] is True
    assert gate_pass["decision"] == "GO_TECHNICAL_PILOT_ONLY"
    assert gate_pass["gate_scope"] == "TECHNICAL_EXECUTION_ONLY"
    assert gate_pass["b_all_scientific_validity_established"] is False

    # B. Exact same Jurkat/Tahoe exploratory rows fail the separate B-ALL eligibility gate
    ball_fail_ooc = evaluate_phase9_ball_prediction_eligibility_gate(pilot_rows=good_rows, target_antigen="CD19")
    assert ball_fail_ooc["passed"] is False
    assert ball_fail_ooc["decision"] == "NOT_ELIGIBLE_FOR_BALL_PREDICTION"
    assert ball_fail_ooc["experimental_validation_proven"] is False
    assert ball_fail_ooc["antigen_restoration_proven"] is False
    assert "2_b_all_context_match_true" in ball_fail_ooc["failed_criteria"]
    assert "3_not_out_of_context_for_ball" in ball_fail_ooc["failed_criteria"]
    assert "4_genuine_stage1_residual_category" in ball_fail_ooc["failed_criteria"]
    assert "6_stage1_emitted_in_target_true" in ball_fail_ooc["failed_criteria"]
    assert "8_no_fallback_only_as_residual" in ball_fail_ooc["failed_criteria"]

    # G. NaN and Inf fail both technical and B-ALL gates
    bad_nan_rows = [dict(good_rows[0]), {**good_rows[1], "predicted_log2_fc": float("nan")}]
    gate_fail_nan = evaluate_phase9_pilot_go_no_go_gate(
        pilot_rows=bad_nan_rows,
        hw_report=hw_ok,
        load_info={"dtype": "float16"},
        model_loaded=True,
    )
    assert gate_fail_nan["passed"] is False
    assert gate_fail_nan["decision"] == "NO_GO_STOP_AT_PILOT"
    assert "4_all_predictions_finite" in gate_fail_nan["failed_criteria"]

    bad_inf_rows = [dict(good_rows[0]), {**good_rows[1], "predicted_expression": float("inf")}]
    gate_fail_inf = evaluate_phase9_pilot_go_no_go_gate(
        pilot_rows=bad_inf_rows,
        hw_report=hw_ok,
        load_info={"dtype": "float16"},
        model_loaded=True,
    )
    assert gate_fail_inf["passed"] is False
    assert "4_all_predictions_finite" in gate_fail_inf["failed_criteria"]

    # H. Missing columns do not raise exceptions and never produce a false pass
    missing_col_rows = [{k: v for k, v in r.items() if k != "predicted_expression"} for r in good_rows]
    gate_missing_col = evaluate_phase9_pilot_go_no_go_gate(
        pilot_rows=missing_col_rows,
        hw_report=hw_ok,
        load_info={"dtype": "float16"},
        model_loaded=True,
    )
    assert gate_missing_col["passed"] is False
    assert "4_all_predictions_finite" in gate_missing_col["failed_criteria"]

    gate_missing_status = evaluate_phase9_pilot_go_no_go_gate(
        pilot_rows=[{"target_antigen": "CD19"}],
        hw_report=hw_ok,
        load_info={"dtype": "float16"},
        model_loaded=True,
    )
    assert gate_missing_status["passed"] is False
    assert gate_missing_status["decision"] == "NO_GO_STOP_AT_PILOT"

    # I. Existing duplicate-record and VRAM checks continue to work
    dup_rows = [dict(good_rows[0]), dict(good_rows[0]), dict(good_rows[1])]
    gate_dup = evaluate_phase9_pilot_go_no_go_gate(
        pilot_rows=dup_rows,
        hw_report=hw_ok,
        load_info={"dtype": "float16"},
        model_loaded=True,
    )
    assert gate_dup["passed"] is False
    assert "6_no_duplicate_or_fabricated_records" in gate_dup["failed_criteria"]

    bad_vram_rows = [dict(good_rows[0]), {**good_rows[1], "gpu_vram_peak_gb": 15.1}]
    gate_fail_vram = evaluate_phase9_pilot_go_no_go_gate(
        pilot_rows=bad_vram_rows,
        hw_report=hw_ok,
        load_info={"dtype": "float16"},
        model_loaded=True,
    )
    assert gate_fail_vram["passed"] is False
    assert "7_vram_within_free_tier_limit" in gate_fail_vram["failed_criteria"]


def test_ball_prediction_eligibility_gate_fail_closed_matrix() -> None:
    valid_ball_row = {
        "perturbation_id": "HYPOTHETICAL_BALL_PILOT",
        "target_antigen": "CD19",
        "execution_status": "executed",
        "b_all_context_match": True,
        "is_out_of_context_for_ball": False,
        "prediction_category": "genuine_stage1_residual_prediction",
        "prediction_mode": "stage1_residual_deg",
        "stage1_emitted_in_target": True,
        "mean_global_fallback_used": False,
        "predicted_expression": 2.4,
        "predicted_log2_fc": 0.35,
        "cd19_in_source_prompt": True,
    }
    ok = evaluate_phase9_ball_prediction_eligibility_gate(pilot_rows=[valid_ball_row], target_antigen="CD19")
    assert ok["passed"] is True
    assert ok["decision"] == "ELIGIBLE_FOR_BALL_CONTEXT_REVIEW"
    # Even when eligible, biological validation and antigen restoration remain False
    assert ok["experimental_validation_proven"] is False
    assert ok["antigen_restoration_proven"] is False

    # C. Missing b_all_context_match fails closed
    no_ctx = {k: v for k, v in valid_ball_row.items() if k != "b_all_context_match"}
    r_c = evaluate_phase9_ball_prediction_eligibility_gate(pilot_rows=[no_ctx], target_antigen="CD19")
    assert r_c["passed"] is False
    assert "2_b_all_context_match_true" in r_c["failed_criteria"]

    # D. is_out_of_context_for_ball=True fails closed
    r_d = evaluate_phase9_ball_prediction_eligibility_gate(
        pilot_rows=[{**valid_ball_row, "is_out_of_context_for_ball": True}], target_antigen="CD19"
    )
    assert r_d["passed"] is False
    assert "3_not_out_of_context_for_ball" in r_d["failed_criteria"]

    # E. mean_global_fallback_only fails closed (and sneaky fallback_used=True mislabeled as genuine fails too)
    r_e1 = evaluate_phase9_ball_prediction_eligibility_gate(
        pilot_rows=[{**valid_ball_row, "prediction_category": "mean_global_fallback_only"}], target_antigen="CD19"
    )
    assert r_e1["passed"] is False
    assert "4_genuine_stage1_residual_category" in r_e1["failed_criteria"]
    assert "8_no_fallback_only_as_residual" in r_e1["failed_criteria"]

    r_e2 = evaluate_phase9_ball_prediction_eligibility_gate(
        pilot_rows=[{**valid_ball_row, "mean_global_fallback_used": True}], target_antigen="CD19"
    )
    assert r_e2["passed"] is False
    assert "8_no_fallback_only_as_residual" in r_e2["failed_criteria"]

    # F. stage1_emitted_in_target != True fails closed
    r_f = evaluate_phase9_ball_prediction_eligibility_gate(
        pilot_rows=[{**valid_ball_row, "stage1_emitted_in_target": False}], target_antigen="CD19"
    )
    assert r_f["passed"] is False
    assert "6_stage1_emitted_in_target_true" in r_f["failed_criteria"]

    # G. NaN and Inf fail closed
    for bad_val in (float("nan"), float("inf"), float("-inf")):
        r_g = evaluate_phase9_ball_prediction_eligibility_gate(
            pilot_rows=[{**valid_ball_row, "predicted_log2_fc": bad_val}], target_antigen="CD19"
        )
        assert r_g["passed"] is False
        assert "5_predictions_finite" in r_g["failed_criteria"]

    # H. Empty rows and missing columns never raise exceptions and never false-pass
    r_empty = evaluate_phase9_ball_prediction_eligibility_gate(pilot_rows=[], target_antigen="CD19")
    assert r_empty["passed"] is False
    assert r_empty["decision"] == "NOT_ELIGIBLE_FOR_BALL_PREDICTION"

    r_cols = evaluate_phase9_ball_prediction_eligibility_gate(pilot_rows=[{"foo": "bar"}], target_antigen="CD19")
    assert r_cols["passed"] is False
    assert len(r_cols["failed_criteria"]) == 8

    # Missing visibility column fails closed
    no_vis = {k: v for k, v in valid_ball_row.items() if k != "cd19_in_source_prompt"}
    r_vis = evaluate_phase9_ball_prediction_eligibility_gate(pilot_rows=[no_vis], target_antigen="CD19")
    assert r_vis["passed"] is False
    assert "7_target_visibility_recorded" in r_vis["failed_criteria"]


def test_offline_phase9_inference_preserves_nan_and_blocks_download(tmp_path: Path) -> None:
    iso_cfg = _isolated_reports_settings(tmp_path)
    res = run_phase9_cellgemma_inference(
        settings=iso_cfg,
        execute_model=False,
        allow_model_download=False,
        query_live_hf=False,
        fetch_decoder_jsons=False,
        checkpoint_dir=tmp_path / "ckpt",
        run_visibility_audit=False,
    )
    df = res["predictions_df"]
    assert len(df) == 78
    assert res["weights_downloaded"] is False
    assert res["model_loaded"] is False
    assert res["cellgemma_inference_executed"] is False
    assert res["cloud_execution_status"] == "deferred"
    assert res["genuine_residual_prediction_rows"] == 0
    assert res["mean_global_fallback_rows"] == 0
    assert df["predicted_log2_fc"].isna().all()
    assert df["predicted_expression"].isna().all()
    assert not (df["prediction_category"] == "genuine_stage1_residual_prediction").any()


def test_ingested_cloud_csv_classification_dedup_and_dual_track_pipeline(tmp_path: Path) -> None:
    iso_cfg = _isolated_reports_settings(tmp_path)
    p7_sample = pd.read_csv(iso_cfg.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv")

    # Synthetic regression fixture: verifies classification/dedup/validation math ONLY in isolated tmp_path
    synth_rows = []
    genes = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]
    for idx, ag in enumerate(genes):
        synth_rows.append(
            {
                "perturbation_id": "CRISPR_KD_ZNF143_jurkat",
                "experiment_stage": "pilot",
                "perturbation_target": "ZNF143",
                "target_antigen": ag,
                "execution_status": "executed",
                "prediction_mode": "residual_plus_mean_global",
                "stage1_emitted_in_target": True,
                "stage1_parsed_deg_count": 12,
                "predicted_log2_fc": -0.5 + 0.1 * idx,
                "predicted_expression": 1.2 + 0.1 * idx,
                "gpu_vram_peak_gb": 11.8,
                "cd19_in_source_prompt": True,
                "decoder": "jurkat",
                "b_all_context_match": False,
            }
        )
    # Duplicate skipped row appended AFTER genuine residual must NOT overwrite genuine residual
    synth_rows.append({**synth_rows[0], "execution_status": "skipped_hardware", "prediction_mode": "not_executed", "stage1_emitted_in_target": False})

    # Second synthetic pilot using fallback ONLY (must stay excluded from strict residual track)
    for idx, ag in enumerate(genes):
        synth_rows.append(
            {
                "perturbation_id": "DRUG_Panobinostat_tahoe",
                "experiment_stage": "pilot",
                "perturbation_target": "Panobinostat",
                "target_antigen": ag,
                "execution_status": "executed",
                "prediction_mode": "mean_global_fallback",
                "stage1_emitted_in_target": False,
                "stage1_parsed_deg_count": 8,
                "predicted_log2_fc": 0.05 * (idx - 2),
                "predicted_expression": 0.9,
                "gpu_vram_peak_gb": 11.9,
                "cd19_in_source_prompt": True,
                "decoder": "tahoe",
                "b_all_context_match": False,
            }
        )

    classified = _classify_ingested_rows(pd.DataFrame(synth_rows))
    assert len(classified) == 12
    assert int((classified["prediction_category"] == "genuine_stage1_residual_prediction").sum()) == 6
    assert int((classified["prediction_category"] == "mean_global_fallback_only").sum()) == 6

    val_res = validate_phase9_predictions_against_ball(
        cellgemma_predictions_df=classified,
        sample_level_ball_df=p7_sample,
        settings=iso_cfg,
    )
    vdf = val_res["validation_df"]
    strict_pano = vdf[
        (vdf["validation_track"] == "strict_genuine_residual_only") & (vdf["perturbation_id"] == "DRUG_Panobinostat_tahoe")
    ].iloc[0]
    assert strict_pano["evaluation_status"] == "no_genuine_stage1_residuals_in_track"
    assert pd.isna(strict_pano["spearman_r"])

    full_pano = vdf[
        (vdf["validation_track"] == "full_output_including_fallback") & (vdf["perturbation_id"] == "DRUG_Panobinostat_tahoe")
    ].iloc[0]
    assert full_pano["evaluation_status"] == "evaluated_out_of_context"
    assert int(full_pano["n_matched_observations"]) >= 4
    assert np.isfinite(float(full_pano["spearman_r"]))

    ing_csv = tmp_path / "cloud_ingested.csv"
    pd.DataFrame(synth_rows).to_csv(ing_csv, index=False)
    pipe_res = run_phase9_pipeline(
        settings=iso_cfg,
        execute_model=False,
        query_live_hf=False,
        fetch_decoder_jsons=False,
        create_zip=False,
        ingest_predictions_csv=ing_csv,
        run_visibility_audit=False,
    )
    assert pipe_res["manifest"]["genuine_residual_prediction_rows"] == 6
    assert pipe_res["manifest"]["mean_global_fallback_rows"] == 6
    assert (pipe_res["six_pillar_df"]["phase9_index"] <= 0.70).all()
    assert not bool(pipe_res["six_pillar_df"]["surface_protein_restoration_proven"].any())

    ag_mats = build_phase9_six_antigen_matrices(settings=iso_cfg, cellgemma_predictions_df=pd.DataFrame())
    assert set(ag_mats["antigen_matrix_df"]["antigen_symbol"]) == {"CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"}
    six_zero = compute_phase9_six_pillar_ranking(
        settings=iso_cfg,
        cellgemma_predictions_df=pd.DataFrame(),
        validation_df=pd.DataFrame(),
    )
    assert six_zero["gene_symbol"].head(6).tolist() == ["PAX5", "EBF1", "BTK", "ZNF143", "PRDX1", "IKZF1"]
    assert float(six_zero.iloc[0]["phase9_index"]) == pytest.approx(0.6926, abs=1e-4)
    assert (six_zero["phase9_index"] <= 0.70).all()
    assert not bool(six_zero["surface_protein_restoration_proven"].any())


def test_phase9_artifacts_tradeoffs_and_ranking_integrity() -> None:
    cfg = get_settings()
    p9_dir = cfg.reports_dir / "phase9"
    required = [
        "phase9_manifest.json",
        "phase9_runtime_report.json",
        "phase9_decoder_compatibility.json",
        "phase9_pilot_gate.json",
        "phase9_cellgemma_manifest.json",
        "phase9_cellgemma_predictions.csv",
        "phase9_stage1_emission_summary.csv",
        "phase9_prediction_validation.csv",
        "phase9_six_antigen_tradeoffs.csv",
        "phase9_antigen_evidence_matrix.csv",
        "phase9_six_pillar_comparison.csv",
        "phase9_wetlab_validation_plan.md",
        "phase9_summary.md",
        "phase9_reproducibility_report.md",
        "figures/phase9_execution_and_tradeoff_summary.png",
    ]
    for rel in required:
        assert (p9_dir / rel).exists(), f"Missing Phase 9 artifact: {rel}"

    tr_df = pd.read_csv(p9_dir / "phase9_six_antigen_tradeoffs.csv")
    mi2_cd22 = tr_df[(tr_df["dataset_accession"] == "GSE221273") & (tr_df["secondary_antigen"] == "CD22")].iloc[0]
    assert mi2_cd22["tradeoff_classification"] == "COLLATERAL_ESCAPE_RISK"
    assert bool(mi2_cd22["surface_protein_verified"]) is False
    assert bool(mi2_cd22["clinical_or_killing_claim_allowed"]) is False

    dec_cd276 = tr_df[
        (tr_df["dataset_accession"] == "GSE212591")
        & (tr_df["contrast"].str.contains("Decitabine"))
        & (tr_df["secondary_antigen"] == "CD276")
    ].iloc[0]
    assert dec_cd276["tradeoff_classification"] == "CHECKPOINT_CD276_INDUCTION_RISK"

    mat_df = pd.read_csv(p9_dir / "phase9_antigen_evidence_matrix.csv")
    assert set(mat_df["antigen_symbol"]) == {"CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"}
    assert not bool(mat_df["drug_induced_surface_restoration_proven"].any())

    man = json.loads((p9_dir / "phase9_manifest.json").read_text(encoding="utf-8"))
    assert man["model_revision"] == PINNED_CELLGEMMA_REVISION
    assert man["status_classification"]["wet_lab_surface_restoration_and_cart_killing"] == "not_executed"


def test_phase9_notebooks_zero_emojis_and_valid_syntax() -> None:
    cfg = get_settings()
    for nb_name in ("phase9_colab.ipynb", "phase9_kaggle.ipynb"):
        nb_p = cfg.project_root / "notebooks" / nb_name
        raw = nb_p.read_text(encoding="utf-8")
        assert not EMOJI_PATTERN.search(raw), f"Emoji detected in {nb_name}"
        nb = json.loads(raw)
        code_src = "\n".join("".join(c.get("source", [])) for c in nb["cells"] if c.get("cell_type") == "code")
        assert "PINNED_CELLGEMMA_REVISION" in code_src
        assert "run_phase9_pipeline" in code_src
        for c in nb["cells"]:
            if c.get("cell_type") == "code":
                src = "".join(c.get("source", []))
                cleaned = "\n".join(line for line in src.splitlines() if not line.strip().startswith("!"))
                ast.parse(cleaned)

    scan_paths = [
        cfg.project_root / "config" / "phase9_config.yaml",
        cfg.project_root / "src" / "pillars" / "phase9_execution.py",
        cfg.project_root / "src" / "validation" / "phase9_validation_and_ranking.py",
        cfg.project_root / "src" / "visualization" / "phase9_views.py",
        cfg.project_root / "docs" / "phase9_research_report.md",
        cfg.project_root / "dashboard" / "pages" / "phase9_overview_pilot_page.py",
        cfg.project_root / "dashboard" / "pages" / "phase9_validation_tradeoffs_page.py",
        cfg.project_root / "dashboard" / "pages" / "phase9_ranking_and_repro_page.py",
    ]
    for p in scan_paths:
        assert not EMOJI_PATTERN.search(p.read_text(encoding="utf-8")), f"Emoji found in {p}"


def test_phase9_streamlit_pages_and_nan_display() -> None:
    from streamlit.testing.v1 import AppTest

    cfg = get_settings()
    nan_df = pd.DataFrame([{"predicted_log2_fc": float("nan"), "predicted_expression": 1.5}])
    disp = format_nan_honest_table(nan_df)
    assert disp.iloc[0]["predicted_log2_fc"] == "NaN (not_executed)"
    assert format_phase9_status_pill("deferred") == "[DEFERRED - CLOUD GPU PENDING]"
    assert format_phase9_status_pill("not_executed") == "[NOT EXECUTED]"

    for page_rel in (
        "dashboard/pages/phase9_overview_pilot_page.py",
        "dashboard/pages/phase9_validation_tradeoffs_page.py",
        "dashboard/pages/phase9_ranking_and_repro_page.py",
    ):
        at = AppTest.from_file(str(cfg.project_root / page_rel), default_timeout=20)
        at.run()
        assert not at.exception, f"AppTest exception in {page_rel}: {at.exception}"
