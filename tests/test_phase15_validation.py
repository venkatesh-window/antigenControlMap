"""Automated tests for Phase 15 compatibility, preflight, ingestion, validation, ablations & honesty."""

from __future__ import annotations

import json
from pathlib import Path
import re
import zipfile

import numpy as np
import pandas as pd
import pytest

from config.settings import get_settings
from src.cellgemma.phase15_preflight import ingest_phase15_cloud_bundle
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION
from src.pillars.phase15_drug_route_comparison import run_monte_carlo_random_baseline
from src.validation.phase15_prediction_validation import (
    compute_regression_and_direction_metrics,
    compute_seed_stability,
)

EMOJI_RE = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")


def test_phase15_compatibility_and_no_b_all_decoder() -> None:
    cfg = get_settings()
    rep = cfg.reports_dir / "phase15"
    comp = json.loads((rep / "phase15_compatibility_audit.json").read_text(encoding="utf-8"))
    assert comp["pinned_revision"] == PINNED_CELLGEMMA_REVISION
    assert comp["b_all_decoder_exists"] is False
    assert comp["live_repo"]["decoder_count"] == 13
    assert comp["safetensors_memory_breakdown"]["estimated_4bit_nf4_static_gib"] == pytest.approx(9.071, abs=0.01)
    assert comp["kg_sentences_audit"]["panel_genes_present"] == 22

    dec_df = pd.read_csv(rep / "phase15_decoder_tensor_audit.csv")
    assert len(dec_df) == 13
    assert (~dec_df["is_b_all_matched"]).all()
    l1000 = dec_df[dec_df["decoder"] == "l1000"].iloc[0]
    assert "CD276" in str(l1000["missing_panel_antigens"])
    assert "EBF1" in str(l1000["missing_panel_regulators"])
    assert "SPPL3" in str(l1000["missing_panel_regulators"])

    gene_df = pd.read_csv(rep / "phase15_gene_token_compatibility.csv")
    assert len(gene_df) == 22
    assert bool(gene_df.loc[gene_df["gene_symbol"] == "CD19", "gse153670_jurkat_top1000"].iloc[0]) is True
    assert bool(gene_df.loc[gene_df["gene_symbol"] == "CD19", "gse153670_tahoe_top1000"].iloc[0]) is True


def test_phase15_local_preflight_blocks_safely_and_preserves_nan() -> None:
    cfg = get_settings()
    rep = cfg.reports_dir / "phase15"
    pf = json.loads((rep / "phase15_local_preflight_log.json").read_text(encoding="utf-8"))
    assert pf["weights_downloaded"] is False
    assert pf["preflight_feasible"] is False
    assert len(pf["blockers"]) >= 1

    man = json.loads((rep / "phase15_inference_manifest.json").read_text(encoding="utf-8"))
    assert man["execution_status"] == "NOT EXECUTED"
    assert man["pilots_executed"] == 0
    assert man["non_null_predictions"] == 0

    pdf = pd.read_csv(rep / "phase15_pilot_predictions.csv")
    assert len(pdf) == 14  # 2 pilots x 7 antigens
    assert pdf["predicted_expression"].isna().all()
    assert pdf["predicted_log2_fc"].isna().all()
    assert (~pdf["b_all_decoder_match"]).all()


def test_phase15_ingestion_validator_accepts_clean_and_rejects_fabricated(tmp_path: Path) -> None:
    # 1. Clean temporary ZIP fixture (isolated in tmp_path, never touches reports/phase15/)
    clean_csv = tmp_path / "phase15_pilot_predictions.csv"
    clean_df = pd.DataFrame([
        {
            "perturbation_id": "CRISPR_KD_ZNF143_jurkat",
            "target_antigen": "CD19",
            "decoder": "jurkat",
            "model_revision": PINNED_CELLGEMMA_REVISION,
            "execution_status": "executed",
            "prediction_category": "genuine_stage1_residual_prediction",
            "mean_global_fallback_used": False,
            "b_all_decoder_match": True,  # Intentionally wrong; validator must override to False
            "predicted_expression": 2.1,
            "predicted_log2_fc": -0.4,
            "random_seed": 42,
        },
        # Duplicate row should be deduplicated
        {
            "perturbation_id": "CRISPR_KD_ZNF143_jurkat",
            "target_antigen": "CD19",
            "decoder": "jurkat",
            "model_revision": PINNED_CELLGEMMA_REVISION,
            "execution_status": "executed",
            "prediction_category": "genuine_stage1_residual_prediction",
            "mean_global_fallback_used": False,
            "b_all_decoder_match": True,
            "predicted_expression": 2.1,
            "predicted_log2_fc": -0.4,
            "random_seed": 42,
        },
    ])
    clean_df.to_csv(clean_csv, index=False)
    zpath = tmp_path / "bundle.zip"
    with zipfile.ZipFile(zpath, "w") as zf:
        zf.write(clean_csv, arcname="phase15_pilot_predictions.csv")

    res = ingest_phase15_cloud_bundle(zpath, write_outputs=False)
    assert res["summary"]["dedup_removed_rows"] == 1
    assert res["summary"]["retained_rows"] == 1
    assert bool(res["cleaned_df"]["b_all_decoder_match"].iloc[0]) is False

    # 2. Reject mean_global_fallback masquerading as genuine residual
    bad_fb = clean_df.iloc[[0]].copy()
    bad_fb["mean_global_fallback_used"] = True
    bad_fb_p = tmp_path / "bad_fb.csv"
    bad_fb.to_csv(bad_fb_p, index=False)
    with pytest.raises(ValueError, match="mean_global_fallback_used"):
        ingest_phase15_cloud_bundle(bad_fb_p, write_outputs=False)

    # 3. Reject wrong model revision
    bad_rev = clean_df.iloc[[0]].copy()
    bad_rev["model_revision"] = "0000000000000000"
    bad_rev_p = tmp_path / "bad_rev.csv"
    bad_rev.to_csv(bad_rev_p, index=False)
    with pytest.raises(ValueError, match="Revision mismatch"):
        ingest_phase15_cloud_bundle(bad_rev_p, write_outputs=False)


def test_phase15_validation_metrics_and_seed_stability_math() -> None:
    m = compute_regression_and_direction_metrics(
        np.array([1.0, -2.0, 0.5, 3.0]),
        np.array([1.2, -1.8, -0.5, 2.8]),
        n_bootstrap=200,
        seed=42,
    )
    assert m["n_paired"] == 4
    assert m["mae"] == pytest.approx(0.4, abs=1e-4)
    assert m["sign_flip_count"] == 1
    assert m["directional_agreement"] == pytest.approx(0.75, abs=1e-4)
    assert np.isfinite(m["pearson_r"]) and np.isfinite(m["spearman_rho"])

    # Repeated-seed stability on isolated synthetic array
    sdf = pd.DataFrame([
        {"perturbation_id": "P1", "target_antigen": ag, "random_seed": sd, "execution_status": "executed", "predicted_log2_fc": val}
        for sd, vals in ((42, [0.1, 0.5, -0.3, 1.0]), (123, [0.12, 0.48, -0.25, 1.05]))
        for ag, val in zip(("CD19", "CD22", "MS4A1", "CD79A"), vals)
    ])
    st = compute_seed_stability(sdf)
    assert st["status"] == "evaluated"
    assert st["mean_pairwise_spearman"] == pytest.approx(1.0, abs=1e-4)

    # Empty / unexecuted metrics stay NaN
    m_empty = compute_regression_and_direction_metrics(np.array([np.nan]), np.array([1.0]))
    assert m_empty["n_paired"] == 0 and np.isnan(m_empty["mae"])


def test_phase15_drug_route_mc_baseline_and_ablation_integrity() -> None:
    cfg = get_settings()
    rep = cfg.reports_dir / "phase15"
    comp = pd.read_csv(rep / "phase15_drug_route_comparison.csv")
    assert len(comp) == 85
    assert (comp["route1_cellgemma_status"] == "NOT EXECUTED").all()
    assert comp["route1_cellgemma_direct_score"].isna().all()
    assert (~comp["validated_cd19_treatment"]).all()

    ab = pd.read_csv(rep / "phase15_drug_ablation_study.csv")
    moa_drop = ab[ab["ablation"] == "ablate_chembl_moa_differentiation"].iloc[0]
    assert moa_drop["bench_top5_hits"] == "0/3"

    mc_live = run_monte_carlo_random_baseline(21, [3, 16], n_draws=1000, seeds=(42,))
    assert mc_live["expected_hypergeom_top5"] == pytest.approx(2 * 5 / 21, abs=1e-4)

    vsum = json.loads((rep / "phase15_validation_summary.json").read_text(encoding="utf-8"))
    assert "TAHOE_100M" in vsum["pretraining_overlap_datasets_excluded"]
    assert vsum["cellgemma_validation_status"] == "NOT EXECUTED"


def test_phase15_notebooks_docs_dashboard_and_zero_emojis() -> None:
    cfg = get_settings()
    root = cfg.project_root
    for nb_name in ("phase15_colab_cellgemma_pilot.ipynb", "phase15_kaggle_cellgemma_pilot.ipynb"):
        nb = json.loads((root / "notebooks" / nb_name).read_text(encoding="utf-8"))
        assert nb["nbformat"] == 4
        all_src = "\n".join("".join(c.get("source", [])) for c in nb["cells"])
        assert "torch_dtype=" not in all_src
        assert "run_phase15_preflight" in all_src
        assert "run_phase9_cellgemma_inference" in all_src
        assert not EMOJI_RE.findall(all_src), f"Emoji found in {nb_name}"

    page = root / "dashboard" / "pages" / "phase15_execution_and_validation_page.py"
    assert page.exists()
    assert not EMOJI_RE.findall(page.read_text(encoding="utf-8"))

    # Confirm Phase 15 bio-gaps report keeps modalities separated and records ENA sizes
    gaps = json.loads((cfg.reports_dir / "phase15" / "phase15_bio_gaps_summary.json").read_text(encoding="utf-8"))
    assert gaps["ena_prjna643723_gse153697_raw_fastq"]["total_compressed_fastq_gb"] > 25.0
    wl = pd.read_csv(cfg.reports_dir / "phase15" / "phase15_wetlab_experiment_plan.csv")
    assert len(wl) == 5
