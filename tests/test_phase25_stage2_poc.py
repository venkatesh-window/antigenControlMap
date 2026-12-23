"""Tests for Phase 25 leakage-free NALM6 noNK Stage 2 ExpressionDecoder POC."""

from __future__ import annotations

import hashlib
import json
import re

import numpy as np
import pandas as pd
import pytest
import torch

from config.settings import get_settings
from src.models.phase25_expression_decoder import PHASE25_FEATURE_NAMES, Phase25ExpressionDecoder
from src.validation.phase25_stage2_poc import build_fold_features_and_targets

EMOJI_RE = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")


def test_phase25_decoder_architecture_matches_cellgemma_layout() -> None:
    model = Phase25ExpressionDecoder(input_dim=12, hidden_dims=(32, 32, 32))
    assert model.state_element_count() == 2699
    assert len(PHASE25_FEATURE_NAMES) == 12
    x = torch.randn(16, 12)
    c = torch.randn(16)
    out = model(x, c)
    assert out.shape == (16,)
    assert torch.isfinite(out).all()


def test_phase25_strict_zero_held_out_leakage_invariance() -> None:
    """Corrupting the held-out target row must change ZERO training/test inputs or mean_delta_global."""
    rng = np.random.default_rng(7)
    n_targets, n_genes = 17, 50
    targets = [f"G{i}" for i in range(n_targets)]
    gene_names = np.array([f"G{i}" for i in range(n_genes)], dtype=str)
    ctrl_stats = {
        "ctrl_mean": rng.uniform(0, 2, n_genes).astype(np.float32),
        "ctrl_std": rng.uniform(0, 1, n_genes).astype(np.float32),
        "ctrl_det": rng.uniform(0, 1, n_genes).astype(np.float32),
        "ctrl_cv": rng.uniform(0, 2, n_genes).astype(np.float32),
        "ctrl_raw_umi_log1p": rng.uniform(0, 3, n_genes).astype(np.float32),
        "ctrl_rank_pct": np.linspace(0, 1, n_genes, dtype=np.float32),
        "ctrl_is_zero_var": np.zeros(n_genes, dtype=np.float32),
        "ctrl_sg_between_sd": rng.uniform(0, 0.2, n_genes).astype(np.float32),
    }
    d_orig = rng.normal(0.0, 0.1, (n_targets, n_genes)).astype(np.float32)
    d_corrupt = d_orig.copy()
    held = 5
    d_corrupt[held] = 9999.0  # Extreme corruption of held-out target!

    f_orig = build_fold_features_and_targets(
        ctrl_stats=ctrl_stats, gene_names=gene_names, targets=targets, delta_mat=d_orig, held_out_idx=held
    )
    f_corr = build_fold_features_and_targets(
        ctrl_stats=ctrl_stats, gene_names=gene_names, targets=targets, delta_mat=d_corrupt, held_out_idx=held
    )

    assert targets[held] not in f_orig["train_targets"]
    assert len(f_orig["train_targets"]) == 16
    np.testing.assert_allclose(f_orig["fold_mean_global"], f_corr["fold_mean_global"], atol=0.0, rtol=0.0)
    np.testing.assert_allclose(f_orig["x_train"], f_corr["x_train"], atol=0.0, rtol=0.0)
    np.testing.assert_allclose(f_orig["y_res_train"], f_corr["y_res_train"], atol=0.0, rtol=0.0)
    np.testing.assert_allclose(f_orig["x_test"], f_corr["x_test"], atol=0.0, rtol=0.0)


def test_phase25_deliverables_honesty_nonk_only_and_checksums() -> None:
    rep = get_settings().reports_dir / "phase25"
    for fn in (
        "phase25_methodology.md",
        "phase25_metrics.json",
        "phase25_per_target_results.csv",
        "phase25_provenance.json",
    ):
        p = rep / fn
        assert p.exists() and p.stat().st_size > 0, f"Missing {p}"
        assert not EMOJI_RE.findall(p.read_text(encoding="utf-8")), f"Emoji found in {fn}"

    prov = json.loads((rep / "phase25_provenance.json").read_text(encoding="utf-8"))
    metrics = json.loads((rep / "phase25_metrics.json").read_text(encoding="utf-8"))
    df = pd.read_csv(rep / "phase25_per_target_results.csv")

    for fn, exp_sha in prov["outputs_sha256"].items():
        assert hashlib.sha256((rep / fn).read_bytes()).hexdigest() == exp_sha

    # Strictly noNK monoculture only — 0 NK co-culture cells!
    ls = prov["leakage_safeguards"]
    assert ls["only_condition_used"] == "CROPseq_NALM6_noNK"
    assert ls["nk_coculture_cells_included"] == 0
    assert ls["held_out_target_excluded_from_mean_delta_global"] is True
    assert ls["inner_loo_used_for_training_responsiveness_features"] is True
    assert prov["data_source_meta"]["n_nonk_cells_total"] == 13881
    assert prov["data_source_meta"]["n_control_nt_cells"] == 1706

    # Scientific boundaries
    sb = prov["scientific_boundaries"]
    assert all(v is False for v in sb.values())

    # 17 folds, all finite, honest baseline comparison consistency
    assert len(df) == 17
    assert df["held_out_target"].nunique() == 17
    assert np.isfinite(df["decoder_rmse_all"]).all()
    assert metrics["n_folds"] == 17
    assert metrics["model_state_elements"] == 2699
    assert metrics["outperforms_zero_baseline_mean_rmse"] == (
        metrics["all_genes_mean"]["decoder_rmse"] < metrics["all_genes_mean"]["zero_rmse"]
    )
    assert metrics["outperforms_global_mean_baseline_mean_rmse"] == (
        metrics["all_genes_mean"]["decoder_rmse"] < metrics["all_genes_mean"]["global_mean_rmse"]
    )
    # Zero NaN/Inf leak into RMSE/MAE; verify baseline MAE ordering matches boolean flag
    assert metrics["outperforms_global_mean_baseline_mean_mae"] == (
        metrics["all_genes_mean"]["decoder_mae"] < metrics["all_genes_mean"]["global_mean_mae"]
    )
    assert metrics["all_genes_mean"]["global_mean_rmse"] == pytest.approx(
        float(df["global_mean_rmse_all"].mean()), abs=1e-5
    )
