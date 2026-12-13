"""Automated tests for Phase 3 baseline analysis modules and dashboard integration.

All test inputs use isolated synthetic fixtures under pytest tmp_path.
No real registry or Phase 3 report files are mutated by unit tests.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from config.settings import PROJECT_ROOT, AppSettings
from src.baseline.correlation_analysis import correlate_genes_with_target
from src.baseline.cross_dataset_validation import (
    evaluate_cross_dataset_replication,
    run_phase3_baseline_pipeline,
)
from src.baseline.differential_expression import compute_differential_expression_matrix
from src.baseline.pathway_analysis import run_overrepresentation_enrichment
from src.baseline.perturbation_analysis import (
    analyze_depmap_essentiality,
    analyze_gse130819_crispr_screen,
    analyze_gse191007_perturbations,
)
from src.baseline.statistical_utils import benjamini_hochberg_fdr, correlation_with_ci, two_group_comparison


def _make_synthetic_settings(tmp_path: Path) -> AppSettings:
    root = tmp_path / "synthetic_phase3"
    for sub in (
        "data/raw",
        "data/processed/antigen_states",
        "data/processed/expression/GSE191007",
        "data/processed/perturbation/GSE130819",
        "data/processed/perturbation/DEPMAP_24Q4_CRISPR",
        "data/registry",
        "docs",
        "reports/phase3/correlations",
        "reports/phase3/de_tables",
        "reports/phase3/figures",
    ):
        (root / sub).mkdir(parents=True, exist_ok=True)
    return AppSettings(
        project_root=root,
        config_path=root / "config" / "project_config.yaml",
        raw_data_dir=root / "data" / "raw",
        processed_data_dir=root / "data" / "processed",
        registry_dir=root / "data" / "registry",
        reports_dir=root / "reports",
        docs_dir=root / "docs",
        ncbi_email="test@example.org",
        ncbi_tool="synthetic_test_suite",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=root / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=root / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=root / "data" / "registry" / "dataset_summary.md",
    )


def test_statistical_utils_fdr_group_comparison_and_correlations():
    # BH FDR preserves NaNs
    pvals = np.array([0.001, 0.02, np.nan, 0.5])
    padj = benjamini_hochberg_fdr(pvals)
    assert np.isnan(padj[2])
    assert padj[0] <= padj[1] <= padj[3]

    # n >= 2 gives valid Welch p-value & Hedges' g
    res = two_group_comparison(np.array([2.0, 2.2, 1.8]), np.array([6.0, 6.2, 5.8]))
    assert res["welch_p_value"] < 0.01
    assert res["log2_fc_a_vs_b"] == pytest.approx(-4.0)
    assert res["hedges_g"] < 0.0

    # n = 1 vs 1 must NOT fabricate p-values
    res_n1 = two_group_comparison(np.array([1.0]), np.array([5.0]))
    assert res_n1["log2_fc_a_vs_b"] == pytest.approx(-4.0)
    assert np.isnan(res_n1["welch_p_value"])
    assert np.isnan(res_n1["ci95_low"])

    # Correlation ignores pairwise NaN
    corr = correlation_with_ci(
        np.array([1.0, 2.0, 3.0, 4.0, 5.0, np.nan]),
        np.array([2.0, 4.0, 6.0, 8.0, 10.0, 1.0]),
        method="spearman",
    )
    assert corr["n"] == 5
    assert corr["r"] == pytest.approx(1.0)


def test_differential_expression_and_correlation_matrices():
    expr = pd.DataFrame(
        {
            "low1": [1.0, 7.0, 5.0, 5.0],
            "low2": [1.2, 6.8, 5.1, 4.9],
            "low3": [0.8, 7.2, 4.9, 5.0],
            "high1": [6.0, 2.0, 5.0, 4.9],
            "high2": [6.2, 1.8, 5.1, 5.1],
            "high3": [5.8, 2.2, 4.9, 5.0],
        },
        index=["CD19", "SYNTH_REPRESSOR", "HOUSEKEEPING_1", "HOUSEKEEPING_2"],
    )
    de = compute_differential_expression_matrix(
        expr,
        group_a_cols=["low1", "low2", "low3"],
        group_b_cols=["high1", "high2", "high3"],
        group_a_label="CD19_low",
        group_b_label="CD19_high",
    ).set_index("gene_symbol")

    assert de.loc["CD19", "log2_fc"] == pytest.approx(-5.0)
    assert de.loc["SYNTH_REPRESSOR", "log2_fc"] == pytest.approx(5.0)
    assert de.loc["CD19", "adj_p_value"] < 0.05

    # Descriptive n=1 vs n=1 contrast preserves NaN p-values
    de_n1 = compute_differential_expression_matrix(
        expr,
        group_a_cols=["low1"],
        group_b_cols=["high1"],
        group_a_label="n1_a",
        group_b_label="n1_b",
    )
    assert de_n1["p_value"].isna().all()
    assert de_n1["adj_p_value"].isna().all()

    corr = correlate_genes_with_target(expr, target_gene="CD19", min_std=0.01).set_index("gene_symbol")
    assert corr.loc["SYNTH_REPRESSOR", "spearman_r"] < -0.9


def test_pathway_enrichment_and_perturbation_helpers(tmp_path: Path):
    # Synthetic deterministic ORA
    gene_sets = {
        "B-cell differentiation pathway": ["CD19", "PAX5", "EBF1", "CD79A", "MS4A1", "CD22"],
        "Unrelated synthetic pathway": ["SYNTH_U1", "SYNTH_U2", "SYNTH_U3", "SYNTH_U4"],
    }
    bg = ["CD19", "PAX5", "EBF1", "CD79A", "MS4A1", "CD22"] + [f"BG_{i}" for i in range(40)]
    res = run_overrepresentation_enrichment(
        ["CD19", "PAX5", "EBF1", "CD79A", "MS4A1"],
        gene_sets=gene_sets,
        background=bg,
        source_database="SYNTH_DB",
        analysis_label="synth_sig",
        dataset_accession="SYNTH_DS",
        top_n=10,
    )
    assert not res.empty
    assert res.iloc[0]["pathway_name"] == "B-cell differentiation pathway"
    assert bool(res.iloc[0]["domain_relevant_topic"]) is True

    # Perturbation analysis on isolated synthetic files
    cfg = _make_synthetic_settings(tmp_path)
    p191 = pd.DataFrame(
        {
            "R1": [6.0, 5.0],
            "R2": [6.2, 5.1],
            "N1": [7.8, 5.2],
            "N2": [8.0, 5.0],
        },
        index=["CD19", "NUDT21"],
    )
    p191.to_parquet(cfg.processed_data_dir / "expression" / "GSE191007" / "normalized_expression.parquet")
    pd.DataFrame(
        {
            "sample_id": ["R1", "R2", "N1", "N2"],
            "cell_type_or_line": ["NALM6"] * 4,
            "perturbation_target": ["ROSA26 (control)", "ROSA26 (control)", "NUDT21", "NUDT21"],
        }
    ).to_csv(cfg.processed_data_dir / "expression" / "GSE191007" / "sample_metadata.csv", index=False)

    pert_res = analyze_gse191007_perturbations(cfg)
    assert not pert_res.empty
    assert (pert_res["target_antigen"] == "CD19").any()
    assert float(pert_res.iloc[0]["log2_fc_a_vs_b"]) > 1.5

    # GSE130819 synthetic summary
    pd.DataFrame(
        {
            "gene_symbol": ["CD19", "PAX5"],
            "n_sgrnas": [4, 4],
            "median_log2fc_car19_vs_ntd": [3.1, 0.2],
        }
    ).to_csv(cfg.processed_data_dir / "perturbation" / "GSE130819" / "GSE130819_short_term_gene_effects.csv", index=False)
    scr = analyze_gse130819_crispr_screen(cfg)
    assert "CD19" in set(scr["gene_symbol"])

    # DepMap essentiality synthetic summary
    pd.DataFrame({"ACH-1": [-0.8, 0.1], "ACH-2": [-0.7, -0.1]}, index=["SRSF3", "CD19"]).to_parquet(
        cfg.processed_data_dir / "perturbation" / "DEPMAP_24Q4_CRISPR" / "depmap_crispr_gene_effect.parquet"
    )
    pd.DataFrame(
        {
            "sample_id": ["ACH-1", "ACH-2"],
            "is_b_all_or_b_lymphoma": [True, False],
            "is_lymphoid_lineage": [True, False],
        }
    ).to_csv(cfg.processed_data_dir / "perturbation" / "DEPMAP_24Q4_CRISPR" / "depmap_crispr_model_metadata.csv", index=False)
    ess = analyze_depmap_essentiality(cfg)
    srsf3 = ess[ess["gene_symbol"] == "SRSF3"].iloc[0]
    assert bool(srsf3["pan_essential_flag"]) is True


def test_cross_dataset_validation_and_phase2_guard(tmp_path: Path):
    cfg = _make_synthetic_settings(tmp_path)

    # Guard: Phase 3 pipeline must fail cleanly if Phase 2 manifest does not exist
    with pytest.raises(FileNotFoundError, match="Phase 2 manifest"):
        run_phase3_baseline_pipeline(cfg)

    # Synthetic pairwise rank consistency check
    genes = ["CD19"] + [f"SYNTH_{i}" for i in range(30)]
    rs = np.linspace(0.9, -0.9, len(genes))
    df_corr = pd.DataFrame(
        {
            "gene_symbol": genes,
            "n_samples": [25] * len(genes),
            "spearman_r": rs,
            "p_value": [0.001 if abs(r) > 0.4 else 0.5 for r in rs],
            "adj_p_value": [0.01 if abs(r) > 0.4 else 0.6 for r in rs],
        }
    )
    df_corr.to_csv(cfg.reports_dir / "phase3" / "correlations" / "GSE153670_cd19_spearman_correlations.csv", index=False)
    df_corr.to_csv(cfg.reports_dir / "phase3" / "correlations" / "DEPMAP_lymphoid_cd19_spearman_correlations.csv", index=False)
    (cfg.processed_data_dir / "phase2_pipeline_manifest.json").write_text(json.dumps({"ok": True}), encoding="utf-8")

    pair_df, reg_df, evid_df = evaluate_cross_dataset_replication(cfg)
    assert len(pair_df) == 1
    assert float(pair_df.iloc[0]["rank_consistency_spearman_rho"]) == pytest.approx(1.0)
    assert not reg_df.empty
    assert "1_observational_rna_evidence" in evid_df.columns
    assert "5_surface_protein_evidence" in evid_df.columns


def test_all_streamlit_pages_render_phase2_and_phase3():
    from streamlit.testing.v1 import AppTest

    all_pages = [
        "app.py",
        "dashboard/home.py",
        "dashboard/pages/dataset_discovery_page.py",
        "dashboard/pages/pillar_coverage_page.py",
        "dashboard/pages/processed_datasets_page.py",
        "dashboard/pages/cd19_expression_and_de_page.py",
        "dashboard/pages/regulators_and_pathways_page.py",
        "dashboard/pages/multi_antigen_and_perturbation_page.py",
        "dashboard/pages/cross_dataset_validation_page.py",
        "dashboard/pages/cellgemma_compatibility_page.py",
        "dashboard/pages/limitations_and_sources_page.py",
    ]
    for page_path in all_pages:
        at = AppTest.from_file(str(PROJECT_ROOT / page_path), default_timeout=20)
        at.run()
        assert not at.exception, f"Unhandled Streamlit exception in {page_path}: {at.exception}"
