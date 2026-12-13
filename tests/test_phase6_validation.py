"""Isolated synthetic tests for Phase 6 B-ALL dataset expansion, decimal audit, AbSeq, trade-offs & UI."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from config.settings import PROJECT_ROOT, AppSettings
from src.validation.phase6_prediction_validation import (
    run_phase6_independent_ball_analyses,
    validate_cellgemma_predictions_against_ball,
)


def _isolated_val_cfg(tmp_path: Path) -> AppSettings:
    for d in (
        "config",
        "docs",
        "data/raw/geo/phase6",
        "data/processed",
        "data/registry",
        "reports/phase3",
        "reports/phase5",
        "reports/phase6/figures",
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
        ncbi_tool="synthetic_p6_val",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=tmp_path / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=tmp_path / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=tmp_path / "data" / "registry" / "dataset_summary.md",
    )


def test_phase6_decimal_corruption_abseq_and_divergent_tradeoffs(tmp_path: Path):
    cfg = _isolated_val_cfg(tmp_path)
    raw = cfg.raw_data_dir / "geo" / "phase6"

    # Synthetic corrupted GSE169152 multi-dot FPKM matrix -> must be audited & rejected
    with gzip.open(raw / "GSE169152_fpkm_genename.txt.gz", "wt", encoding="utf-8") as fh:
        fh.write("gene_id\tN6_Ctr_1\tN6_Ibr_1\n")
        fh.write("ENSG00000177455\t698.099.751\t833.201.037\n")

    # Synthetic GSE212591 with divergent CD19 (UP) vs CD22 (DOWN) under Decitabine
    with gzip.open(raw / "GSE212591_tmm_counts.txt.gz", "wt", encoding="utf-8") as fh:
        fh.write("gene\tCL1_C1\tCL1_C2\tCL1_AZ1\tCL1_AZ2\tCL1_DE1\tCL1_DE2\n")
        fh.write("CD19\t5.0\t5.2\t5.1\t5.3\t8.0\t8.2\n")
        fh.write("CD22\t7.0\t7.2\t7.0\t6.8\t4.0\t4.2\n")
        fh.write("MS4A1\t4.0\t4.1\t4.0\t4.0\t4.0\t4.1\n")

    # Synthetic BD AbSeq CITE-seq (M72) with strong RNA-to-Surface CD19 correlation
    with gzip.open(raw / "GSM9104967_ALL-CR-72_RSEC_MolsPerCell.csv.gz", "wt", encoding="utf-8") as fh:
        fh.write("## BD Rhapsody Synthetic Fixture\n")
        fh.write("Cell_Index,CD19:SJ25C1|CD19|AHS0030|pAbO,CD22|CD22|AHS0195|pAbO,CD19,CD22,PAX5\n")
        for idx in range(30):
            fh.write(f"{100+idx},{idx*5},{30-idx},{idx*2},{max(0, 15-idx//2)},{idx}\n")

    res = run_phase6_independent_ball_analyses(settings=cfg, allow_download=False)
    assert res["gse169152_audit"]["corrupted"] is True
    tr_df = res["tradeoffs_df"]
    dec_22 = tr_df[(tr_df["contrast"] == "Decitabine_72h_vs_Control_KMT2A_ALL") & (tr_df["secondary_antigen"] == "CD22")].iloc[0]
    assert dec_22["tradeoff_pattern"] == "DIVERGENT_CD19_UP_SEC_DOWN"

    ab_df = res["abseq_df"]
    r_cd19 = ab_df[ab_df["rna_gene"] == "CD19"]["spearman_r"].iloc[0]
    assert r_cd19 > 0.9


def test_phase6_prediction_validation_honesty_and_correlation(tmp_path: Path):
    cfg = _isolated_val_cfg(tmp_path)
    exp_df = pd.DataFrame(
        [
            {"dataset_accession": "GSE78234", "contrast": "Panobinostat_5nM_vs_Control_BALL", "gene_symbol": g, "log2_fc_a_vs_b": val, "adj_p_value": 0.04}
            for g, val in [("CD19", -0.5), ("CD22", 0.3), ("MS4A1", 0.9), ("CD79A", -0.2), ("CD72", -0.4), ("CD276", -0.1)]
        ]
    )

    # Case 1: unexecuted CellGemma -> must report not_executed + NaN metrics
    empty_cg = pd.DataFrame(
        [{"perturbation_id": "DRUG_Panobinostat_tahoe", "target_antigen": "CD19", "execution_status": "skipped_hardware", "predicted_log2_fc": np.nan}]
    )
    v_unexec = validate_cellgemma_predictions_against_ball(cellgemma_predictions_df=empty_cg, ball_contrasts_df=exp_df, settings=cfg)["validation_df"]
    r0 = v_unexec[v_unexec["perturbation_id"] == "DRUG_Panobinostat_tahoe"].iloc[0]
    assert r0["evaluation_status"] == "not_executed"
    assert np.isnan(r0["spearman_r"])

    # Case 2: synthetic executed rows across 6 paired antigens -> exact metrics
    mock_cg = pd.DataFrame(
        [
            {"perturbation_id": "DRUG_Panobinostat_tahoe", "target_antigen": g, "execution_status": "executed", "predicted_log2_fc": val}
            for g, val in [("CD19", -0.4), ("CD22", 0.2), ("MS4A1", 0.8), ("CD79A", -0.1), ("CD72", -0.3), ("CD276", -0.2)]
        ]
    )
    v_exec = validate_cellgemma_predictions_against_ball(cellgemma_predictions_df=mock_cg, ball_contrasts_df=exp_df, settings=cfg)["validation_df"]
    r1 = v_exec[v_exec["perturbation_id"] == "DRUG_Panobinostat_tahoe"].iloc[0]
    assert r1["evaluation_status"] == "evaluated_out_of_context"
    assert r1["direction_agreement"] == pytest.approx(1.0)
    assert r1["spearman_r"] > 0.85


def test_phase6_streamlit_pages_and_zero_emoji_rule():
    from streamlit.testing.v1 import AppTest

    pages = [
        "app.py",
        "dashboard/pages/phase6_overview_page.py",
        "dashboard/pages/phase6_cloud_execution_page.py",
        "dashboard/pages/phase6_prediction_validation_page.py",
        "dashboard/pages/phase6_antigen_evidence_page.py",
        "dashboard/pages/phase6_secondary_tradeoffs_page.py",
        "dashboard/pages/phase6_drug_audit_page.py",
        "dashboard/pages/phase6_independent_datasets_page.py",
        "dashboard/pages/phase6_six_pillar_page.py",
        "dashboard/pages/phase6_manuscript_page.py",
        "dashboard/pages/phase6_reproducibility_page.py",
    ]
    for rel in pages:
        at = AppTest.from_file(str(PROJECT_ROOT / rel), default_timeout=20)
        at.run()
        assert not at.exception, f"Unhandled Streamlit error in {rel}: {at.exception}"

    targets = (
        list((PROJECT_ROOT / "dashboard" / "pages").rglob("phase6*.py"))
        + [
            PROJECT_ROOT / "src" / "validation" / "phase6_prediction_validation.py",
            PROJECT_ROOT / "src" / "drug_discovery" / "phase6_evidence_audit.py",
            PROJECT_ROOT / "src" / "pillars" / "phase6_consolidation.py",
            PROJECT_ROOT / "src" / "visualization" / "phase6_views.py",
            PROJECT_ROOT / "docs" / "phase6_references.md",
            PROJECT_ROOT / "docs" / "phase6_supplementary_methods.md",
            PROJECT_ROOT / "docs" / "phase6_research_manuscript.md",
        ]
    )
    for f in targets:
        if f.exists():
            txt = f.read_text(encoding="utf-8")
            bad = [ch for ch in txt if 0x1F300 <= ord(ch) <= 0x1FAFF]
            assert not bad, f"Unexpected emoji {bad!r} in {f}"
