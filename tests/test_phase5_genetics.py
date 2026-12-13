"""Isolated synthetic tests for Phase 5 DepMap 24Q4 Copy-Number & Alteration analyzer."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from config.settings import AppSettings
from src.genetics.depmap_cn_analyzer import run_depmap_copy_number_analysis


def _make_cn_settings(tmp_path: Path) -> AppSettings:
    for d in (
        "config",
        "docs",
        "data/raw/depmap_24q4",
        "data/processed/expression/DEPMAP_24Q4_PUBLIC",
        "data/registry",
        "reports/phase5",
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
        ncbi_tool="synthetic_cn",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=tmp_path / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=tmp_path / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=tmp_path / "data" / "registry" / "dataset_summary.md",
    )


def test_depmap_cn_streaming_deletions_and_missing_chrx_btk(tmp_path: Path):
    cfg = _make_cn_settings(tmp_path)
    raw = cfg.raw_data_dir / "depmap_24q4"

    # Synthetic Model.csv (5 Lymphoid/B-ALL + 1 Solid control)
    pd.DataFrame(
        [
            {"ModelID": "ACH-1", "CellLineName": "SYNTH_NALM6", "StrippedCellLineName": "SYNTHNALM6", "OncotreeLineage": "Lymphoid", "OncotreePrimaryDisease": "B-Lymphoblastic Leukemia/Lymphoma", "OncotreeSubtype": "B-Lymphoblastic Leukemia/Lymphoma"},
            {"ModelID": "ACH-2", "CellLineName": "SYNTH_REH", "StrippedCellLineName": "SYNTHREH", "OncotreeLineage": "Lymphoid", "OncotreePrimaryDisease": "B-Lymphoblastic Leukemia/Lymphoma", "OncotreeSubtype": "B-Lymphoblastic Leukemia/Lymphoma"},
            {"ModelID": "ACH-3", "CellLineName": "SYNTH_DEL_LINE", "StrippedCellLineName": "SYNTHDEL", "OncotreeLineage": "Lymphoid", "OncotreePrimaryDisease": "B-Lymphoblastic Leukemia/Lymphoma", "OncotreeSubtype": "B-Lymphoblastic Leukemia/Lymphoma"},
            {"ModelID": "ACH-4", "CellLineName": "SYNTH_LYM4", "StrippedCellLineName": "SYNTHLYM4", "OncotreeLineage": "Lymphoid", "OncotreePrimaryDisease": "Diffuse Large B-Cell Lymphoma", "OncotreeSubtype": "DLBCL"},
            {"ModelID": "ACH-5", "CellLineName": "SYNTH_LYM5", "StrippedCellLineName": "SYNTHLYM5", "OncotreeLineage": "Lymphoid", "OncotreePrimaryDisease": "Diffuse Large B-Cell Lymphoma", "OncotreeSubtype": "DLBCL"},
            {"ModelID": "ACH-6", "CellLineName": "SYNTH_LUNG", "StrippedCellLineName": "SYNTHLUNG", "OncotreeLineage": "Lung", "OncotreePrimaryDisease": "NSCLC", "OncotreeSubtype": "LUAD"},
        ]
    ).to_csv(raw / "Model.csv", index=False)

    # Synthetic OmicsAbsoluteCNGene.csv (omits BTK on chrX intentionally to verify missing preservation)
    pd.DataFrame(
        [
            {"": "ACH-1", "CD19 (930)": 2.0, "PAX5 (5079)": 2.0, "CD22 (933)": 2.0, "UNRELATED (1)": 3.0},
            {"": "ACH-2", "CD19 (930)": 2.0, "PAX5 (5079)": 1.0, "CD22 (933)": 2.0, "UNRELATED (1)": 2.0},
            {"": "ACH-3", "CD19 (930)": 0.2, "PAX5 (5079)": 0.3, "CD22 (933)": 1.0, "UNRELATED (1)": 2.0},
            {"": "ACH-4", "CD19 (930)": 2.0, "PAX5 (5079)": 2.0, "CD22 (933)": 2.0, "UNRELATED (1)": 2.0},
            {"": "ACH-5", "CD19 (930)": 3.0, "PAX5 (5079)": 2.5, "CD22 (933)": 2.0, "UNRELATED (1)": 2.0},
            {"": "ACH-6", "CD19 (930)": 2.0, "PAX5 (5079)": 2.0, "CD22 (933)": 2.0, "UNRELATED (1)": 2.0},
        ]
    ).to_csv(raw / "OmicsAbsoluteCNGene.csv", index=False)

    # Matching synthetic RNA expression
    expr = pd.DataFrame(
        {
            "ACH-1": [7.0, 6.5, 6.0],
            "ACH-2": [6.8, 3.5, 6.2],
            "ACH-3": [0.2, 0.4, 4.1],
            "ACH-4": [6.9, 6.7, 5.9],
            "ACH-5": [7.5, 7.2, 6.1],
        },
        index=["CD19", "PAX5", "CD22"],
    )
    expr.to_parquet(cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "normalized_expression.parquet")

    # Synthetic damaging mutations
    pd.DataFrame(
        [{"": "ACH-3", "CD19 (930)": 1, "PAX5 (5079)": 0}]
    ).to_csv(raw / "OmicsSomaticMutationsMatrixDamaging.csv", index=False)

    res = run_depmap_copy_number_analysis(settings=cfg, allow_download=False)
    sdf = res["summary_df"].set_index("gene_symbol")

    # BTK absent from matrix -> cn_measured_in_depmap_abs must be False and median CN must be NaN (never 0.0!)
    assert bool(sdf.loc["BTK", "cn_measured_in_depmap_abs"]) is False
    assert np.isnan(sdf.loc["BTK", "lymphoid_median_abs_cn"])

    # CD19 deep deletion + mutation counted accurately
    assert int(sdf.loc["CD19", "b_all_deep_del_lt_0_5"]) == 1
    assert int(sdf.loc["CD19", "b_all_damaging_mutations"]) == 1
    assert sdf.loc["PAX5", "lymphoid_cn_vs_rna_spearman_r"] > 0.7
    assert (cfg.reports_dir / "phase5" / "phase5_copy_number_report.md").exists()
