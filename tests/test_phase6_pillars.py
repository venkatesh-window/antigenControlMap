"""Isolated tests for Phase 6 antigen evidence separation & six-pillar sensitivity consolidation."""

from __future__ import annotations

from pathlib import Path
import shutil

import numpy as np
import pandas as pd

from config.settings import PROJECT_ROOT, AppSettings
from src.pillars.phase6_consolidation import (
    build_phase6_antigen_evidence,
    build_phase6_six_pillar_consolidation,
)


def test_phase6_antigen_level_separation_and_sensitivity_ranks(tmp_path: Path):
    for d in ("config", "docs", "data/raw", "data/processed", "data/registry", "reports/phase3", "reports/phase4", "reports/phase5", "reports/phase6"):
        (tmp_path / d).mkdir(parents=True, exist_ok=True)
    shutil.copy2(PROJECT_ROOT / "config" / "scoring_config.yaml", tmp_path / "config" / "scoring_config.yaml")

    cfg = AppSettings(
        project_root=tmp_path,
        config_path=tmp_path / "config" / "project_config.yaml",
        raw_data_dir=tmp_path / "data" / "raw",
        processed_data_dir=tmp_path / "data" / "processed",
        registry_dir=tmp_path / "data" / "registry",
        reports_dir=tmp_path / "reports",
        docs_dir=tmp_path / "docs",
        ncbi_email="synthetic@example.org",
        ncbi_tool="synthetic_p6_pil",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=tmp_path / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=tmp_path / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=tmp_path / "data" / "registry" / "dataset_summary.md",
    )

    pd.DataFrame(
        [
            {"gene_symbol": "PAX5", "is_priority_five": True, "phase4_rank": 1, "phase5_rank": 1, "phase4_index": 0.684, "phase5_index": 0.693, "p1_mech": 0.90, "p2_reg": 0.45, "p3_prot": 0.53, "p4_safety": 1.0, "p5_escape": 0.58, "p6_valid": 0.74},
            {"gene_symbol": "ZNF143", "is_priority_five": True, "phase4_rank": 3, "phase5_rank": 4, "phase4_index": 0.534, "phase5_index": 0.549, "p1_mech": 0.87, "p2_reg": 0.54, "p3_prot": 0.51, "p4_safety": 0.25, "p5_escape": 0.48, "p6_valid": 0.73},
        ]
    ).to_csv(cfg.reports_dir / "phase5" / "phase5_six_pillar_scores.csv", index=False)

    abseq_df = pd.DataFrame(
        [
            {"rna_gene": "CD19", "surface_abseq_epitope": "CD19:SJ25C1|CD19|AHS0030|pAbO", "n_cells": 50, "spearman_r": 0.55, "frac_cells_surface_gt_0": 0.88},
            {"rna_gene": "PAX5", "surface_abseq_epitope": "CD19:SJ25C1|CD19|AHS0030|pAbO", "n_cells": 50, "spearman_r": 0.40, "frac_cells_surface_gt_0": 0.88},
        ]
    )
    ball_df = pd.DataFrame(
        [
            {"dataset_accession": "GSE176418", "contrast": "CART19_vs_Tcell_Control_24h_NALM6_scRNA", "gene_symbol": "CD19", "log2_fc_a_vs_b": -0.75, "adj_p_value": 0.001},
        ]
    )
    tr_df = pd.DataFrame([{"secondary_antigen": "CD22", "tradeoff_pattern": "DIVERGENT_CD19_UP_SEC_DOWN"}])

    ag = build_phase6_antigen_evidence(settings=cfg, expanded_ball_df=ball_df, abseq_df=abseq_df, tradeoffs_df=tr_df)["antigen_df"].set_index("antigen_symbol")
    assert np.isfinite(ag.loc["CD19", "level3_gse302493_abseq_rna_surface_rho"])
    # MS4A1 not in AbSeq panel -> must remain NaN cleanly, never 0!
    assert np.isnan(ag.loc["MS4A1", "level3_gse302493_abseq_rna_surface_rho"])
    assert (ag["drug_induced_surface_restoration_proven"] == False).all()  # noqa: E712

    six = build_phase6_six_pillar_consolidation(settings=cfg, expanded_ball_df=ball_df, abseq_df=abseq_df, cg_executed=False)["comparison_df"].set_index("gene_symbol")
    assert float(six.loc["PAX5", "phase6_index"]) <= 0.70
    assert int(six.loc["PAX5", "sensitivity_min_rank"]) <= int(six.loc["PAX5", "sensitivity_max_rank"])
