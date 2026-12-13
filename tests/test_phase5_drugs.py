"""Isolated synthetic tests for Phase 5 Drug Candidate Refinement & strict scoring rules."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from config.settings import AppSettings
from src.drug_discovery.phase5_drug_refinement import run_phase5_drug_refinement


def test_phase5_drug_refinement_enforces_honesty_caps_and_penalties(tmp_path: Path):
    for d in ("config", "docs", "data/raw/reference/drug_apis", "data/processed", "data/registry", "reports/phase4", "reports/phase5"):
        (tmp_path / d).mkdir(parents=True, exist_ok=True)
    cfg = AppSettings(
        project_root=tmp_path,
        config_path=tmp_path / "config" / "project_config.yaml",
        raw_data_dir=tmp_path / "data" / "raw",
        processed_data_dir=tmp_path / "data" / "processed",
        registry_dir=tmp_path / "data" / "registry",
        reports_dir=tmp_path / "reports",
        docs_dir=tmp_path / "docs",
        ncbi_email="synthetic@example.org",
        ncbi_tool="synthetic_drug",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=tmp_path / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=tmp_path / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=tmp_path / "data" / "registry" / "dataset_summary.md",
    )

    pd.DataFrame(
        [
            {"compound_name": "Panobinostat", "target_gene": "HDAC1", "approved_flag": True, "pubchem_cid": "6918837", "canonical_smiles": "SYNTH_PANO", "compound_role_category": "epigenetic_or_bcell_signaling_agent", "mechanism_alignment": "PLAUSIBLE_MECHANISTIC_HYPOTHESIS", "disqualified_safety_flag": False, "drug_safety_score_0_to_1": 0.45, "drug_priority_score_0_to_1": 0.362, "chembl_target_id": "", "target_pan_essential": False, "safety_and_clinical_caveat": "SYNTH"},
            {"compound_name": "Tirabrutinib", "target_gene": "BTK", "approved_flag": True, "pubchem_cid": "54755438", "canonical_smiles": "SYNTH_TIRA", "compound_role_category": "epigenetic_or_bcell_signaling_agent", "mechanism_alignment": "PLAUSIBLE_MECHANISTIC_HYPOTHESIS", "disqualified_safety_flag": False, "drug_safety_score_0_to_1": 0.45, "drug_priority_score_0_to_1": 0.357, "chembl_target_id": "", "target_pan_essential": False, "safety_and_clinical_caveat": "SYNTH"},
            {"compound_name": "TCDD", "target_gene": "PAX5", "approved_flag": False, "pubchem_cid": "15625", "canonical_smiles": "SYNTH_TCDD", "compound_role_category": "toxicant_or_disqualified", "mechanism_alignment": "DISQUALIFIED", "disqualified_safety_flag": True, "drug_safety_score_0_to_1": 0.0, "drug_priority_score_0_to_1": 0.0, "chembl_target_id": "", "target_pan_essential": False, "safety_and_clinical_caveat": "TOX"},
        ]
    ).to_csv(cfg.reports_dir / "phase4" / "drug_prioritised_candidates.csv", index=False)

    (cfg.raw_data_dir / "reference" / "drug_apis" / "pubchem_compounds_cache.json").write_text("{}", encoding="utf-8")

    hpa_df = pd.DataFrame(
        [
            {"gene_symbol": "BTK", "hpa_non_lymphoid_tissues_ge_10ntpm": 4, "hpa_t_nk_cell_max_ntpm": 2.0, "hpa_b_cell_max_ntpm": 110.0, "hpa_ihc_non_lymphoid_high_med": 3},
        ]
    )
    cn_df = pd.DataFrame(
        [
            {"gene_symbol": "BTK", "b_all_deep_del_lt_0_5": np.nan, "lymphoid_cn_vs_rna_spearman_r": np.nan},
        ]
    )
    # Experimental negative RNA shift for Panobinostat in GSE78234 B-ALL -> must decrease score honestly!
    ball_df = pd.DataFrame(
        [
            {"dataset_accession": "GSE78234", "contrast": "Panobinostat_5nM_vs_Control_BALL", "gene_symbol": "CD19", "log2_fc_a_vs_b": -0.80, "adj_p_value": 0.002},
            {"dataset_accession": "GSE78234", "contrast": "Panobinostat_5nM_vs_Control_BALL", "gene_symbol": "CD22", "log2_fc_a_vs_b": -0.50, "adj_p_value": 0.01},
        ]
    )
    p2_df = pd.DataFrame(
        [{"gene_symbol": "BTK", "pillar2_score_0_to_1": 0.19}]
    )

    res = run_phase5_drug_refinement(
        hpa_expanded_df=hpa_df,
        depmap_cn_df=cn_df,
        ball_val_df=ball_df,
        pillar2_df=p2_df,
        settings=cfg,
        refresh_pubchem=False,
    )
    cdf = res["candidates_df"].set_index("compound_name")

    assert (cdf["surface_cd19_restoration_proven"] == False).all()  # noqa: E712
    assert float(cdf.loc["TCDD", "phase5_refined_score_0_to_1"]) == 0.0
    assert "Disqualified" in cdf.loc["TCDD", "evidence_category"]
    # Negative experimental RNA shift keeps Panobinostat below BTK hypothesis & reflects GSE78234 finding cleanly
    assert cdf.loc["Panobinostat", "experimental_ball_cd19_rna_lfc"] == pytest.approx(-0.80)
    assert "Experimental antigen-expression change" in cdf.loc["Panobinostat", "evidence_category"]
    assert float(cdf.loc["Panobinostat", "phase5_refined_score_0_to_1"]) < 0.35
    assert float(cdf.loc["Tirabrutinib", "phase5_refined_score_0_to_1"]) <= 0.45
