"""Isolated unit tests for Phase 6 strict 7-tier drug evidence audit."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from config.settings import AppSettings
from src.drug_discovery.phase6_evidence_audit import run_phase6_drug_evidence_audit


def test_phase6_strict_7_tier_drug_audit_rejects_nonsignificant_or_off_target_claims(tmp_path: Path):
    for d in ("config", "docs", "data/raw", "data/processed", "data/registry", "reports/phase5", "reports/phase6"):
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
        ncbi_tool="synthetic_p6_drug",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=tmp_path / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=tmp_path / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=tmp_path / "data" / "registry" / "dataset_summary.md",
    )

    pd.DataFrame(
        [
            {"compound_name": "Panobinostat", "is_phase5_focus_compound": True, "target_gene": "HDAC1", "approved_flag": True, "pubchem_cid": 6918837.0, "canonical_smiles": "SYNTH_PANO", "compound_role_category": "epigenetic_or_bcell_signaling_agent", "phase5_refined_score_0_to_1": 0.318, "evidence_category": "Experimental antigen-expression change (RNA only; surface protein unproven)", "safety_score_0_to_1": 0.45},
            {"compound_name": "Decitabine", "is_phase5_focus_compound": True, "target_gene": "DNMT1", "approved_flag": True, "pubchem_cid": 451668.0, "canonical_smiles": "SYNTH_DEC", "compound_role_category": "pathway_or_context_compound", "phase5_refined_score_0_to_1": 0.333, "evidence_category": "Mechanistic hypothesis", "safety_score_0_to_1": 0.45},
            {"compound_name": "TAZEMETOSTAT", "is_phase5_focus_compound": False, "target_gene": "EZH2", "approved_flag": True, "pubchem_cid": float("nan"), "canonical_smiles": float("nan"), "compound_role_category": "epigenetic_or_bcell_signaling_agent", "phase5_refined_score_0_to_1": 0.422, "evidence_category": "Mechanistic hypothesis", "safety_score_0_to_1": 0.65},
            {"compound_name": "TCDD", "is_phase5_focus_compound": False, "target_gene": "PAX5", "approved_flag": False, "pubchem_cid": 15625.0, "canonical_smiles": "SYNTH_TCDD", "compound_role_category": "toxicant_or_disqualified", "phase5_refined_score_0_to_1": 0.0, "evidence_category": "Disqualified safety concern", "safety_score_0_to_1": 0.0},
        ]
    ).to_csv(cfg.reports_dir / "phase5" / "phase5_drug_candidates.csv", index=False)

    # Panobinostat has nonsignificant CD19 (-0.09, FDR=0.88) despite positive CD22 (+0.70, FDR=0.01) -> MUST NOT get Experimental CD19 RNA increase!
    # Decitabine in synthetic test gets significant CD19 increase (+0.60, FDR=0.01) -> earns Tier 3 (Experimental CD19 RNA increase)!
    ball_df = pd.DataFrame(
        [
            {"dataset_accession": "GSE78234", "contrast": "Panobinostat_5nM_vs_Control_BALL", "gene_symbol": "CD19", "log2_fc_a_vs_b": -0.09, "adj_p_value": 0.88},
            {"dataset_accession": "GSE78234", "contrast": "Panobinostat_5nM_vs_Control_BALL", "gene_symbol": "CD22", "log2_fc_a_vs_b": 0.70, "adj_p_value": 0.01},
            {"dataset_accession": "GSE212591", "contrast": "Decitabine_72h_vs_Control_KMT2A_ALL", "gene_symbol": "CD19", "log2_fc_a_vs_b": 0.60, "adj_p_value": 0.01},
        ]
    )

    adf = run_phase6_drug_evidence_audit(expanded_ball_df=ball_df, settings=cfg)["audit_df"].set_index("compound_name")

    assert adf.loc["Panobinostat", "phase6_evidence_tier"] == "Mechanistic hypothesis"
    assert bool(adf.loc["Panobinostat", "ball_cd19_significant_increase"]) is False
    assert adf.loc["Decitabine", "phase6_evidence_tier"] == "Experimental CD19 RNA increase"
    assert adf.loc["TAZEMETOSTAT", "canonical_smiles"] == ""
    assert bool(adf.loc["TAZEMETOSTAT", "smiles_valid"]) is False
    assert adf.loc["TCDD", "phase6_evidence_tier"] == "Disqualified safety concern"
    assert float(adf.loc["TCDD", "phase6_audited_score_0_to_1"]) == 0.0
