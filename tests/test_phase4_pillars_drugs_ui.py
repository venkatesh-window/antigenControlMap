"""Isolated synthetic tests for Six Pillars, Drug Discovery, Notebooks, and Streamlit UI."""

from __future__ import annotations

import ast
import json
from pathlib import Path

import pandas as pd
import pytest

from config.settings import PROJECT_ROOT, AppSettings
from src.drug_discovery.drug_prioritisation import run_drug_discovery_pipeline
from src.pillars.integrated_scoring import run_integrated_scoring
from src.pillars.pillar1_mechanism import run_pillar1_mechanism_discovery
from src.pillars.pillar2_regulator import run_pillar2_regulator_discovery
from src.pillars.pillar3_protein_validation import run_pillar3_protein_validation
from src.pillars.pillar4_safety_selectivity import run_pillar4_safety_selectivity
from src.pillars.pillar5_secondary_escape import run_pillar5_secondary_escape
from src.pillars.pillar6_validation import run_pillar6_validation


def _make_synthetic_phase4_workspace(tmp_path: Path) -> AppSettings:
    """Create isolated SYNTHETIC research inputs so tests never touch real workspace artifacts."""
    for rel in (
        "config",
        "docs",
        "data/raw/reference/drug_apis",
        "data/raw/tahoe_100m",
        "data/processed/protein/HPA_ANTIGEN_PANEL",
        "data/processed/protein/CCLE_PROTEOMICS_2020",
        "data/processed/protein/PXD016800",
        "data/processed/expression/DEPMAP_24Q4_PUBLIC",
        "reports/phase2",
        "reports/phase3/correlations",
        "reports/phase3/de_tables",
        "reports/phase4",
    ):
        (tmp_path / rel).mkdir(parents=True, exist_ok=True)

    # Copy lightweight scoring_config.yaml for sensitivity test parity
    (tmp_path / "config" / "scoring_config.yaml").write_text(
        (PROJECT_ROOT / "config" / "scoring_config.yaml").read_text(encoding="utf-8"),
        encoding="utf-8",
    )

    cfg = AppSettings(
        project_root=tmp_path,
        config_path=tmp_path / "config" / "project_config.yaml",
        raw_data_dir=tmp_path / "data" / "raw",
        processed_data_dir=tmp_path / "data" / "processed",
        registry_dir=tmp_path / "data" / "registry",
        reports_dir=tmp_path / "reports",
        docs_dir=tmp_path / "docs",
        ncbi_email="synthetic@example.org",
        ncbi_tool="synthetic_phase4_test",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=tmp_path / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=tmp_path / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=tmp_path / "data" / "registry" / "dataset_summary.md",
    )

    p3 = cfg.reports_dir / "phase3"
    pd.DataFrame(
        [
            {
                "gene_symbol": "ZNF143",
                "evidence_type": "SYNTH_Experimental",
                "direction_of_effect": "activator_of_CD19_RNA",
                "depmap_lymphoid_cd19_spearman_r": 0.30,
                "depmap_lymphoid_cd19_fdr": 0.01,
                "gse153670_cd19_spearman_r": 0.25,
                "gse153670_cd19_fdr": 0.40,
            },
            {
                "gene_symbol": "NUDT21",
                "evidence_type": "SYNTH_Experimental",
                "direction_of_effect": "repressor_of_CD19_RNA",
                "depmap_lymphoid_cd19_spearman_r": 0.15,
                "depmap_lymphoid_cd19_fdr": 0.08,
                "gse153670_cd19_spearman_r": 0.35,
                "gse153670_cd19_fdr": 0.20,
            },
            {
                "gene_symbol": "PAX5",
                "evidence_type": "SYNTH_Correlate",
                "direction_of_effect": "positive_RNA_correlate",
                "depmap_lymphoid_cd19_spearman_r": 0.80,
                "depmap_lymphoid_cd19_fdr": 1e-10,
                "gse153670_cd19_spearman_r": 0.55,
                "gse153670_cd19_fdr": 0.04,
            },
            {
                "gene_symbol": "SRSF3",
                "evidence_type": "SYNTH_Correlate",
                "direction_of_effect": "positive_RNA_correlate",
                "depmap_lymphoid_cd19_spearman_r": 0.25,
                "depmap_lymphoid_cd19_fdr": 0.02,
                "gse153670_cd19_spearman_r": 0.40,
                "gse153670_cd19_fdr": 0.15,
            },
            {
                "gene_symbol": "SPPL3",
                "evidence_type": "SYNTH_PostTranslational",
                "direction_of_effect": "undetermined",
                "depmap_lymphoid_cd19_spearman_r": -0.05,
                "depmap_lymphoid_cd19_fdr": 0.50,
                "gse153670_cd19_spearman_r": 0.30,
                "gse153670_cd19_fdr": 0.30,
            },
        ]
    ).to_csv(p3 / "regulator_candidates.csv", index=False)

    pd.DataFrame(
        [
            {"dataset_accession": "GSE191007", "cell_context": "NALM6", "perturbation_target": "ZNF143", "target_antigen": "CD19", "log2_fc_a_vs_b": -2.1, "adj_p_value": 0.01},
            {"dataset_accession": "GSE191007", "cell_context": "NALM6", "perturbation_target": "ZNF143", "target_antigen": "CD22", "log2_fc_a_vs_b": 2.4, "adj_p_value": 0.04},
            {"dataset_accession": "GSE191007", "cell_context": "NALM6", "perturbation_target": "ZNF143", "target_antigen": "MS4A1", "log2_fc_a_vs_b": -0.5, "adj_p_value": 0.3},
            {"dataset_accession": "GSE191007", "cell_context": "NALM6", "perturbation_target": "NUDT21", "target_antigen": "CD19", "log2_fc_a_vs_b": 0.6, "adj_p_value": 0.2},
            {"dataset_accession": "GSE191007", "cell_context": "HG3", "perturbation_target": "NUDT21", "target_antigen": "CD19", "log2_fc_a_vs_b": -0.6, "adj_p_value": 0.2},
        ]
    ).to_csv(p3 / "gse191007_perturbation_effects.csv", index=False)

    pd.DataFrame(
        [
            {"gene_symbol": "ZNF143", "median_chronos_all": -0.65, "median_chronos_b_cell": -0.70, "pan_essential_flag": True},
            {"gene_symbol": "NUDT21", "median_chronos_all": -1.75, "median_chronos_b_cell": -1.80, "pan_essential_flag": True},
            {"gene_symbol": "PAX5", "median_chronos_all": -0.08, "median_chronos_b_cell": -0.60, "pan_essential_flag": False},
            {"gene_symbol": "SRSF3", "median_chronos_all": -2.55, "median_chronos_b_cell": -2.60, "pan_essential_flag": True},
            {"gene_symbol": "SPPL3", "median_chronos_all": -0.02, "median_chronos_b_cell": -0.03, "pan_essential_flag": False},
        ]
    ).to_csv(p3 / "depmap_crispr_essentiality.csv", index=False)

    pd.DataFrame(
        [
            {"screen_arm": "Nalm6_short_term_d1_CAR19_vs_NTD", "gene_symbol": "PAX5", "rank_resistance": 2, "primary_log2fc": 0.3},
            {"screen_arm": "Nalm6_short_term_d1_CAR19_vs_NTD", "gene_symbol": "SPPL3", "rank_resistance": 500, "primary_log2fc": 0.1},
        ]
    ).to_csv(p3 / "gse130819_crispr_priority_genes.csv", index=False)

    pd.DataFrame(
        [
            {
                "candidate_gene": g,
                "1_observational_rna_evidence": "SUPPORTED",
                "2_genetic_alteration_evidence": "NOT_OBSERVED",
                "3_perturbation_supported_evidence": "SUPPORTED",
                "4_total_protein_evidence": "DETECTED",
                "5_surface_protein_evidence": "MISSING_OR_INTRACELLULAR" if g == "PAX5" else "DETECTED",
                "6_independent_replication_evidence": "REPLICATED" if g in {"ZNF143", "NUDT21"} else "UNREPLICATED",
            }
            for g in ["ZNF143", "NUDT21", "PAX5", "SRSF3", "SPPL3"]
        ]
    ).to_csv(p3 / "evidence_classification.csv", index=False)

    pd.DataFrame(
        [
            {"gene_symbol": "PAX5", "spearman_r": 0.54, "p_value": 1e-5},
            {"gene_symbol": "SPPL3", "spearman_r": 0.30, "p_value": 0.02},
        ]
    ).to_csv(p3 / "correlations" / "depmap_rna_vs_ccle_total_protein_concordance.csv", index=False)

    pd.DataFrame(
        [
            {"dataset_accession": "DEPMAP_24Q4_PUBLIC", "antigen": ag, "spearman_with_cd19": 0.7 if ag != "CD276" else -0.2, "adj_p_value_with_cd19": 0.01, "n_measured": 50}
            for ag in ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]
        ]
    ).to_csv(p3 / "multi_antigen_comparison.csv", index=False)

    pd.DataFrame(
        [{"dataset_key": "GSE153670", "registry_accession": "GSE153670", "processing_status": "completed", "qc_passed": True}]
    ).to_csv(cfg.reports_dir / "phase2" / "dataset_availability.csv", index=False)
    pd.DataFrame(
        [{"dataset_accession": "GSE153670", "processed_samples": 27}]
    ).to_csv(cfg.reports_dir / "phase2" / "sample_metadata_summary.csv", index=False)

    pd.DataFrame([{"contrast_id": "GSE191007_BCPALL_sgZNF143_vs_sgROSA", "fdr_lt_0_05": 8000}]).to_csv(
        p3 / "de_tables" / "de_contrasts_summary.csv", index=False
    )

    hpa_dir = cfg.processed_data_dir / "protein" / "HPA_ANTIGEN_PANEL"
    pd.DataFrame(
        [
            {"gene_symbol": "PAX5", "uniprot_id": "Q02548", "subcellular_location": "Nucleoplasm"},
            {"gene_symbol": "ZNF143", "uniprot_id": "P52747", "subcellular_location": "Nucleoplasm"},
            {"gene_symbol": "CD19", "uniprot_id": "P15391", "subcellular_location": "Plasma membrane"},
        ]
    ).to_csv(hpa_dir / "hpa_target_gene_annotations.csv", index=False)
    pd.DataFrame(
        [
            {"Gene name": "PAX5", "Tissue": "liver", "nTPM": 0.2},
            {"Gene name": "PAX5", "Tissue": "lymph node", "nTPM": 65.0},
            {"Gene name": "NUDT21", "Tissue": "liver", "nTPM": 35.0},
        ]
    ).to_csv(hpa_dir / "hpa_tissue_rna_consensus_targets.csv", index=False)
    pd.DataFrame([{"Gene name": "PAX5", "Immune cell": "memory B-cell", "nTPM": 120.0}]).to_csv(
        hpa_dir / "hpa_immune_cell_rna_targets.csv", index=False
    )
    pd.DataFrame([{"Gene name": "PAX5", "Tissue": "liver", "Level": "Not detected"}]).to_csv(
        hpa_dir / "hpa_normal_ihc_protein_targets.csv", index=False
    )

    # Cached offline Drug API JSONs (SYNTHETIC test payloads)
    api_cache = cfg.raw_data_dir / "reference" / "drug_apis"
    (api_cache / "dgidb_interactions_cache.json").write_text(
        json.dumps(
            {
                "source": "SYNTHETIC_DGIDB_TEST",
                "http_status": 200,
                "nodes": [
                    {
                        "name": "PAX5",
                        "interactions": [
                            {
                                "interactionScore": 1.0,
                                "interactionTypes": [{"type": "binder", "directionality": None}],
                                "drug": {"name": "TCDD", "conceptId": "SYNTH_TCDD", "approved": False, "immunotherapy": False, "antiNeoplastic": False},
                                "sources": [{"sourceDbName": "SYNTH"}],
                            }
                        ],
                    },
                    {
                        "name": "ZNF143",
                        "interactions": [
                            {
                                "interactionScore": 0.8,
                                "interactionTypes": [{"type": "inhibitor", "directionality": "INHIBITORY"}],
                                "drug": {"name": "PF-477736", "conceptId": "SYNTH_PF", "approved": False, "immunotherapy": False, "antiNeoplastic": True},
                                "sources": [{"sourceDbName": "SYNTH"}],
                            }
                        ],
                    },
                    {
                        "name": "EZH2",
                        "interactions": [
                            {
                                "interactionScore": 2.5,
                                "interactionTypes": [{"type": "inhibitor", "directionality": "INHIBITORY"}],
                                "drug": {"name": "TAZEMETOSTAT", "conceptId": "SYNTH_TAZ", "approved": True, "immunotherapy": False, "antiNeoplastic": True},
                                "sources": [{"sourceDbName": "SYNTH"}],
                            }
                        ],
                    },
                    {
                        "name": "CD19",
                        "interactions": [
                            {
                                "interactionScore": 3.0,
                                "interactionTypes": [{"type": "antibody", "directionality": None}],
                                "drug": {"name": "BLINATUMOMAB", "conceptId": "SYNTH_BLINA", "approved": True, "immunotherapy": True, "antiNeoplastic": True},
                                "sources": [{"sourceDbName": "SYNTH"}],
                            }
                        ],
                    },
                ],
            }
        ),
        encoding="utf-8",
    )
    (api_cache / "pubchem_compounds_cache.json").write_text(
        json.dumps(
            {
                "TAZEMETOSTAT": {"pubchem_cid": 66558664, "canonical_smiles": "CCN", "molecular_formula": "C34H44N4O4", "pubchem_status": "resolved"},
                "PF-477736": {"pubchem_cid": 11597537, "canonical_smiles": "CNC", "molecular_formula": "C22H25N5O2", "pubchem_status": "resolved"},
            }
        ),
        encoding="utf-8",
    )
    (api_cache / "chembl_targets_cache.json").write_text(
        json.dumps({"PAX5": {"uniprot_id": "Q02548", "chembl_target_id": "CHEMBL_SYNTH_PAX5"}}),
        encoding="utf-8",
    )
    pd.DataFrame(
        [
            {"drug": "Vorinostat", "targets": "HDAC1", "moa-broad": "epigenetic", "moa-fine": "HDAC inhibitor", "human-approved": "yes", "gpt-notes-approval": "cancer", "pubchem_cid": 5311, "canonical_smiles": "O=C(CCCCCCC(=O)Nc1ccccc1)NO"}
        ]
    ).to_parquet(cfg.raw_data_dir / "tahoe_100m" / "drug_metadata.parquet")

    return cfg


def test_six_pillars_integrated_scoring_and_drug_discovery(tmp_path: Path):
    cfg = _make_synthetic_phase4_workspace(tmp_path)

    p1 = run_pillar1_mechanism_discovery(settings=cfg)
    assert "genetic_alterations" in p1["scores_df"]["mechanism_layer"].values
    assert p1["mutation_audit"]["copy_number_available"] is False

    p2 = run_pillar2_regulator_discovery(settings=cfg)
    nudt = p2["scores_df"][p2["scores_df"]["gene_symbol"] == "NUDT21"].iloc[0]
    assert bool(nudt["context_conflict_flag"]) is True
    assert float(nudt["essentiality_penalty"]) > 0.0

    p3 = run_pillar3_protein_validation(settings=cfg)
    assert (p3["scores_df"]["rna_to_surface_restoration_proven"] == False).all()  # noqa: E712

    p4 = run_pillar4_safety_selectivity(settings=cfg)
    pax_s = float(p4["scores_df"][p4["scores_df"]["gene_symbol"] == "PAX5"]["pillar4_selectivity_score_0_to_1"].iloc[0])
    srs_s = float(p4["scores_df"][p4["scores_df"]["gene_symbol"] == "SRSF3"]["pillar4_selectivity_score_0_to_1"].iloc[0])
    assert pax_s > srs_s

    p5 = run_pillar5_secondary_escape(settings=cfg)
    assert (p5["antigen_panel_df"]["antigen"] == "CD276").any()
    znf_esc = p5["scores_df"][p5["scores_df"]["gene_symbol"] == "ZNF143"].iloc[0]
    assert bool(znf_esc["antigen_switching_or_divergence_flag"]) is True

    p6 = run_pillar6_validation(settings=cfg)
    assert (p6["cohort_audit_df"]["dataset_accession"] == "GSE153697").any()

    scored = run_integrated_scoring(
        p1_result=p1, p2_result=p2, p3_result=p3, p4_result=p4, p5_result=p5, p6_result=p6, settings=cfg
    )
    # Surface cap <= 0.70 enforced cleanly when restoration is unproven
    assert (scored["ranking_df"]["integrated_priority_index_0_to_1"] <= 0.70).all()
    assert (scored["ranking_df"]["surface_restoration_cap_applied"] == True).all()  # noqa: E712
    assert len(scored["sensitivity_df"]) >= 4

    # Drug discovery rules
    drug_res = run_drug_discovery_pipeline(
        pillar2_df=p2["scores_df"],
        pillar4_df=p4["scores_df"],
        settings=cfg,
    )
    ddf = drug_res["prioritised_df"]
    tcdd = ddf[ddf["compound_name"] == "TCDD"].iloc[0]
    assert tcdd["evidence_tier"] == "DISQUALIFIED_SAFETY_HAZARD"
    assert float(tcdd["drug_priority_score_0_to_1"]) == 0.0

    blina = ddf[ddf["compound_name"] == "BLINATUMOMAB"].iloc[0]
    assert "DIRECT_SURFACE_ANTIGEN_BIOLOGIC" in blina["evidence_tier"]

    taz = ddf[ddf["compound_name"] == "TAZEMETOSTAT"].iloc[0]
    assert float(taz["drug_priority_score_0_to_1"]) <= 0.45
    assert "MECHANISTIC_HYPOTHESIS_ONLY" in taz["evidence_tier"]


def test_cloud_notebooks_valid_json_and_python_syntax():
    for rel in ("notebooks/phase4_colab.ipynb", "notebooks/phase4_kaggle.ipynb"):
        nb_path = PROJECT_ROOT / rel
        assert nb_path.exists(), f"Missing notebook {rel}"
        nb = json.loads(nb_path.read_text(encoding="utf-8"))
        assert nb["nbformat"] == 4
        cells = nb.get("cells", [])
        code_cells = [c for c in cells if c.get("cell_type") == "code"]
        assert len(code_cells) >= 6
        for idx, cell in enumerate(code_cells):
            src = "".join(cell.get("source", []))
            ast.parse(src, filename=f"{rel}#cell_{idx}")


def test_all_phase4_streamlit_pages_render_without_weight_download():
    from streamlit.testing.v1 import AppTest

    phase4_pages = [
        "app.py",
        "dashboard/home.py",
        "dashboard/pages/cloud_runtime_page.py",
        "dashboard/pages/phase4_cellgemma_compat_page.py",
        "dashboard/pages/cellgemma_perturbations_page.py",
        "dashboard/pages/pillar1_mechanism_page.py",
        "dashboard/pages/pillar2_regulators_page.py",
        "dashboard/pages/pillar3_protein_page.py",
        "dashboard/pages/pillar4_safety_page.py",
        "dashboard/pages/pillar5_escape_page.py",
        "dashboard/pages/pillar6_validation_page.py",
        "dashboard/pages/drug_discovery_page.py",
        "dashboard/pages/integrated_ranking_page.py",
        "dashboard/pages/limitations_and_sources_page.py",
    ]
    for page_path in phase4_pages:
        at = AppTest.from_file(str(PROJECT_ROOT / page_path), default_timeout=20)
        at.run()
        assert not at.exception, f"Unhandled Streamlit exception in {page_path}: {at.exception}"


def test_zero_emoji_rule_across_phase4_deliverables():
    targets = list((PROJECT_ROOT / "src" / "cloud").rglob("*.py"))
    targets += list((PROJECT_ROOT / "src" / "cellgemma").rglob("*.py"))
    targets += list((PROJECT_ROOT / "src" / "pillars").rglob("*.py"))
    targets += list((PROJECT_ROOT / "src" / "drug_discovery").rglob("*.py"))
    targets += list((PROJECT_ROOT / "dashboard").rglob("*.py"))
    targets += [
        PROJECT_ROOT / "docs" / "phase4_methodology.md",
        PROJECT_ROOT / "docs" / "cellgemma_integration.md",
        PROJECT_ROOT / "docs" / "free_cloud_execution_guide.md",
        PROJECT_ROOT / "docs" / "six_pillar_framework.md",
        PROJECT_ROOT / "docs" / "drug_prioritisation_methodology.md",
        PROJECT_ROOT / "docs" / "phase4_reproducibility.md",
    ]
    for p in targets:
        txt = p.read_text(encoding="utf-8")
        bad = [ch for ch in txt if 0x1F300 <= ord(ch) <= 0x1FAFF]
        assert not bad, f"Unexpected emoji characters {bad!r} in {p}"
