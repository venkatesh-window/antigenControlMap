"""Streamlit entry point for the CellGemma Antigen Control Map AI Research Platform."""

from __future__ import annotations

import sys
from pathlib import Path

import streamlit as st

PROJECT_ROOT = Path(__file__).resolve().parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from dashboard.components import (
    inject_research_css,
    load_cached_project_config,
    load_verified_registry,
    render_sidebar_status,
)
from dashboard.presentation_mode import render_presentation_mode


def main() -> None:
    """Configure dark biotechnology shell, presentation mode, and domain-grouped navigation."""
    st.set_page_config(
        page_title="CellGemma Antigen Control Map",
        layout="wide",
        initial_sidebar_state="expanded",
    )
    inject_research_css()

    if st.session_state.get("cg_presentation_mode", False):
        render_presentation_mode()
        return

    cfg = load_cached_project_config()
    registry, _ = load_verified_registry()
    render_sidebar_status(cfg, registry)

    pages = {
        "Research Overview": [
            st.Page("dashboard/home.py", title="AI Research Overview", icon=":material/home:", default=True),
            st.Page("dashboard/pages/phase51_candidate_showcase_page.py", title="Candidate Showcase & Atlas", icon=":material/biotech:"),
            st.Page("dashboard/pages/phase29_drug_prioritization_page.py", title="Phase 29 Frozen Explorer", icon=":material/leaderboard:"),
            st.Page("dashboard/pages/phase46_47_corrected_discovery_page.py", title="Phase 46-50 Unified Explorer", icon=":material/hub:"),
        ],
        "Antigen Escape Analysis": [
            st.Page("dashboard/pages/phase14_multimodal_explorer_page.py", title="P14 Escape, CITE-seq & ATAC"),
            st.Page("dashboard/pages/cd19_expression_and_de_page.py", title="CD19 Expression & DE (Phase 3)"),
            st.Page("dashboard/pages/multi_antigen_and_perturbation_page.py", title="Multi-Antigen & Perturbations"),
            st.Page("dashboard/pages/pillar1_mechanism_page.py", title="Antigen-Loss Mechanism Analysis"),
            st.Page("dashboard/pages/pillar5_escape_page.py", title="Secondary Antigen Escape"),
            st.Page("dashboard/pages/phase6_antigen_evidence_page.py", title="Antigen Restoration Evidence (P6)"),
            st.Page("dashboard/pages/phase6_secondary_tradeoffs_page.py", title="Secondary Antigen Trade-offs (P6)"),
        ],
        "CellGemma Intelligence": [
            st.Page("dashboard/pages/cellgemma_compatibility_page.py", title="CellGemma Compatibility (P1)"),
            st.Page("dashboard/pages/phase4_cellgemma_compat_page.py", title="CellGemma Compatibility (P4)"),
            st.Page("dashboard/pages/cellgemma_perturbations_page.py", title="CellGemma Perturbation Results"),
            st.Page("dashboard/pages/phase5_cellgemma_results_page.py", title="CellGemma Inference Results (P5)"),
            st.Page("dashboard/pages/phase5_decoder_compat_page.py", title="Decoder Compatibility (P5)"),
            st.Page("dashboard/pages/phase6_cloud_execution_page.py", title="Cloud Inference Execution (P6)"),
            st.Page("dashboard/pages/phase6_prediction_validation_page.py", title="Prediction Validation (P6)"),
            st.Page("dashboard/pages/phase8_visibility_pilot_page.py", title="CD19 Visibility & Pilot (P8)"),
            st.Page("dashboard/pages/phase9_overview_pilot_page.py", title="Live Pilot Gate (P9)"),
            st.Page("dashboard/pages/phase10_feasibility_page.py", title="Cloud Feasibility & Decision (P10)"),
            st.Page("dashboard/pages/phase12_cloud_execution_page.py", title="Recovery & Cloud Execution (P12)"),
            st.Page("dashboard/pages/phase14_cellgemma_and_ranking_page.py", title="CellGemma & Two-Route (P14)"),
            st.Page("dashboard/pages/phase15_execution_and_validation_page.py", title="Preflight & Validation (P15)"),
        ],
        "Drug Discovery": [
            st.Page("dashboard/pages/drug_discovery_page.py", title="Drug Candidate Discovery (P4)"),
            st.Page("dashboard/pages/phase5_drug_refinement_page.py", title="Refined Drug Candidates (P5)"),
            st.Page("dashboard/pages/phase6_drug_audit_page.py", title="Drug Evidence Audit (P6)"),
            st.Page("dashboard/pages/phase7_antigen_and_drugs_page.py", title="Antigen Levels & Drug Audit (P7)"),
            st.Page("dashboard/pages/regulators_and_pathways_page.py", title="Regulators & Pathways (P3)"),
            st.Page("dashboard/pages/pillar2_regulators_page.py", title="Regulator Discovery (P4)"),
        ],
        "Candidate Prioritization": [
            st.Page("dashboard/pages/integrated_ranking_page.py", title="Integrated Candidate Ranking (P4)"),
            st.Page("dashboard/pages/phase5_six_pillar_page.py", title="Six-Pillar Comparison (P5)"),
            st.Page("dashboard/pages/phase6_six_pillar_page.py", title="Updated Six-Pillar Ranking (P6)"),
            st.Page("dashboard/pages/phase7_ranking_and_repro_page.py", title="Six-Pillar Ranking & Repro (P7)"),
            st.Page("dashboard/pages/phase8_ranking_and_repro_page.py", title="Six-Pillar Ranking & Repro (P8)"),
            st.Page("dashboard/pages/phase9_ranking_and_repro_page.py", title="Six-Pillar Ranking & Repro (P9)"),
        ],
        "Scientific Evidence": [
            st.Page("dashboard/pages/dataset_discovery_page.py", title="Dataset Registry & Discovery"),
            st.Page("dashboard/pages/pillar_coverage_page.py", title="Pillar & Measurement Matrix"),
            st.Page("dashboard/pages/processed_datasets_page.py", title="Processed Datasets (P2)"),
            st.Page("dashboard/pages/cross_dataset_validation_page.py", title="Cross-Dataset Validation"),
            st.Page("dashboard/pages/pillar3_protein_page.py", title="RNA-to-Protein Validation (P4)"),
            st.Page("dashboard/pages/pillar6_validation_page.py", title="Independent Validation (P4)"),
            st.Page("dashboard/pages/phase5_b_all_validation_page.py", title="B-ALL Validation (P5)"),
            st.Page("dashboard/pages/phase6_independent_datasets_page.py", title="Independent Datasets (P6)"),
            st.Page("dashboard/pages/phase7_validation_pseudobulk_page.py", title="Pseudobulk Audit (P7)"),
            st.Page("dashboard/pages/phase8_benchmark_tradeoffs_page.py", title="Benchmark & Trade-offs (P8)"),
            st.Page("dashboard/pages/phase9_validation_tradeoffs_page.py", title="Stage 1 Emissions & Trade-offs (P9)"),
            st.Page("dashboard/pages/phase14_overview_and_datasets_page.py", title="Overview & Dataset Registry (P14)"),
        ],
        "Safety Analysis": [
            st.Page("dashboard/pages/pillar4_safety_page.py", title="Safety & Selectivity (P4)"),
            st.Page("dashboard/pages/phase5_hpa_safety_page.py", title="Expanded HPA Safety (P5)"),
            st.Page("dashboard/pages/phase5_copy_number_page.py", title="Copy-Number Alterations (P5)"),
            st.Page("dashboard/pages/phase14_safety_validation_exports_page.py", title="Safety & AntigenBench (P14)"),
        ],
        "Experimental Validation": [
            st.Page("dashboard/pages/phase5_wetlab_protocol_page.py", title="Wet-Lab Validation Readiness (P5)"),
            st.Page("dashboard/pages/cloud_runtime_page.py", title="Cloud Runtime Status (P4)"),
            st.Page("dashboard/pages/phase5_runtime_page.py", title="Live Cloud Runtime Status (P5)"),
            st.Page("dashboard/pages/phase7_cloud_pilot_page.py", title="Hardware & Pilot Tracker (P7)"),
        ],
        "Flow Cytometry & CAR-T": [
            st.Page("dashboard/pages/phase51_flow_lab_page.py", title="Flow, MESF & CAR-T Studio", icon=":material/science:"),
        ],
        "Research Reports": [
            st.Page("dashboard/pages/phase5_overview_page.py", title="Phase 5 Overview"),
            st.Page("dashboard/pages/phase6_overview_page.py", title="Phase 6 Overview"),
            st.Page("dashboard/pages/phase7_overview_page.py", title="Phase 7 Overview"),
            st.Page("dashboard/pages/phase8_overview_page.py", title="Phase 8 Overview"),
            st.Page("dashboard/pages/phase13_research_overview_page.py", title="Phase 13 Evidence Ledger"),
            st.Page("dashboard/pages/phase6_manuscript_page.py", title="Manuscript Status (P6)"),
            st.Page("dashboard/pages/phase5_reproducibility_page.py", title="Reproducibility & Limits (P5)"),
            st.Page("dashboard/pages/phase6_reproducibility_page.py", title="Reproducibility (P6)"),
            st.Page("dashboard/pages/limitations_and_sources_page.py", title="Scientific Limitations"),
        ],
    }
    nav = st.navigation(pages, position="sidebar", expanded=False)
    nav.run()


if __name__ == "__main__":
    main()
