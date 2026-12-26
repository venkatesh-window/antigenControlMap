"""Streamlit entry point for CellGemma Antigen Control Map (Phases 0-5)."""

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


def main() -> None:
    """Configure page layout and multipage navigation."""
    st.set_page_config(
        page_title="CellGemma Antigen Control Map",
        layout="wide",
        initial_sidebar_state="expanded",
    )
    inject_research_css()

    cfg = load_cached_project_config()
    registry, _ = load_verified_registry()
    render_sidebar_status(cfg, registry)

    pages = {
        "Baseline Research (Phases 0-3)": [
            st.Page("dashboard/home.py", title="Overview & Six Pillars", default=True),
            st.Page("dashboard/pages/dataset_discovery_page.py", title="Dataset Registry & Discovery"),
            st.Page("dashboard/pages/pillar_coverage_page.py", title="Pillar & Measurement Matrix"),
            st.Page("dashboard/pages/processed_datasets_page.py", title="Processed Datasets (Phase 2)"),
            st.Page("dashboard/pages/cd19_expression_and_de_page.py", title="CD19 Expression & DE (Phase 3)"),
            st.Page("dashboard/pages/regulators_and_pathways_page.py", title="Regulators & Pathways (Phase 3)"),
            st.Page("dashboard/pages/multi_antigen_and_perturbation_page.py", title="Multi-Antigen & Perturbations"),
            st.Page("dashboard/pages/cross_dataset_validation_page.py", title="Cross-Dataset Validation"),
            st.Page("dashboard/pages/cellgemma_compatibility_page.py", title="CellGemma Compatibility (Phase 1)"),
        ],
        "Phase 4: Cloud, CellGemma & Six Pillars": [
            st.Page("dashboard/pages/cloud_runtime_page.py", title="Cloud Execution & Runtime Status"),
            st.Page("dashboard/pages/phase4_cellgemma_compat_page.py", title="CellGemma Compatibility"),
            st.Page("dashboard/pages/cellgemma_perturbations_page.py", title="CellGemma Perturbation Results"),
            st.Page("dashboard/pages/pillar1_mechanism_page.py", title="Antigen-Loss Mechanism Analysis"),
            st.Page("dashboard/pages/pillar2_regulators_page.py", title="Regulator Discovery"),
            st.Page("dashboard/pages/pillar3_protein_page.py", title="RNA-to-Protein Validation"),
            st.Page("dashboard/pages/pillar4_safety_page.py", title="Safety and Selectivity"),
            st.Page("dashboard/pages/pillar5_escape_page.py", title="Secondary Antigen Escape"),
            st.Page("dashboard/pages/pillar6_validation_page.py", title="Independent Validation"),
            st.Page("dashboard/pages/drug_discovery_page.py", title="Drug Candidate Discovery"),
            st.Page("dashboard/pages/integrated_ranking_page.py", title="Integrated Candidate Ranking"),
            st.Page("dashboard/pages/limitations_and_sources_page.py", title="Scientific Limitations"),
        ],
        "Phase 5: Cloud GPU, Validation & Refinement": [
            st.Page("dashboard/pages/phase5_overview_page.py", title="Phase 5 Overview"),
            st.Page("dashboard/pages/phase5_runtime_page.py", title="Live Cloud Runtime Status"),
            st.Page("dashboard/pages/phase5_cellgemma_results_page.py", title="CellGemma Inference Results"),
            st.Page("dashboard/pages/phase5_decoder_compat_page.py", title="Decoder Compatibility"),
            st.Page("dashboard/pages/phase5_b_all_validation_page.py", title="B-ALL Validation"),
            st.Page("dashboard/pages/phase5_hpa_safety_page.py", title="Expanded HPA Safety Evidence"),
            st.Page("dashboard/pages/phase5_copy_number_page.py", title="Copy-Number & Genetic Alterations"),
            st.Page("dashboard/pages/phase5_drug_refinement_page.py", title="Refined Drug Candidates"),
            st.Page("dashboard/pages/phase5_six_pillar_page.py", title="Phase 5 Six-Pillar Comparison"),
            st.Page("dashboard/pages/phase5_wetlab_protocol_page.py", title="Wet-Lab Validation Readiness"),
            st.Page("dashboard/pages/phase5_reproducibility_page.py", title="Phase 5 Reproducibility & Limits"),
        ],
        "Phase 6: Translation & Independent Validation": [
            st.Page("dashboard/pages/phase6_overview_page.py", title="Phase 6 Research Overview"),
            st.Page("dashboard/pages/phase6_cloud_execution_page.py", title="Cloud Inference Execution"),
            st.Page("dashboard/pages/phase6_prediction_validation_page.py", title="CellGemma Prediction Validation"),
            st.Page("dashboard/pages/phase6_antigen_evidence_page.py", title="Antigen Restoration Evidence"),
            st.Page("dashboard/pages/phase6_secondary_tradeoffs_page.py", title="Secondary Antigen Trade-offs"),
            st.Page("dashboard/pages/phase6_drug_audit_page.py", title="Drug Evidence Audit"),
            st.Page("dashboard/pages/phase6_independent_datasets_page.py", title="Independent Dataset Comparison"),
            st.Page("dashboard/pages/phase6_six_pillar_page.py", title="Updated Six-Pillar Ranking"),
            st.Page("dashboard/pages/phase6_manuscript_page.py", title="Research Manuscript Status"),
            st.Page("dashboard/pages/phase6_reproducibility_page.py", title="Phase 6 Reproducibility"),
        ],
        "Phase 7: Cloud Execution & Evidence Closure": [
            st.Page("dashboard/pages/phase7_overview_page.py", title="Phase 7 Overview & Statuses"),
            st.Page("dashboard/pages/phase7_cloud_pilot_page.py", title="Cloud Hardware, Pilot Gate & Tracker"),
            st.Page("dashboard/pages/phase7_validation_pseudobulk_page.py", title="Pseudobulk & Pseudoreplication Audit"),
            st.Page("dashboard/pages/phase7_antigen_and_drugs_page.py", title="Antigen Levels & Drug Audit"),
            st.Page("dashboard/pages/phase7_ranking_and_repro_page.py", title="Six-Pillar Ranking & Reproducibility"),
        ],
        "Phase 8: Target Visibility & Benchmark": [
            st.Page("dashboard/pages/phase8_overview_page.py", title="Phase 8 Overview & Statuses"),
            st.Page("dashboard/pages/phase8_visibility_pilot_page.py", title="CD19 Visibility & Cloud Pilot"),
            st.Page("dashboard/pages/phase8_benchmark_tradeoffs_page.py", title="Benchmark, Concordance & Trade-Offs"),
            st.Page("dashboard/pages/phase8_ranking_and_repro_page.py", title="Six-Pillar Ranking & Repro"),
        ],
        "Phase 9: Live Pilot & Validation": [
            st.Page("dashboard/pages/phase9_overview_pilot_page.py", title="Phase 9 Overview, Hardware & Pilot Gate"),
            st.Page("dashboard/pages/phase9_validation_tradeoffs_page.py", title="Stage 1 Emissions, Validation & Trade-Offs"),
            st.Page("dashboard/pages/phase9_ranking_and_repro_page.py", title="Six-Pillar Ranking, Wet-Lab & Repro"),
        ],
        "Phase 10: Cloud Feasibility & Decision": [
            st.Page("dashboard/pages/phase10_feasibility_page.py", title="Phase 10 Preflight, Cloud Outcome & Decision"),
        ],
        "Phase 12: Recovery & Cloud Execution": [
            st.Page("dashboard/pages/phase12_cloud_execution_page.py", title="Phase 12 Recovery, Preflight & Validation"),
        ],
        "Phase 13: Research Integration & Report": [
            st.Page("dashboard/pages/phase13_research_overview_page.py", title="Phase 13 Evidence Ledger & Research Overview"),
        ],
        "Phase 14: Upgraded Multi-Modal Platform": [
            st.Page("dashboard/pages/phase14_overview_and_datasets_page.py", title="P14 Overview & Dataset Registry"),
            st.Page("dashboard/pages/phase14_multimodal_explorer_page.py", title="P14 Escape, CITE-seq & ATAC Explorer"),
            st.Page("dashboard/pages/phase14_cellgemma_and_ranking_page.py", title="P14 CellGemma, Regulators & Two-Route"),
            st.Page("dashboard/pages/phase14_safety_validation_exports_page.py", title="P14 Safety, AntigenBench & Exports"),
        ],
        "Phase 15: CellGemma Execution & Validation": [
            st.Page("dashboard/pages/phase15_execution_and_validation_page.py", title="P15 Compatibility, Preflight & Validation"),
        ],
        "Phase 29: Unified Drug Prioritization": [
            st.Page("dashboard/pages/phase29_drug_prioritization_page.py", title="Phase 29 Drug Prioritization Explorer"),
        ],
        "Phase 46-47: Corrected Drug Discovery (v2)": [
            st.Page("dashboard/pages/phase46_47_corrected_discovery_page.py", title="Phase 46-47 Corrected Discovery (v2)"),
        ],
    }
    nav = st.navigation(pages)
    nav.run()


if __name__ == "__main__":
    main()
