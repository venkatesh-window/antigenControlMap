"""Streamlit entry point for CellGemma Antigen Control Map (Phases 0-3)."""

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

    pages = [
        st.Page("dashboard/home.py", title="Overview & Six Pillars", default=True),
        st.Page("dashboard/pages/dataset_discovery_page.py", title="Dataset Registry & Discovery"),
        st.Page("dashboard/pages/pillar_coverage_page.py", title="Pillar & Measurement Matrix"),
        st.Page("dashboard/pages/processed_datasets_page.py", title="Processed Datasets (Phase 2)"),
        st.Page("dashboard/pages/cd19_expression_and_de_page.py", title="CD19 Expression & DE (Phase 3)"),
        st.Page("dashboard/pages/regulators_and_pathways_page.py", title="Regulators & Pathways (Phase 3)"),
        st.Page("dashboard/pages/multi_antigen_and_perturbation_page.py", title="Multi-Antigen & Perturbations"),
        st.Page("dashboard/pages/cross_dataset_validation_page.py", title="Cross-Dataset Validation"),
        st.Page("dashboard/pages/cellgemma_compatibility_page.py", title="CellGemma Compatibility"),
        st.Page("dashboard/pages/limitations_and_sources_page.py", title="Sources & Scientific Limits"),
    ]
    nav = st.navigation(pages)
    nav.run()


if __name__ == "__main__":
    main()
