"""Streamlit entry point for the simplified Antigen Control Map platform (six main sections)."""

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
    """Configure minimal dark shell, presentation mode, and six primary navigation sections."""
    st.set_page_config(
        page_title="Antigen Control Map",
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

    pages = [
        st.Page("dashboard/home.py", title="Overview", icon=":material/home:", default=True),
        st.Page("dashboard/pages/antigen_analysis_page.py", title="Antigen Analysis", icon=":material/biotech:"),
        st.Page("dashboard/pages/drug_discovery_hub_page.py", title="Drug Discovery", icon=":material/medication:"),
        st.Page("dashboard/pages/safety_evidence_page.py", title="Safety & Evidence", icon=":material/verified_user:"),
        st.Page("dashboard/pages/experiments_page.py", title="Experiments", icon=":material/science:"),
        st.Page("dashboard/pages/reports_page.py", title="Reports", icon=":material/description:"),
    ]
    nav = st.navigation(pages, position="sidebar")
    nav.run()


if __name__ == "__main__":
    main()
