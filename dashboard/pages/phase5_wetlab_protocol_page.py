"""Phase 5 Page 10: Proposed Future Wet-Lab Validation Readiness Protocol."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase5_views import get_phase5_dir, render_phase5_status_banner


def render_page() -> None:
    st.title("Phase 5 Wet-Lab Validation Readiness (Proposed Protocol)")
    st.caption(
        "Future laboratory verification design for collaborating researchers. No laboratory experiments "
        "were performed under the zero-budget computational scope of this repository."
    )
    render_phase5_status_banner()

    p = get_phase5_dir() / "phase5_validation_readiness.md"
    if not p.exists():
        st.warning("Missing `phase5_validation_readiness.md`. Run `python -m src.pillars.phase5_pipeline`.")
        return
    st.markdown(p.read_text(encoding="utf-8"))


render_page()
