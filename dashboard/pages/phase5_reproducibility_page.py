"""Phase 5 Page 11: Reproducibility Manifest, Execution Log, and Scientific Limitations."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase5_views import (
    get_phase5_dir,
    load_phase5_json,
    render_phase5_status_banner,
)


def render_page() -> None:
    st.title("Phase 5 Reproducibility & Scientific Limitations")
    st.caption("Displays full execution provenance, missing-data disclosures, and strict biological boundaries.")
    render_phase5_status_banner()

    manifest, err = load_phase5_json("phase5_manifest.json")
    if err or not manifest:
        st.warning(err or "Manifest missing.")
    else:
        st.subheader("Known Limitations & Missing Data (`phase5_manifest.json`)")
        for item in manifest.get("known_limitations", []):
            st.markdown(f"- {item}")
        st.markdown("**Missing Data Disclosed:**")
        for m in manifest.get("missing_data", []):
            st.markdown(f"- {m}")

        with st.expander("Full Phase 5 JSON Manifest"):
            st.json(manifest)

    log_p = get_phase5_dir() / "phase5_execution_log.md"
    if log_p.exists():
        st.subheader("Execution Log")
        st.markdown(log_p.read_text(encoding="utf-8"))


render_page()
