"""Phase 8 Preserved Six-Pillar Candidate Ranking & Reproducibility Metadata."""

from __future__ import annotations

import streamlit as st

from config.settings import get_settings
from src.visualization.phase8_views import (
    load_phase8_csv,
    render_p8_csv_download,
    render_phase8_status_banner,
)


def main() -> None:
    st.title("Phase 8: Preserved Six-Pillar Ranking & Reproducibility")
    render_phase8_status_banner()

    six_df, _ = load_phase8_csv("phase8_six_pillar_comparison.csv")
    if six_df is not None:
        st.subheader("Six-Pillar Candidate Ranking (Baseline Preserved Unless New Evidence)")
        st.dataframe(six_df, use_container_width=True, hide_index=True)
        render_p8_csv_download(six_df, "phase8_six_pillar_comparison.csv")

    repro_p = get_settings().reports_dir / "phase8" / "phase8_reproducibility_report.md"
    if repro_p.exists():
        st.subheader("Reproducibility & Hardware Environment")
        st.markdown(repro_p.read_text(encoding="utf-8"))


main()
