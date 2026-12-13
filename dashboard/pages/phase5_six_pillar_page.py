"""Phase 5 Page 9: Phase 5 vs Phase 4 Six-Pillar Comparison."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase5_views import (
    get_phase5_dir,
    load_phase5_csv,
    render_p5_csv_download,
    render_phase5_status_banner,
)


def render_page() -> None:
    st.title("Phase 5 Six-Pillar Comparison (vs. Phase 4)")
    st.caption(
        "Tracks explicit score and rank deltas caused by replacing 9 missing HPA defaults with real 20-gene HPA data, "
        "adding DepMap Absolute CN, and incorporating GSE225754 / GSE78234 / GSE34880 / GSE304223."
    )
    render_phase5_status_banner()

    df, err = load_phase5_csv("phase5_six_pillar_scores.csv")
    if err or df is None:
        st.warning(err)
    else:
        st.dataframe(df, width="stretch", hide_index=True)
        render_p5_csv_download(df, "phase5_six_pillar_scores.csv")

    md_p = get_phase5_dir() / "phase5_six_pillar_comparison.md"
    if md_p.exists():
        st.markdown("---")
        st.markdown(md_p.read_text(encoding="utf-8"))


render_page()
