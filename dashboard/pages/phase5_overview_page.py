"""Phase 5 Page 1: Phase 5 Overview."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase5_views import (
    get_phase5_dir,
    load_phase5_csv,
    load_phase5_figure,
    render_p5_csv_download,
    render_phase5_status_banner,
)


def render_page() -> None:
    st.title("Phase 5 Overview: B-ALL Validation, Copy Number & Candidate Refinement")
    st.caption(
        "Summarizes Phase 5 expansions while preserving all Phase 0-4 outputs: 20-gene HPA normal/immune safety, "
        "DepMap 24Q4 Absolute CN analysis, 4 independent B-ALL GEO cohorts, drug refinement, and wet-lab readiness."
    )
    render_phase5_status_banner()

    df, err = load_phase5_csv("phase5_six_pillar_scores.csv")
    fig = load_phase5_figure("phase5_vs_phase4_ranking_shift.png")
    if fig:
        st.image(str(fig), caption="Phase 4 vs. Phase 5 Candidate Index Comparison", use_container_width=True)

    if err or df is None:
        st.warning(err)
    else:
        st.subheader("Phase 5 Candidate Ranking Snapshot (Capped <= 0.70 Without Surface Proof)")
        st.dataframe(df.head(15), width="stretch", hide_index=True)
        render_p5_csv_download(df, "phase5_six_pillar_scores.csv")

    sum_p = get_phase5_dir() / "phase5_summary.md"
    if sum_p.exists():
        with st.expander("Phase 5 Executive Summary Markdown"):
            st.markdown(sum_p.read_text(encoding="utf-8"))


render_page()
