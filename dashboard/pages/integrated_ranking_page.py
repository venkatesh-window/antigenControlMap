"""Page 11: Integrated Six-Pillar Candidate Ranking & Weight Sensitivity Analysis."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase4_views import (
    get_phase4_dir,
    load_phase4_csv,
    load_phase4_figure,
    render_csv_download,
    render_phase4_status_banner,
)


def render_page() -> None:
    st.title("Integrated Six-Pillar Candidate Ranking")
    st.caption(
        "Transparent composite prioritization combining Pillars 1-6, essentiality/safety penalties, "
        "missing-evidence handling, surface-restoration capping (<= 0.70), and multi-preset sensitivity analysis."
    )
    render_phase4_status_banner()

    rank_df, err1 = load_phase4_csv("integrated_candidate_ranking.csv")
    ps_df, _ = load_phase4_csv("pillar_summary.csv")
    sens_df, err2 = load_phase4_csv("scoring_sensitivity_analysis.csv")
    fig = load_phase4_figure("integrated_six_pillar_heatmap.png")

    if fig:
        st.image(str(fig), caption="Integrated Six-Pillar Evidence Heatmap (Surface-Cap <= 0.70)", use_container_width=True)

    st.subheader("Candidate Priority Index (`integrated_candidate_ranking.csv`)")
    if err1 or rank_df is None:
        st.warning(err1)
    else:
        p5_only = st.checkbox("Highlight Priority 5 Regulators Only", value=False)
        view = rank_df[rank_df["is_priority_five"] == True] if p5_only else rank_df  # noqa: E712
        st.dataframe(view, width="stretch", hide_index=True)
        render_csv_download(view, "integrated_candidate_ranking.csv")

    if ps_df is not None:
        st.subheader("Six-Pillar Execution & Limitation Summary")
        st.dataframe(ps_df, width="stretch", hide_index=True)

    st.subheader("Scoring Weight Sensitivity Analysis (`scoring_sensitivity_analysis.csv`)")
    if err2 or sens_df is None:
        st.info(err2 or "Sensitivity table unavailable.")
    else:
        st.dataframe(sens_df, width="stretch", hide_index=True)
        render_csv_download(sens_df, "scoring_sensitivity_analysis.csv", label="Download Sensitivity CSV")

    meth_p = get_phase4_dir() / "scoring_methodology.md"
    if meth_p.exists():
        with st.expander("Scoring Methodology & Mathematical Caps"):
            st.markdown(meth_p.read_text(encoding="utf-8"))


render_page()
