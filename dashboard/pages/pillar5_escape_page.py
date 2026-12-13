"""Page 8: Pillar 5 Secondary Antigen Escape & Multi-Antigen Co-Regulation."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase4_views import (
    load_phase4_csv,
    render_csv_download,
    render_phase4_status_banner,
)


def render_page() -> None:
    st.title("Pillar 5: Secondary Antigen Escape Analysis")
    st.caption(
        "Tracks CD22, MS4A1/CD20, CD79A, CD72, and CD276 expression correlations, surface proteomics coverage, "
        "and multi-antigen divergence after genetic perturbations."
    )
    render_phase4_status_banner()

    panel_df, err1 = load_phase4_csv("pillar5_antigen_panel.csv")
    esc_df, err2 = load_phase4_csv("pillar5_secondary_escape.csv")

    st.subheader("Secondary Antigen Reference Panel (`CD19, CD22, MS4A1, CD79A, CD72, CD276`)")
    if err1:
        st.warning(err1)
    elif panel_df is not None:
        st.dataframe(panel_df, width="stretch", hide_index=True)
        render_csv_download(panel_df, "pillar5_antigen_panel.csv", label="Download Antigen Panel CSV")

    st.subheader("Candidate Perturbation Secondary-Antigen Preservation Scores")
    if err2:
        st.warning(err2)
    elif esc_df is not None:
        show_div = st.checkbox("Filter to Antigen-Switching / Divergence Flagged Candidates", value=False)
        view = esc_df[esc_df["antigen_switching_or_divergence_flag"] == True] if show_div else esc_df  # noqa: E712
        st.dataframe(view, width="stretch", hide_index=True)
        render_csv_download(view, "pillar5_secondary_escape.csv", label="Download Secondary Escape CSV")

    st.info(
        "Important Biological Caveat: In GSE191007 BCP-ALL lines, ZNF143 knockout reduces CD19 and MS4A1 RNA while increasing "
        "CD22 and CD79A RNA, underscoring that restoring one target does not automatically stabilize alternative antigens."
    )


render_page()
