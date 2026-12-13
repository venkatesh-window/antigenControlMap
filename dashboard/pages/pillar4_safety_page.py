"""Page 7: Pillar 4 Biological Safety and Healthy-Tissue Selectivity."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase4_views import (
    load_phase4_csv,
    load_phase4_figure,
    render_csv_download,
    render_phase4_status_banner,
)


def render_page() -> None:
    st.title("Pillar 4: Biological Safety & Selectivity Screening")
    st.caption(
        "Combines Human Protein Atlas (50 normal tissues RNA, T/NK vs B-cell immune RNA, normal IHC) "
        "with DepMap Chronos essentiality and KO DEG footprint."
    )
    render_phase4_status_banner()

    df, err = load_phase4_csv("pillar4_safety_selectivity.csv")
    fig = load_phase4_figure("pillar4_safety_vs_efficacy_scatter.png")

    if fig:
        st.image(str(fig), caption="Regulator Evidence vs Preclinical Selectivity Score", use_container_width=True)

    if err or df is None:
        st.warning(err)
        return

    st.dataframe(df, width="stretch", hide_index=True)
    render_csv_download(df, "pillar4_safety_selectivity.csv")

    st.info(
        "Non-Clinical Disclaimer: Preclinical HPA normal-tissue restriction and DepMap Chronos essentiality identify "
        "on-target/off-tumor and essentiality hazards; they are NOT clinical toxicology validation."
    )


render_page()
