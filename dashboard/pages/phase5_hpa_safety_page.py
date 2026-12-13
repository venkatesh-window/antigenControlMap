"""Phase 5 Page 6: Expanded 20-Gene Human Protein Atlas Safety Evidence."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase5_views import (
    load_phase5_csv,
    load_phase5_figure,
    render_p5_csv_download,
    render_phase5_status_banner,
)


def render_page() -> None:
    st.title("Phase 5 Expanded HPA Normal-Tissue & Immune Safety (20 Genes)")
    st.caption(
        "Expands Phase 4's 11-gene HPA export to all 20 target antigens and regulator/signaling candidates "
        "without conflating missing IHC records with absent protein."
    )
    render_phase5_status_banner()

    ev_df, err = load_phase5_csv("phase5_hpa_expanded_evidence.csv")
    imm_df, _ = load_phase5_csv("phase5_hpa_immune_expression.csv")
    fig = load_phase5_figure("phase5_hpa_20gene_selectivity.png")

    if fig:
        st.image(str(fig), caption="20-Gene Normal Non-Lymphoid Tissue Expression Breadth", use_container_width=True)

    if err or ev_df is None:
        st.warning(err)
        return

    st.subheader("Expanded 20-Gene Healthy Tissue & IHC Table")
    st.dataframe(ev_df, width="stretch", hide_index=True)
    render_p5_csv_download(ev_df, "phase5_hpa_expanded_evidence.csv", label="Download 20-Gene HPA Evidence CSV")

    if imm_df is not None:
        st.subheader("Immune Lineage Contrast (B-Cell vs. T/NK vs. Myeloid RNA)")
        st.dataframe(imm_df, width="stretch", hide_index=True)
        render_p5_csv_download(imm_df, "phase5_hpa_immune_expression.csv", label="Download Immune Summary CSV")

    st.info("Computational selectivity indicators guide hazard triage only; they do NOT represent clinical safety.")


render_page()
