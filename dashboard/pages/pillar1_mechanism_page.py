"""Page 4: Pillar 1 Antigen-Loss Mechanism Analysis."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase4_views import (
    load_phase4_csv,
    load_phase4_figure,
    render_csv_download,
    render_phase4_status_banner,
)


def render_page() -> None:
    st.title("Pillar 1: Antigen-Loss Mechanism Analysis")
    st.caption(
        "Evaluates 7 biological regulatory layers for CD19 loss: genetic alterations, transcriptional regulation, "
        "RNA processing/APA/splicing, RNA stability, protein processing, trafficking, and degradation."
    )
    render_phase4_status_banner()

    df, err = load_phase4_csv("pillar1_mechanism_scores.csv")
    fig = load_phase4_figure("pillar1_mechanism_layers.png")

    if err:
        st.warning(err)
        return

    if fig:
        st.image(str(fig), caption="Pillar 1 Mechanism Layer Evidence Profile", use_container_width=True)

    st.subheader("Regulatory Layer Evidence Table")
    st.dataframe(df, width="stretch", hide_index=True)
    render_csv_download(df, "pillar1_mechanism_scores.csv")

    st.info(
        "Explicit Data Limitation: DepMap copy-number file `OmicsCNGene.csv` (1.33 GB) was excluded under the "
        "free-tier 550 MB threshold; `genetic_alterations` reflects somatic damaging mutation audits only."
    )


render_page()
