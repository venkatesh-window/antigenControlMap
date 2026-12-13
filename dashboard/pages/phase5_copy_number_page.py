"""Phase 5 Page 7: DepMap Copy-Number & Genetic Alteration Analysis."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase5_views import (
    load_phase5_csv,
    load_phase5_figure,
    render_p5_csv_download,
    render_phase5_status_banner,
)


def render_page() -> None:
    st.title("Phase 5 Copy-Number & Genetic Alteration Analysis")
    st.caption(
        "Streams DepMap 24Q4 `OmicsAbsoluteCNGene.csv` (227.75 MB <= 550 MB threshold) across lymphoid and B-ALL cell lines "
        "to distinguish genomic deletion from reversible transcriptional repression."
    )
    render_phase5_status_banner()

    cn_df, err = load_phase5_csv("phase5_copy_number_summary.csv")
    alt_df, _ = load_phase5_csv("phase5_antigen_genetic_alterations.csv")
    fig = load_phase5_figure("phase5_depmap_cn_vs_rna.png")

    if fig:
        st.image(str(fig), caption="Lymphoid Copy Number vs RNA Dosage Correlation", use_container_width=True)

    if err or cn_df is None:
        st.warning(err)
        return

    st.subheader("Gene-Level Absolute Copy Number & Mutation Summary (`phase5_copy_number_summary.csv`)")
    st.dataframe(cn_df, width="stretch", hide_index=True)
    render_p5_csv_download(cn_df, "phase5_copy_number_summary.csv")

    if alt_df is not None and not alt_df.empty:
        st.subheader("Lymphoid & B-ALL Cell Lines with Focal Loss (<1.5 CN)")
        st.dataframe(alt_df, width="stretch", hide_index=True)
        render_p5_csv_download(alt_df, "phase5_antigen_genetic_alterations.csv", label="Download Alteration Events CSV")

    st.info(
        "Note: Copy-number vs expression correlation does not prove causality. `BTK` is omitted from DepMap autosomal "
        "`OmicsAbsoluteCNGene.csv` and explicitly retained as missing (`NA`)."
    )


render_page()
