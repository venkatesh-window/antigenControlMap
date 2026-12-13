"""Phase 6 Antigen Restoration Evidence page separating Level 1 RNA, Level 2 Total Protein & Level 3 Surface Protein."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase6_views import (
    load_phase6_csv,
    load_phase6_figure,
    render_p6_csv_download,
    render_phase6_status_banner,
)

st.title("Phase 6: CD19 & Secondary Antigen Evidence (Levels 1 / 2 / 3)")
st.caption("Strictly separates Level 1 RNA, Level 2 CCLE total lysate proteomics, and Level 3 PXD016800 / GSE302493 BD AbSeq cell-surface measurements.")

render_phase6_status_banner()
ag_df, err = load_phase6_csv("phase6_antigen_evidence.csv")
if err:
    st.warning(err)
elif ag_df is not None:
    st.dataframe(ag_df, use_container_width=True)
    render_p6_csv_download(ag_df, "phase6_antigen_evidence.csv")

ab_df, _ = load_phase6_csv("phase6_abseq_surface_concordance.csv")
if ab_df is not None and not ab_df.empty:
    st.subheader("GSE302493 BCP-ALL PDX: Paired Single-Cell RNA vs. BD AbSeq Cell-Surface Epitopes")
    st.dataframe(ab_df, use_container_width=True)
    render_p6_csv_download(ab_df, "phase6_abseq_surface_concordance.csv", "Download AbSeq Surface Concordance CSV")

fig_p = load_phase6_figure("phase6_abseq_surface_vs_rna.png")
if fig_p:
    st.image(str(fig_p), caption="GSE302493 Paired Single-Cell mRNA vs Cell-Surface AbSeq Epitope Correlation")
