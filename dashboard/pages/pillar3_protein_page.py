"""Page 6: Pillar 3 RNA-to-Protein Validation."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase4_views import (
    load_phase4_csv,
    load_phase4_figure,
    render_csv_download,
    render_phase4_status_banner,
)


def render_page() -> None:
    st.title("Pillar 3: RNA-to-Protein Validation (Strictly Stratified)")
    st.caption(
        "Audits Level A (RNA), Level B (CCLE total whole-cell lysate proteomics), and Level C "
        "(PXD016800 B-cell surface N-glycoproteome + HPA subcellular topology) separately."
    )
    render_phase4_status_banner()

    df, err = load_phase4_csv("pillar3_protein_validation.csv")
    fig = load_phase4_figure("pillar3_rna_total_surface_audit.png")

    if fig:
        st.image(str(fig), caption="Total Lysate Proteomics vs Cell-Surface Detection", use_container_width=True)

    if err or df is None:
        st.warning(err)
        return

    roles = sorted(df["biological_role"].dropna().unique().tolist())
    sel_roles = st.multiselect("Filter Biological Role", roles, default=roles)
    view = df[df["biological_role"].isin(sel_roles)]

    st.dataframe(view, width="stretch", hide_index=True)
    render_csv_download(view, "pillar3_protein_validation.csv")

    st.warning(
        "Notice `rna_to_surface_restoration_proven = False` across all regulators: "
        "public datasets do not yet include paired post-perturbation quantitative surface CD19 flow/biotinylation measurements."
    )


render_page()
