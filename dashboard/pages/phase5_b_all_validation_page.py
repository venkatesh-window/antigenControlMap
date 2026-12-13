"""Phase 5 Page 5: Independent B-ALL Validation Cohorts & Perturbation Effects."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase5_views import (
    load_phase5_csv,
    load_phase5_figure,
    render_p5_csv_download,
    render_phase5_status_banner,
)


def render_page() -> None:
    st.title("Phase 5 Independent B-ALL Validation")
    st.caption(
        "Evaluates newly discovered independent human B-ALL cohorts (`GSE225754`, `GSE78234`, `GSE34880`, `GSE304223`), "
        "strictly isolating B-ALL blasts from non-B-ALL comparators (Jurkat T-ALL, MV4 AML)."
    )
    render_phase5_status_banner()

    cat_df, _ = load_phase5_csv("phase5_b_all_cohorts_catalog.csv")
    val_df, err = load_phase5_csv("phase5_b_all_validation.csv")
    fig = load_phase5_figure("phase5_b_all_antigen_lfc_heatmap.png")

    if fig:
        st.image(str(fig), caption="Experimental RNA log2FC Across Independent B-ALL Cohorts", use_container_width=True)

    if cat_df is not None:
        st.subheader("Phase 5 B-ALL Cohort Discovery & Independence Audit")
        st.dataframe(cat_df, width="stretch", hide_index=True)
        render_p5_csv_download(cat_df, "phase5_b_all_cohorts_catalog.csv", label="Download Cohort Catalog CSV")

    if err or val_df is None:
        st.warning(err)
        return

    st.subheader("Differential Antigen & Regulator Responses in B-ALL Cohorts (RNA Only)")
    cohorts = sorted(val_df["dataset_accession"].dropna().unique().tolist())
    sel_c = st.multiselect("Filter GEO Cohort", cohorts, default=cohorts)
    only_ag = st.checkbox("Target Antigen Panel Only (`CD19, CD22, MS4A1, CD79A, CD72, CD276`)", value=True)
    view = val_df[val_df["dataset_accession"].isin(sel_c)]
    if only_ag:
        view = view[view["is_target_antigen"] == True]  # noqa: E712

    st.dataframe(view, width="stretch", hide_index=True)
    render_p5_csv_download(view, "phase5_b_all_validation.csv")


render_page()
