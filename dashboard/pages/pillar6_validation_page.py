"""Page 9: Pillar 6 Independent Validation, Sample-Size Power & Leakage Audit."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase4_views import (
    load_phase4_csv,
    render_csv_download,
    render_phase4_status_banner,
)


def render_page() -> None:
    st.title("Pillar 6: Independent Validation & Anti-Leakage Audit")
    st.caption(
        "Evaluates cross-cohort reproducibility, directional agreement across independent human & cell-line datasets, "
        "cell-level vs donor-level independence, and CellGemma training-data overlap."
    )
    render_phase4_status_banner()

    cohort_df, err1 = load_phase4_csv("pillar6_cohort_independence_audit.csv")
    val_df, err2 = load_phase4_csv("pillar6_validation.csv")

    st.subheader("Cohort Independence, Effective Sample Size & Overlap Audit")
    if err1:
        st.warning(err1)
    elif cohort_df is not None:
        st.dataframe(cohort_df, width="stretch", hide_index=True)
        render_csv_download(cohort_df, "pillar6_cohort_independence_audit.csv", label="Download Cohort Audit CSV")

    st.subheader("Candidate Independent Replication Summary")
    if err2:
        st.warning(err2)
    elif val_df is not None:
        st.dataframe(val_df, width="stretch", hide_index=True)
        render_csv_download(val_df, "pillar6_validation.csv", label="Download Validation CSV")


render_page()
