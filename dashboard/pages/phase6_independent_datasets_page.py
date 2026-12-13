"""Phase 6 Independent Dataset Comparison page."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase6_views import (
    load_phase6_csv,
    render_p6_csv_download,
    render_phase6_status_banner,
)

st.title("Phase 6: Independent B-ALL Dataset Expansion & Quality Audit")
st.caption("Tracks newly added B-ALL RNA/AbSeq cohorts, anti-leakage independence, and datasets excluded due to quality/size constraints.")

render_phase6_status_banner()
cdf, err = load_phase6_csv("phase6_independent_datasets.csv")
if err:
    st.warning(err)
elif cdf is not None:
    st.subheader("Phase 6 Newly Audited Datasets (Showing Included vs Excluded)")
    st.dataframe(cdf, use_container_width=True)
    render_p6_csv_download(cdf, "phase6_independent_datasets.csv")

edf, _ = load_phase6_csv("phase6_ball_expanded_contrasts.csv")
if edf is not None and not edf.empty:
    st.subheader("Combined Phase 5 + Phase 6 B-ALL Contrasts Across 20-Gene Panel")
    cohorts = ["ALL"] + sorted(edf["dataset_accession"].dropna().unique().tolist())
    sel = st.selectbox("Filter Cohort Accession", cohorts)
    view = edf if sel == "ALL" else edf[edf["dataset_accession"] == sel]
    st.dataframe(view, use_container_width=True)
    render_p6_csv_download(view, "phase6_ball_expanded_contrasts.csv", "Download Expanded B-ALL Contrasts CSV")
