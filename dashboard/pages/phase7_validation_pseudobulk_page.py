"""Phase 7 Sample-Level B-ALL Validation, Pseudoreplication Audit & Prediction Validation."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase7_views import (
    load_phase7_csv,
    load_phase7_figure,
    render_p7_csv_download,
    render_phase7_status_banner,
)


def main() -> None:
    st.title("Phase 7 Pseudobulk B-ALL Validation & Pseudoreplication Audit")
    render_phase7_status_banner()

    pred_val, _ = load_phase7_csv("phase7_prediction_validation.csv")
    audit_df, _ = load_phase7_csv("phase7_pseudoreplication_audit.csv")
    sample_df, _ = load_phase7_csv("phase7_sample_level_ball_validation.csv")
    cd44_df, _ = load_phase7_csv("phase7_gse302493_cd44_sorted_validation.csv")
    f_forest = load_phase7_figure("phase7_sample_level_ball_forest.png")
    f_cd44 = load_phase7_figure("phase7_gse302493_cd44_pdx.png")

    st.subheader("CellGemma Predictions vs. Non-Pseudoreplicated B-ALL Benchmarks")
    if pred_val is not None:
        st.dataframe(pred_val, use_container_width=True, hide_index=True)
        render_p7_csv_download(pred_val, "phase7_prediction_validation.csv")

    if f_forest is not None:
        st.image(str(f_forest), caption="Sample-level / pseudobulk CD19 RNA log2FC with 95% CIs (excluding single-experiment GSE176418).")

    st.subheader("Cohort Replication Unit & Pseudoreplication Register")
    if audit_df is not None:
        st.dataframe(audit_df, use_container_width=True, hide_index=True)
        render_p7_csv_download(audit_df, "phase7_pseudoreplication_audit.csv")

    st.subheader("Newly Mined `GSE302493` Paired PDX Mice (`CD44-pos` vs `CD44-neg`, n=3 Mice)")
    if f_cd44 is not None:
        st.image(str(f_cd44), caption="Paired Mouse 60/62/63 CD44+ quiescent/stem-like vs CD44- BCP-ALL blasts.")
    if cd44_df is not None:
        st.dataframe(cd44_df, use_container_width=True, hide_index=True)
        render_p7_csv_download(cd44_df, "phase7_gse302493_cd44_sorted_validation.csv")

    if sample_df is not None:
        st.subheader("Complete Sample-Level / Pseudobulk B-ALL Contrast Table")
        acc_opts = ["ALL"] + sorted(sample_df["dataset_accession"].dropna().unique().tolist())
        sel = st.selectbox("Filter Cohort", acc_opts, key="p7_cohort_flt")
        view = sample_df if sel == "ALL" else sample_df[sample_df["dataset_accession"] == sel]
        st.dataframe(view, use_container_width=True, hide_index=True)
        render_p7_csv_download(view, "phase7_sample_level_ball_validation.csv")


main()
