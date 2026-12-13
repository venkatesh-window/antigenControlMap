"""Streamlit page 6: Phase 2 Processed Dataset Explorer and Provenance."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from dashboard.components import load_verified_registry
from src.visualization.phase2_phase3_views import (
    list_antigen_state_tables,
    load_phase2_artifacts,
)


def render_page() -> None:
    st.title("Processed Dataset Explorer (Phase 2)")
    st.caption(
        "Assay-specific preprocessed matrices, quality-control metrics, biological sample annotations, "
        "and raw acquisition provenance. Missing measurements stay NaN and are never imputed as zero."
    )

    artifacts = load_phase2_artifacts()
    avail_df = artifacts["dataset_availability"]
    meta_df = artifacts["sample_metadata_summary"]
    ag_df = artifacts["antigen_availability"]
    manifest = artifacts["pipeline_manifest"]
    dl_manifest = artifacts["download_manifest"]

    if manifest is None and avail_df.empty:
        st.warning(
            "Phase 2 preprocessing outputs were not found under data/processed/ or reports/phase2/. "
            "Run `python -m src.preprocessing.preprocessing_pipeline` to generate them."
        )
        return

    if not avail_df.empty:
        completed_n = int((avail_df["processing_status"] == "completed").sum())
        qc_ok_n = int((avail_df["qc_passed"] == True).sum()) if "qc_passed" in avail_df.columns else 0  # noqa: E712
        total_samples = int(ag_df["n_samples"].sum()) if not ag_df.empty and "n_samples" in ag_df.columns else 0

        m1, m2, m3, m4 = st.columns(4)
        m1.metric("Processed Modules", f"{completed_n}/{len(avail_df)}")
        m2.metric("QC Checks Passed", f"{qc_ok_n}/{len(avail_df)}")
        m3.metric("Biological Samples / Pseudobulks", f"{total_samples:,}")
        m4.metric("Raw Manifest Files", len((dl_manifest or {}).get("files", {})))

    tab_qc, tab_ag, tab_samples, tab_dl = st.tabs(
        [
            "Dataset Availability & QC",
            "Antigen Availability Matrix",
            "Interactive Sample Explorer",
            "Raw Download Provenance",
        ]
    )

    with tab_qc:
        if not avail_df.empty:
            cats = ["All"] + sorted(avail_df["category"].dropna().astype(str).unique().tolist())
            selected_cat = st.selectbox("Filter by Assay Category", options=cats)
            view = avail_df if selected_cat == "All" else avail_df[avail_df["category"] == selected_cat]
            st.dataframe(view, width="stretch", hide_index=True)
            st.download_button(
                "Download Dataset Availability CSV",
                data=view.to_csv(index=False).encode("utf-8"),
                file_name="dataset_availability.csv",
                mime="text/csv",
            )
        if not meta_df.empty:
            st.subheader("CD19 Quantitative State Distribution by Processed Dataset")
            st.dataframe(meta_df, width="stretch", hide_index=True)

    with tab_ag:
        if ag_df.empty:
            st.info("Antigen availability matrix not yet generated.")
        else:
            st.write(
                "Sample counts below count non-missing normalized measurements per antigen. "
                "Datasets processed at single-cell or bulk RNA scale reflect RNA abundance only (not surface protein)."
            )
            st.dataframe(ag_df, width="stretch", hide_index=True)
            st.download_button(
                "Download Antigen Availability CSV",
                data=ag_df.to_csv(index=False).encode("utf-8"),
                file_name="antigen_measurement_availability.csv",
                mime="text/csv",
            )

    with tab_samples:
        state_tables = list_antigen_state_tables()
        if not state_tables:
            st.info("No processed antigen-state tables found under data/processed/antigen_states/.")
        else:
            selected_acc = st.selectbox("Select Processed Dataset", options=list(state_tables.keys()))
            sample_df = pd.read_csv(state_tables[selected_acc], low_memory=False)
            registry, _ = load_verified_registry()
            if registry is not None:
                rec = next((r for r in registry.records if r.accession == selected_acc), None)
                if rec is not None:
                    st.caption(
                        f"Source: {rec.source} | Cancer Type: {rec.cancer_type} | "
                        f"Design: {rec.experimental_design} | Limitation: {rec.limitations_and_missing_info}"
                    )

            if "cancer_type" in sample_df.columns:
                c_opts = sorted(sample_df["cancer_type"].dropna().astype(str).unique().tolist())
                if len(c_opts) > 1:
                    chosen_c = st.multiselect("Filter Cancer Context", options=c_opts, default=c_opts[:10])
                    if chosen_c:
                        sample_df = sample_df[sample_df["cancer_type"].astype(str).isin(chosen_c)]

            st.write(f"Showing **{len(sample_df):,}** biological samples / pseudobulks.")
            st.dataframe(sample_df.head(500), width="stretch", hide_index=True)
            st.download_button(
                f"Download {selected_acc} Antigen States CSV",
                data=sample_df.to_csv(index=False).encode("utf-8"),
                file_name=f"{selected_acc}_antigen_states.csv",
                mime="text/csv",
            )

    with tab_dl:
        if not dl_manifest or not dl_manifest.get("files"):
            st.info("Raw download manifest (data/raw/download_manifest.json) unavailable.")
        else:
            rows = []
            for path_key, info in sorted(dl_manifest["files"].items()):
                rows.append(
                    {
                        "Dataset": info.get("dataset_accession"),
                        "File": path_key,
                        "Status": info.get("status"),
                        "Size (MB)": round((info.get("size_bytes") or 0) / (1024 * 1024), 2),
                        "SHA256": info.get("sha256") or "",
                        "Notes / Skipped Reason": info.get("error_message") or info.get("notes") or "",
                    }
                )
            dl_df = pd.DataFrame(rows)
            st.dataframe(dl_df, width="stretch", hide_index=True)


render_page()
