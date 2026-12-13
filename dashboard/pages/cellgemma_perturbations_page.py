"""Page 3: CellGemma Perturbation Results (or Honest Fallback Status)."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase4_views import (
    load_phase4_csv,
    load_phase4_json,
    render_csv_download,
    render_phase4_status_banner,
)


def render_page() -> None:
    st.title("CellGemma Perturbation Results")
    st.caption(
        "Tracks Stage 1/2 google/cellgemma-e4b genetic and small-molecule perturbation tasks. "
        "Dashboard startup never downloads or loads model weights."
    )
    manifest = render_phase4_status_banner()

    pred_df, err_p = load_phase4_csv("cellgemma_predictions.csv")
    comp_df, err_c = load_phase4_csv("perturbation_comparison.csv")
    audit_json, _ = load_phase4_json("cellgemma_compatibility_audit.json")

    if manifest:
        c1, c2, c3 = st.columns(3)
        c1.metric("Inference Executed", str(manifest.get("cellgemma_inference_executed", False)))
        c2.metric("Weights Downloaded", str(manifest.get("cellgemma_weights_downloaded", False)))
        c3.metric(
            "Executed / Planned Tasks",
            f"{manifest.get('perturbations_executed', 0)} / {manifest.get('perturbations_planned', 0)}",
        )
        if not manifest.get("cellgemma_inference_executed", False):
            st.warning(
                f"Model inference was NOT executed in this environment (`{manifest.get('cellgemma_status_note')}`). "
                "Planned tasks are displayed cleanly with NaN predicted deltas rather than fabricated numbers. "
                "Execute `notebooks/phase4_colab.ipynb` on a free Colab T4/GPU runtime to populate predictions."
            )

    if audit_json:
        st.info(audit_json.get("out_of_context_warning", ""))

    st.subheader("Perturbation Matrix (`cellgemma_predictions.csv`)")
    if err_p:
        st.warning(err_p)
    elif pred_df is not None:
        status_opts = sorted(pred_df["execution_status"].dropna().unique().tolist())
        sel_status = st.multiselect("Filter Execution Status", status_opts, default=status_opts)
        ag_opts = sorted(pred_df["target_antigen"].dropna().unique().tolist())
        sel_ag = st.multiselect("Filter Target Antigen", ag_opts, default=ag_opts)
        filt = pred_df[pred_df["execution_status"].isin(sel_status) & pred_df["target_antigen"].isin(sel_ag)]
        st.dataframe(filt, width="stretch", hide_index=True)
        render_csv_download(filt, "cellgemma_predictions.csv")

    st.subheader("Comparison vs Phase 3 Experimental Baselines (`perturbation_comparison.csv`)")
    if err_c:
        st.info(err_c)
    elif comp_df is not None:
        st.dataframe(comp_df, width="stretch", hide_index=True)
        render_csv_download(comp_df, "perturbation_comparison.csv")


render_page()
