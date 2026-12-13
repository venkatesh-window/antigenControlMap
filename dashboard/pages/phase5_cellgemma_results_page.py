"""Phase 5 Page 3: CellGemma Inference Results (Executed vs Skipped Honest Status)."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase5_views import (
    load_phase5_csv,
    load_phase5_json,
    render_p5_csv_download,
    render_phase5_status_banner,
)


def render_page() -> None:
    st.title("Phase 5 CellGemma Inference Results")
    st.caption(
        "Tracks all 13 Phase 5 planned perturbations (6 genetic + 7 drugs) across CD19 and secondary antigens. "
        "Dashboard startup never downloads weights."
    )
    render_phase5_status_banner()

    manifest, _ = load_phase5_json("phase5_cellgemma_manifest.json")
    df, err = load_phase5_csv("phase5_cellgemma_predictions.csv")

    if manifest:
        c1, c2, c3 = st.columns(3)
        c1.metric("Inference Executed", str(manifest.get("cellgemma_inference_executed", False)))
        c2.metric("Weights Downloaded", str(manifest.get("weights_downloaded", False)))
        c3.metric("Executed / Planned", f"{manifest.get('executed_perturbations', 0)} / {manifest.get('planned_perturbations', 0)}")
        if not manifest.get("cellgemma_inference_executed", False):
            st.warning(
                f"Actual CellGemma inference was NOT executed (`{manifest.get('status_note')}`). "
                "Execute `notebooks/phase5_colab.ipynb` on a free T4/GPU Colab runtime to populate out-of-context predictions."
            )

    if err or df is None:
        st.warning(err)
        return

    statuses = sorted(df["execution_status"].dropna().unique().tolist())
    sel_s = st.multiselect("Filter Execution Status", statuses, default=statuses)
    antigens = sorted(df["target_antigen"].dropna().unique().tolist())
    sel_a = st.multiselect("Filter Target Antigen", antigens, default=antigens)

    view = df[df["execution_status"].isin(sel_s) & df["target_antigen"].isin(sel_a)]
    st.dataframe(view, width="stretch", hide_index=True)
    render_p5_csv_download(view, "phase5_cellgemma_predictions.csv")


render_page()
