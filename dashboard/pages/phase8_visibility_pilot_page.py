"""Phase 8 CD19 Target Visibility, Source Prompt Coverage, Pilot Gate & Perturbation Tracker."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase8_views import (
    load_phase8_csv,
    load_phase8_figure,
    load_phase8_json,
    render_p8_csv_download,
    render_phase8_status_banner,
)


def main() -> None:
    st.title("Phase 8: CD19 Target Visibility Audit, Pilot Gate & Perturbation Tracker")
    render_phase8_status_banner()

    vis_json, _ = load_phase8_json("phase8_cd19_target_visibility_audit.json")
    vis_df, _ = load_phase8_csv("phase8_cd19_target_visibility_audit.csv")
    sens_df, _ = load_phase8_csv("phase8_source_prompt_sensitivity.csv")
    pilot, _ = load_phase8_json("phase8_pilot_status.json")
    pred_df, err_p = load_phase8_csv("phase8_cellgemma_predictions.csv")

    fig1 = load_phase8_figure("phase8_cd19_visibility_ranks.png")
    if fig1 is not None:
        st.image(str(fig1), caption="CD19 Rank Across B-ALL Baselines vs CellGemma Official top_k = 1,000 Boundary")

    if vis_json:
        c1, c2 = st.columns(2)
        with c1:
            st.subheader("Evaluated Target-Visibility Mechanisms")
            st.json(vis_json.get("mechanisms_evaluated", {}))
        with c2:
            st.subheader("Tokenizer Atomic Gene Support & Decoder Vocab")
            st.json(vis_json.get("tokenizer_support", {}))
            st.json(vis_json.get("decoders_audited", {}))

    if vis_df is not None:
        st.subheader("CD19 & Secondary Antigen Visibility Across 14 B-ALL / Control Baselines")
        st.dataframe(vis_df, use_container_width=True, hide_index=True)
        render_p8_csv_download(vis_df, "phase8_cd19_target_visibility_audit.csv")

    if sens_df is not None:
        st.subheader("Source Prompt Coverage Sensitivity (top_k = 1000 vs 2000 / 4000 / 6000)")
        st.caption("top_k > 1000 fits inside 16K context up to top_k ~3,500 but deviates from Google's fine-tuned fixed template and is flagged unvalidated.")
        st.dataframe(sens_df[sens_df["decoder"] == "jurkat"], use_container_width=True, hide_index=True)
        render_p8_csv_download(sens_df, "phase8_source_prompt_sensitivity.csv")

    if pilot:
        st.subheader("Two-Perturbation Pilot Gate")
        st.json(pilot)

    st.subheader("13 Planned Perturbations x 6 Antigens Tracker")
    if err_p or pred_df is None:
        st.info(err_p or "Missing prediction tracker.")
    else:
        st.dataframe(pred_df, use_container_width=True, hide_index=True)
        render_p8_csv_download(pred_df, "phase8_cellgemma_predictions.csv")


main()
