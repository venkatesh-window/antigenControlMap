"""Phase 7 Cloud Hardware, Gemma-4 PLE Quantization Audit, Pilot Gate & Perturbation Tracker."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase7_views import (
    load_phase7_csv,
    load_phase7_json,
    render_p7_csv_download,
    render_phase7_status_banner,
)


def main() -> None:
    st.title("Phase 7 Cloud Runtime, Model Loading, Decoders & Perturbation Tracker")
    render_phase7_status_banner()

    rt, _ = load_phase7_json("phase7_runtime_report.json")
    pilot, _ = load_phase7_json("phase7_pilot_status.json")
    dec, _ = load_phase7_json("phase7_decoder_compatibility.json")
    verif_df, _ = load_phase7_csv("phase7_kg_and_drug_verification.csv")
    pred_df, err_p = load_phase7_csv("phase7_cellgemma_predictions.csv")

    if rt:
        col1, col2 = st.columns(2)
        with col1:
            st.subheader("Hardware & Model Compatibility")
            st.json(rt.get("cellgemma_feasibility", {}))
            st.json(rt.get("phase6_model_compatibility", {}))
        with col2:
            st.subheader("Exact Gemma-4 PLE NF4 Memory Breakdown")
            st.json(rt.get("phase7_quantization_audit", {}))

    if pilot:
        st.subheader("Two-Perturbation Pilot Gate (`CRISPR_KD_ZNF143_jurkat` + `DRUG_Panobinostat_tahoe`)")
        st.json(pilot)

    if verif_df is not None:
        st.subheader("KG Sentence (`19,881` genes) & Tahoe SMILES Pre-Flight Input Audit")
        st.dataframe(verif_df, use_container_width=True, hide_index=True)
        render_p7_csv_download(verif_df, "phase7_kg_and_drug_verification.csv")

    if dec:
        st.subheader("Decoder Compatibility (`b_all_decoder_exists = False`)")
        st.warning(dec.get("context_transfer_caveat", "No B-ALL decoder available upstream."))
        st.json(dec.get("live_decoder_tree", {}))

    st.subheader("13 Planned Perturbations x 6 Antigens Tracker")
    if err_p or pred_df is None:
        st.info(err_p or "Missing prediction tracker.")
    else:
        st.dataframe(pred_df, use_container_width=True, hide_index=True)
        render_p7_csv_download(pred_df, "phase7_cellgemma_predictions.csv")


main()
