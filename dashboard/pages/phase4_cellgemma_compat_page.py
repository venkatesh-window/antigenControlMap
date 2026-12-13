"""Page 2 (Phase 4 Live Audit): CellGemma Compatibility, 13 Decoders & B-ALL Gap."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from src.cellgemma.decoder_registry import VERIFIED_DECODERS
from src.visualization.phase4_views import (
    load_phase4_json,
    render_csv_download,
    render_phase4_status_banner,
)


def render_page() -> None:
    st.title("CellGemma Compatibility & Hardware Feasibility (Phase 4)")
    st.caption(
        "Audits google/cellgemma-e4b weights, license, 13 pretrained ExpressionDecoders, hardware feasibility, "
        "and B-ALL context compatibility prior to model loading."
    )
    render_phase4_status_banner()

    audit, err = load_phase4_json("cellgemma_compatibility_audit.json")
    if err or not audit:
        st.warning(err or "CellGemma compatibility JSON unavailable.")
    else:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Model ID", str(audit.get("model_id", "google/cellgemma-e4b")))
        c2.metric("Weight Footprint", f"{audit.get('weights_decimal_gb')} GB (BF16)")
        c3.metric("B-ALL Decoder Present", str(audit.get("b_all_decoder_available", False)))
        c4.metric(
            "Execution Mode",
            str(audit.get("hardware_report", {}).get("cellgemma_feasibility", {}).get("recommended_execution_mode")),
        )
        st.warning(audit.get("out_of_context_warning", ""))

    rows = [
        {
            "Decoder": s.name,
            "Modality": s.perturbation_modality,
            "Training Context": s.training_context,
            "Total Genes": s.n_genes,
            "B-ALL Match": "No" if not s.is_b_all_matched else "Yes",
            "Missing Priority Genes": ", ".join(s.missing_priority_genes) if s.missing_priority_genes else "None",
        }
        for s in VERIFIED_DECODERS.values()
    ]
    dec_df = pd.DataFrame(rows)
    st.subheader("Verified Pretrained Decoders (13 Total)")
    st.dataframe(dec_df, width="stretch", hide_index=True)
    render_csv_download(dec_df, "cellgemma_decoders_audit.csv")


render_page()
