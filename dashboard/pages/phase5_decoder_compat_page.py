"""Phase 5 Page 4: CellGemma Decoder Compatibility & Gene Coverage."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from src.visualization.phase5_views import load_phase5_json, render_p5_csv_download, render_phase5_status_banner


def render_page() -> None:
    st.title("Phase 5 CellGemma Decoder Compatibility")
    st.caption(
        "Empirical architecture inspection (Gemma4ForCausalLM), decoder dimensions, and Phase 5 13-gene coverage "
        "without downloading 15.46 GB LLM weights."
    )
    render_phase5_status_banner()

    compat, err = load_phase5_json("phase5_decoder_compatibility.json")
    if err or not compat:
        st.warning(err or "Decoder compatibility report missing.")
        return

    st.warning(compat.get("context_transfer_caveat", ""))
    st.subheader("Verified Hugging Face Model Configuration")
    st.json(compat.get("hf_model_config", {}))

    inspected = compat.get("inspected_decoders", {})
    rows = []
    for name, info in inspected.items():
        cov = info.get("antigen_and_regulator_coverage", {})
        rows.append(
            {
                "decoder": name,
                "modality": info.get("modality"),
                "context": info.get("training_context"),
                "b_all_matched": info.get("is_b_all_matched"),
                "metadata_fetched": info.get("metadata_fetched"),
                "input_dim": info.get("input_dim"),
                "hidden_dims": str(info.get("hidden_dims")),
                "gene_count": info.get("empirical_gene_count"),
                "missing_targets": ", ".join(info.get("missing_phase5_targets", [])) or "None",
                "CD19_in_vocab": cov.get("CD19"),
                "SPPL3_in_vocab": cov.get("SPPL3"),
            }
        )
    if rows:
        dec_df = pd.DataFrame(rows)
        st.subheader("Empirical Decoder Dimension & Antigen Coverage")
        st.dataframe(dec_df, width="stretch", hide_index=True)
        render_p5_csv_download(dec_df, "phase5_decoder_coverage.csv")


render_page()
