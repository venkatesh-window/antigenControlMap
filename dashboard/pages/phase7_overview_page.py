"""Phase 7 Research Overview & Execution Status Registry."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from src.visualization.phase7_views import (
    format_phase7_status_pill,
    load_phase7_json,
    render_phase7_status_banner,
)


def main() -> None:
    st.title("Phase 7: Live CellGemma Cloud Readiness & Evidence Closure")
    manifest = render_phase7_status_banner()
    if not manifest:
        return

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Weights Downloaded", str(manifest.get("weights_downloaded", False)))
    c2.metric("Pilot Gate Passed", str(manifest.get("pilot_passed", False)))
    c3.metric("Perturbations Executed", f"{manifest.get('executed_perturbations', 0)}/{manifest.get('planned_perturbations', 13)}")
    kg_info = manifest.get("kg_verification_summary") or {}
    c4.metric("KG Sentences Verified", f"{kg_info.get('kg_entry_count', 0)} genes" if kg_info.get("kg_loaded") else "Not loaded")

    st.subheader("Strict Component Execution Status Matrix")
    st_map = manifest.get("status_classification") or {}
    if st_map:
        rows = [
            {
                "Component": k.replace("_", " ").title(),
                "Official Status Tag": v,
                "Display Badge": format_phase7_status_pill(v),
            }
            for k, v in st_map.items()
        ]
        st.dataframe(pd.DataFrame(rows), use_container_width=True, hide_index=True)

    summary_txt, _ = load_phase7_json("phase7_cellgemma_manifest.json")
    if summary_txt:
        st.subheader("CellGemma Model & Pilot Gate Telemetry")
        st.json(
            {
                "model_id": summary_txt.get("model_id"),
                "model_revision": summary_txt.get("model_revision"),
                "b_all_decoder_exists": summary_txt.get("b_all_decoder_exists"),
                "status_note": summary_txt.get("status_note"),
                "kg_and_drug_verification": summary_txt.get("kg_and_drug_verification"),
            }
        )


main()
