"""Phase 9 Six-Pillar Ranking, Wet-Lab Boundary & Reproducibility Page."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase9_views import (
    format_nan_honest_table,
    format_phase9_status_pill,
    load_phase9_csv,
    load_phase9_json,
    load_phase9_text,
    render_phase9_status_banner,
)


def main() -> None:
    st.title("Phase 9: Six-Pillar Ranking, Wet-Lab Boundary & Reproducibility")
    manifest = render_phase9_status_banner()
    if not manifest:
        return

    st.subheader("Updated vs. Phase 8 Baseline Six-Pillar Candidate Ranking")
    six_df, _ = load_phase9_csv("phase9_six_pillar_comparison.csv")
    if six_df is not None and not six_df.empty:
        proven = bool(six_df["surface_protein_restoration_proven"].any())
        st.info(
            f"Surface Protein Restoration Proven: `{proven}` | Score Ceiling (`<= 0.70`): `Enforced` | "
            f"Baseline Top 6 preserved unless genuine cloud Stage 1 evidence justifies updating."
        )
        st.dataframe(format_nan_honest_table(six_df), use_container_width=True, hide_index=True)

    st.subheader(f"Wet-Lab Validation Boundary {format_phase9_status_pill('not_executed')}")
    wet_md, _ = load_phase9_text("phase9_wetlab_validation_plan.md")
    if wet_md:
        st.markdown(wet_md)

    st.subheader("Reproducibility, Cloud Notebook Execution & Limitations")
    rep_md, _ = load_phase9_text("phase9_reproducibility_report.md")
    if rep_md:
        st.markdown(rep_md)

    gate, _ = load_phase9_json("phase9_pilot_gate.json")
    ball_gate, _ = load_phase9_json("phase9_ball_eligibility_gate.json")
    with st.expander("Phase 9 Complete Manifest, Separate Gates & Limitations JSON"):
        st.json({
            "manifest_limitations": manifest.get("limitations"),
            "technical_pilot_gate": gate,
            "ball_eligibility_gate": ball_gate or manifest.get("ball_eligibility_gate"),
        })


if __name__ == "__main__":
    main()
