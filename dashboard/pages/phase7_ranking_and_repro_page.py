"""Phase 7 Six-Pillar Candidate Ranking Comparison & Reproducibility Documentation."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase7_views import (
    get_phase7_dir,
    load_phase7_csv,
    load_phase7_json,
    render_p7_csv_download,
    render_phase7_status_banner,
)


def main() -> None:
    st.title("Phase 7 Preserved Six-Pillar Ranking & Reproducibility")
    render_phase7_status_banner()

    six_df, _ = load_phase7_csv("phase7_six_pillar_comparison.csv")
    man, _ = load_phase7_json("phase7_manifest.json")

    st.subheader("Phase 6 vs. Phase 7 Six-Pillar Candidate Ranking (`<= 0.70` Unproven Surface Cap Enforced)")
    if six_df is not None:
        st.dataframe(six_df, use_container_width=True, hide_index=True)
        render_p7_csv_download(six_df, "phase7_six_pillar_comparison.csv")

    repro_p = get_phase7_dir() / "phase7_reproducibility_report.md"
    if repro_p.exists():
        st.subheader("Reproducibility & Hardware/Revision Provenance")
        st.markdown(repro_p.read_text(encoding="utf-8"))

    if man:
        st.subheader("Phase 7 Manifest JSON")
        st.json(man)


main()
