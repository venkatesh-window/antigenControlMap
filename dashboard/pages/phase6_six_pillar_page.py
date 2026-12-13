"""Phase 6 Updated Six-Pillar Ranking & Sensitivity Analysis page."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase6_views import (
    load_phase6_csv,
    render_p6_csv_download,
    render_phase6_status_banner,
)

st.title("Phase 6: Consolidated Six-Pillar Ranking & Sensitivity Analysis")
st.caption("Displays Phase 4 -> Phase 5 -> Phase 6 trajectory, multi-preset sensitivity bounds, gained/contradicted evidence, and 0.70 surface cap.")

render_phase6_status_banner()
df, err = load_phase6_csv("phase6_six_pillar_comparison.csv")
if err:
    st.warning(err)
elif df is not None:
    st.dataframe(df, use_container_width=True)
    render_p6_csv_download(df, "phase6_six_pillar_comparison.csv")
