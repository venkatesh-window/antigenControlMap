"""Phase 6 Secondary Antigen Trade-offs page."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase6_views import (
    load_phase6_csv,
    load_phase6_figure,
    render_p6_csv_download,
    render_phase6_status_banner,
)

st.title("Phase 6: Secondary Antigen Trade-Offs (CD22, MS4A1, CD79A, CD72, CD276)")
st.caption("Detects whether perturbations altering CD19 RNA diverge inversely against alternative CAR-T targets.")

render_phase6_status_banner()
tr_df, err = load_phase6_csv("phase6_secondary_tradeoffs.csv")
if err:
    st.warning(err)
elif tr_df is not None:
    pats = ["ALL"] + sorted(tr_df["tradeoff_pattern"].dropna().astype(str).unique().tolist())
    sel = st.selectbox("Filter Trade-Off Pattern", pats)
    view = tr_df if sel == "ALL" else tr_df[tr_df["tradeoff_pattern"] == sel]
    st.dataframe(view, use_container_width=True)
    render_p6_csv_download(view, "phase6_secondary_tradeoffs.csv")

fig_p = load_phase6_figure("phase6_expanded_ball_heatmap.png")
if fig_p:
    st.image(str(fig_p), caption="Expanded Phase 6 B-ALL Experimental Antigen Response Matrix (RNA Only)")
