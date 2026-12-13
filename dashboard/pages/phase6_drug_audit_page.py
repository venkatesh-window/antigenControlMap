"""Phase 6 Drug Evidence Audit page."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase6_views import (
    load_phase6_csv,
    load_phase6_figure,
    render_p6_csv_download,
    render_phase6_status_banner,
)

st.title("Phase 6: Strict 7-Tier Drug Evidence Audit")
st.caption("Audits all 82 compound entries against the strict 7-tier hierarchy; preserves non-significant/negative CD19 B-ALL results.")

render_phase6_status_banner()
adf, err = load_phase6_csv("phase6_drug_evidence_audit.csv")
if err:
    st.warning(err)
elif adf is not None:
    tiers = ["ALL"] + sorted(adf["phase6_evidence_tier"].dropna().unique().tolist())
    col1, col2 = st.columns(2)
    sel_t = col1.selectbox("Filter Evidence Tier", tiers)
    focus_only = col2.checkbox("Show Phase 5/6 Focus Compounds Only", value=True)
    view = adf.copy()
    if sel_t != "ALL":
        view = view[view["phase6_evidence_tier"] == sel_t]
    if focus_only:
        view = view[view["is_focus_compound"] == True]  # noqa: E712
    st.dataframe(view, use_container_width=True)
    render_p6_csv_download(view, "phase6_drug_evidence_audit.csv")

fig_p = load_phase6_figure("phase6_drug_evidence_audit.png")
if fig_p:
    st.image(str(fig_p), caption="Audited Priority Scores & B-ALL RNA Findings")
