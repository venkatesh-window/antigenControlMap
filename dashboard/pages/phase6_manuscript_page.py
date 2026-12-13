"""Phase 6 Research Manuscript Status & Full Reader page."""

from __future__ import annotations

import streamlit as st

from config.settings import get_settings
from src.visualization.phase6_views import render_phase6_status_banner

st.title("Phase 6: Research Manuscript & Verified References")
st.caption("Provides the transparent research manuscript draft, supplementary methods, and E-utilities-verified bibliography.")

render_phase6_status_banner()
docs = get_settings().docs_dir
tab1, tab2, tab3 = st.tabs(["Main Manuscript Draft", "Supplementary Methods & Wet-Lab Plan", "Verified References"])

with tab1:
    p = docs / "phase6_research_manuscript.md"
    if p.exists():
        st.markdown(p.read_text(encoding="utf-8"))
    else:
        st.info("Manuscript draft will appear here once finalized (`docs/phase6_research_manuscript.md`).")

with tab2:
    p = docs / "phase6_supplementary_methods.md"
    if p.exists():
        st.markdown(p.read_text(encoding="utf-8"))
    else:
        st.info("Supplementary methods (`docs/phase6_supplementary_methods.md`) not yet generated.")

with tab3:
    p = docs / "phase6_references.md"
    if p.exists():
        st.markdown(p.read_text(encoding="utf-8"))
    else:
        st.info("References document (`docs/phase6_references.md`) not yet generated.")
