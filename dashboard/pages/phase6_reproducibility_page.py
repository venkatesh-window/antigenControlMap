"""Phase 6 Reproducibility & Provenance page."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase6_views import (
    get_phase6_dir,
    load_phase6_json,
    render_phase6_status_banner,
)

st.title("Phase 6: Reproducibility, Checkpoints & Runtime Provenance")
st.caption("Documents Python/OS versions, random seed (42), pinned Hugging Face SHA, rejected inputs, and execution manifest.")

render_phase6_status_banner()
rep_md = get_phase6_dir() / "phase6_reproducibility_report.md"
if rep_md.exists():
    st.markdown(rep_md.read_text(encoding="utf-8"))

manifest, err = load_phase6_json("phase6_manifest.json")
if err:
    st.warning(err)
elif manifest:
    st.subheader("Machine-Readable Manifest (`phase6_manifest.json`)")
    st.json(manifest)
