"""Page 5: Pillar 2 Candidate Regulator Discovery."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase4_views import (
    load_phase4_csv,
    render_csv_download,
    render_phase4_status_banner,
)


def render_page() -> None:
    st.title("Pillar 2: Candidate Regulator Discovery")
    st.caption(
        "Integrates GSE191007 B-ALL CRISPR knockouts, GSE130819 CART19 survival screens, DepMap/GSE153670 correlations, "
        "context-conflict detection, and Chronos viability penalties."
    )
    render_phase4_status_banner()

    df, err = load_phase4_csv("pillar2_regulator_scores.csv")
    if err or df is None:
        st.warning(err)
        return

    only_p5 = st.checkbox("Show Priority 5 Core Regulators Only (`ZNF143, NUDT21, PAX5, SRSF3, SPPL3`)", value=False)
    hide_ess = st.checkbox("Exclude DepMap Pan-Essential Regulators", value=False)
    view = df.copy()
    if only_p5:
        view = view[view["is_priority_five"] == True]  # noqa: E712
    if hide_ess:
        view = view[view["pan_essential_flag"] == False]  # noqa: E712

    st.dataframe(view, width="stretch", hide_index=True)
    render_csv_download(view, "pillar2_regulator_scores.csv")

    st.markdown(
        """
        **Key Analytical Distinctions:**
        - **ZNF143:** Experimental `GSE191007` KO significantly reduces CD19 RNA in BCP-ALL (`697`, `NALM6`), with pan-essentiality caution.
        - **NUDT21:** `GSE191007` KO increases CD19 RNA in BCP-ALL lines (`697`, `NALM6`, `Reh`) but shows opposite trends in `HG3`/`TMD8` and severe pan-essentiality (`Chronos = -1.81` in B-cell lines).
        - **PAX5:** Strong observational CD19 RNA/protein correlate without direct BCP-ALL KO in Phase 2/3.
        - **SRSF3:** Severe pan-essential gene (`Chronos = -2.64` in B-cell lines) creating viability confounding risk.
        - **SPPL3:** Post-translational protease whose surface effects are mostly RNA-blind (`GSE130819` short-term d1 sensitization/resistance shift).
        """
    )


render_page()
