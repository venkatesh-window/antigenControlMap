"""Page 10: Free-API Drug Candidate Discovery & Evidence Classification."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase4_views import (
    load_phase4_csv,
    load_phase4_figure,
    render_csv_download,
    render_phase4_status_banner,
)


def render_page() -> None:
    st.title("Phase 4 Drug Candidate Discovery (INR 0 Public APIs)")
    st.caption(
        "Combines DGIdb GraphQL v5, PubChem PUG-REST, ChEMBL UniProt target mapping, and cached Tahoe-100M metadata. "
        "Target binding alone never proves experimental CD19 surface restoration."
    )
    render_phase4_status_banner()

    df, err = load_phase4_csv("drug_prioritised_candidates.csv")
    fig = load_phase4_figure("drug_discovery_dgidb_coverage.png")

    if fig:
        st.image(str(fig), caption="DGIdb Target Interaction Coverage Across Regulator & Antigen Panel", use_container_width=True)

    st.warning(
        "Strict Evidence Status: Every small-molecule hypothesis currently carries an evidence cap <= 0.45 "
        "(`MECHANISTIC_HYPOTHESIS_ONLY`) because no experimental drug-induced B-ALL surface CD19 assay exists in the processed cohorts. "
        "ZNF143 inhibitor candidates are discordant with KO direction; PAX5 maps in DGIdb only to TCDD (disqualified toxicant)."
    )

    if err or df is None:
        st.warning(err)
        return

    roles = sorted(df["compound_role_category"].dropna().unique().tolist())
    default_roles = [r for r in roles if r not in {"direct_surface_biologic_or_antigen_binder", "toxicant_or_disqualified"}]
    sel_roles = st.multiselect("Filter Compound Role Category", roles, default=default_roles or roles)

    targets = sorted(df["target_gene"].dropna().unique().tolist())
    sel_targets = st.multiselect("Filter Target Gene", targets, default=[])

    view = df[df["compound_role_category"].isin(sel_roles)]
    if sel_targets:
        view = view[view["target_gene"].isin(sel_targets)]

    st.dataframe(view, width="stretch", hide_index=True)
    render_csv_download(view, "drug_prioritised_candidates.csv")


render_page()
