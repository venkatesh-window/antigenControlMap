"""Pillar coverage, measurement distinction matrix, and identified evidence gaps."""

from __future__ import annotations

import streamlit as st

from dashboard.components import load_verified_registry
from src.visualization.registry_views import (
    build_measurement_distinction_table,
    build_pillar_matrix_table,
    get_best_datasets_per_pillar,
)


def render_page() -> None:
    st.title("Pillar Coverage and Measurement Distinctions")
    st.caption(
        "Evaluates verified dataset suitability per research pillar and enforces strict separation "
        "across RNA, total protein, surface protein, genetic, drug, and CRISPR evidence."
    )

    registry, err = load_verified_registry()
    if err or registry is None:
        st.error(err or "Dataset registry unavailable.")
        return

    st.subheader("Measurement Distinction Breakdown")
    st.warning(
        "CD19 RNA expression, total CD19 protein, cell-surface CD19 protein, CD19 genetic alterations, "
        "drug-induced transcriptomic shifts, and CRISPR perturbation readouts are biologically distinct "
        "and are never treated as interchangeable."
    )
    meas_df = build_measurement_distinction_table(registry)
    st.dataframe(meas_df, width="stretch", hide_index=True)

    st.markdown("---")
    st.subheader("Dataset-by-Pillar Suitability Matrix")
    matrix_df = build_pillar_matrix_table(registry)
    st.dataframe(matrix_df, width="stretch", hide_index=True)

    st.markdown("---")
    st.subheader("Best Verified Datasets by Research Pillar")
    best_map = get_best_datasets_per_pillar(registry)
    for pillar_name, ds_list in best_map.items():
        with st.expander(f"{pillar_name} ({len(ds_list)} top-ranked candidates)", expanded=True):
            if not ds_list:
                st.info("No HIGH or MEDIUM datasets currently assigned to this pillar.")
            else:
                for rec in ds_list:
                    st.markdown(
                        f"- **[{rec.accession}]({rec.source_url})** ({rec.source}) — "
                        f"{rec.dataset_name}. "
                        f"Modalities: {', '.join(c.value for c in rec.measurement_categories)}. "
                        f"Limitation note: {rec.limitations_and_missing_info}"
                    )


render_page()
