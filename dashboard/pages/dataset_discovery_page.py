"""Streamlit page for exploring the verified dataset registry and running live API searches."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from config.settings import get_settings
from dashboard.components import load_verified_registry
from src.data.dataset_discovery import (
    DiscoveryError,
    fetch_geo_series_metadata,
    fetch_hpa_gene_metadata,
    infer_geo_candidate_classification,
    search_cellxgene_collections,
    search_ncbi_geo,
)
from src.data.metadata_validator import SuitabilityLevel
from src.visualization.registry_views import build_registry_overview_table


def render_page() -> None:
    st.title("Dataset Registry and Discovery")
    st.caption(
        "Explore verified public datasets across all 19 verification criteria, or run live read-only "
        "metadata queries against official public APIs."
    )

    settings = get_settings()
    registry, err = load_verified_registry()
    if err or registry is None:
        st.error(err or "Dataset registry could not be loaded.")
        return

    stats = registry.compute_summary_stats()
    c1, c2, c3, c4, c5 = st.columns(5)
    c1.metric("Total Datasets", stats["total_records"])
    c2.metric("HIGH", stats["suitability_counts"]["HIGH"])
    c3.metric("MEDIUM", stats["suitability_counts"]["MEDIUM"])
    c4.metric("LOW", stats["suitability_counts"]["LOW"])
    c5.metric("UNSUITABLE", stats["suitability_counts"]["UNSUITABLE"])

    st.markdown("---")
    st.subheader("Filter Verified Registry")

    records = registry.records
    all_sources = sorted({r.source for r in records})
    all_suit = [lvl.value for lvl in SuitabilityLevel]
    all_cats = sorted({cat.value for r in records for cat in r.measurement_categories})

    f1, f2, f3 = st.columns(3)
    with f1:
        selected_sources = st.multiselect("Source", options=all_sources, default=all_sources)
    with f2:
        selected_suit = st.multiselect("Overall Suitability", options=all_suit, default=all_suit)
    with f3:
        selected_cats = st.multiselect("Measurement Category", options=all_cats, default=[])

    search_text = st.text_input(
        "Search by accession, title, cancer type, cell line, or antigen",
        value="",
        placeholder="e.g., CD19, B-ALL, GSE191007, DepMap, SPPL3",
    ).strip().lower()

    filtered = []
    for rec in records:
        if rec.source not in selected_sources:
            continue
        if rec.overall_suitability.value not in selected_suit:
            continue
        if selected_cats and not any(c.value in selected_cats for c in rec.measurement_categories):
            continue
        if search_text:
            blob = " ".join(
                [
                    rec.accession,
                    rec.dataset_name,
                    rec.cancer_type,
                    rec.cell_type_or_line,
                    rec.antigen_info,
                    rec.experimental_design,
                ]
            ).lower()
            if search_text not in blob:
                continue
        filtered.append(rec)

    st.write(f"Showing **{len(filtered)}** of **{len(records)}** cataloged datasets.")
    overview_df = build_registry_overview_table(filtered)
    if not overview_df.empty:
        st.dataframe(
            overview_df,
            width="stretch",
            hide_index=True,
            column_config={
                "Source URL": st.column_config.LinkColumn("Source URL"),
            },
        )
    else:
        st.info("No verified datasets match the active filters.")

    # Export controls
    d1, d2 = st.columns(2)
    if settings.registry_csv_path.exists():
        d1.download_button(
            "Download Verified Registry (CSV)",
            data=settings.registry_csv_path.read_bytes(),
            file_name="dataset_registry.csv",
            mime="text/csv",
        )
    if settings.registry_json_path.exists():
        d2.download_button(
            "Download Verified Registry (JSON)",
            data=settings.registry_json_path.read_bytes(),
            file_name="dataset_registry.json",
            mime="application/json",
        )

    # 19-Field Record Inspector
    if filtered:
        st.markdown("---")
        st.subheader("19-Field Verification Inspector")
        acc_options = [f"{r.accession} - {r.dataset_name[:75]}" for r in filtered]
        chosen_label = st.selectbox("Select a dataset to inspect full metadata", options=acc_options)
        chosen_acc = chosen_label.split(" - ", 1)[0]
        rec = next(r for r in filtered if r.accession == chosen_acc)

        col_a, col_b = st.columns(2)
        with col_a:
            st.markdown(f"**1. Dataset Name:** {rec.dataset_name}")
            st.markdown(f"**2. Accession:** `{rec.accession}`")
            st.markdown(f"**3. Original Source:** {rec.source}")
            st.markdown(f"**4. Direct Source URL:** [{rec.source_url}]({rec.source_url})")
            st.markdown(f"**5. Publication Reference:** {rec.publication_reference}")
            st.markdown(f"**6. Cancer Type:** {rec.cancer_type}")
            st.markdown(f"**7. Cell Type or Cell Line:** {rec.cell_type_or_line}")
            st.markdown(f"**8. Antigen Information:** {rec.antigen_info}")
            st.markdown(f"**9. Experimental Design:** {rec.experimental_design}")
            st.markdown(f"**10. Measurement Type:** {rec.measurement_type}")
        with col_b:
            st.markdown(f"**11. Data Modality & Categories:** {rec.data_modality} ({', '.join(c.value for c in rec.measurement_categories)})")
            st.markdown(
                f"**12. Sample Count:** {rec.sample_count if rec.sample_count is not None else 'Not single scalar'} "
                f"({rec.sample_count_notes})"
            )
            st.markdown(f"**13. Control and Treated Groups:** {rec.has_control_and_treated} ({rec.control_treated_notes})")
            st.markdown(f"**14. Perturbation Info:** {rec.has_perturbation_info} ({rec.perturbation_details})")
            st.markdown(f"**15. Independent Validation Possible:** {rec.independent_validation_possible} ({rec.validation_notes})")
            st.markdown(f"**16. Access & License:** {rec.access_conditions_and_license}")
            st.markdown(f"**17. Download Method:** {rec.download_method}")
            st.markdown(
                f"**18. Overall Suitability:** `{rec.overall_suitability.value}` "
                f"(Verification: `{rec.verification_status.value}` via {rec.verification_source})"
            )
            st.markdown(f"**Suitability Rationale:** {rec.suitability_rationale}")
            st.markdown(f"**19. Limitations & Missing Info:** {rec.limitations_and_missing_info}")
            st.markdown(f"**CellGemma Compatibility:** {rec.cellgemma_compatibility}")

        p = rec.pillar_suitability
        st.markdown("**Per-Pillar Suitability Breakdown**")
        p_df = pd.DataFrame(
            [
                {
                    "Pillar 1 (Context)": p.pillar_1_context.value,
                    "Pillar 2 (Regulators)": p.pillar_2_regulators.value,
                    "Pillar 3 (Protein)": p.pillar_3_protein.value,
                    "Pillar 4 (Drug Risk)": p.pillar_4_drug_risk.value,
                    "Pillar 5 (Escape)": p.pillar_5_escape.value,
                    "Pillar 6 (Validation)": p.pillar_6_validation.value,
                }
            ]
        )
        st.dataframe(p_df, width="stretch", hide_index=True)

    # Live read-only discovery tool
    st.markdown("---")
    st.subheader("Live Public API Metadata Lookup (Read-Only)")
    st.caption(
        "Run live queries against official NCBI GEO, Human Protein Atlas, or CZ CELLxGENE APIs. "
        "Results are displayed for verification review and are not automatically marked HIGH."
    )

    tab_geo, tab_hpa, tab_cxg = st.tabs(["NCBI GEO Search & SOFT", "Human Protein Atlas Lookup", "CELLxGENE Discover"])
    with tab_geo:
        geo_query = st.text_input(
            "NCBI GEO DataSets query",
            value='"CD19" AND ("B-ALL" OR "CAR-T") AND "Homo sapiens"[Organism] AND gse[Entry Type]',
        )
        col_g1, col_g2 = st.columns([1, 1])
        with col_g1:
            if st.button("Search NCBI GEO"):
                try:
                    with st.spinner("Querying NCBI E-utilities..."):
                        hits = search_ncbi_geo(geo_query, max_results=10, settings=settings)
                    if hits:
                        st.dataframe(pd.DataFrame(hits), width="stretch", hide_index=True)
                    else:
                        st.info("No matching GEO Series records returned.")
                except (DiscoveryError, ValueError) as exc:
                    st.error(f"NCBI GEO query error: {exc}")
        with col_g2:
            acc_input = st.text_input("Inspect specific GEO Series SOFT metadata (e.g., GSE191007)", value="GSE191007")
            if st.button("Fetch GEO SOFT Header"):
                try:
                    with st.spinner(f"Fetching GEO SOFT header for {acc_input}..."):
                        meta = fetch_geo_series_metadata(acc_input, settings=settings)
                        prelim = infer_geo_candidate_classification(meta)
                    st.json(
                        {
                            "accession": meta["accession"],
                            "title": meta["title"],
                            "sample_count": meta["sample_count"],
                            "series_type": meta["series_type"],
                            "pubmed_ids": meta["pubmed_ids"],
                            "platform_ids": meta["platform_ids"],
                            "summary": meta["summary"][:600],
                            "overall_design": meta["overall_design"][:600],
                            "preliminary_review_note": {
                                "suggested_categories": [c.value for c in prelim["suggested_categories"]],
                                "preliminary_suitability": prelim["preliminary_suitability"].value,
                                "requires_manual_review_before_high": prelim["requires_manual_review_before_high"],
                            },
                        }
                    )
                except (DiscoveryError, ValueError) as exc:
                    st.error(f"GEO SOFT lookup error: {exc}")

    with tab_hpa:
        ensg_choice = st.selectbox(
            "Select target antigen Ensembl ID",
            options=[
                "ENSG00000177455 (CD19)",
                "ENSG00000012124 (CD22)",
                "ENSG00000156738 (MS4A1 / CD20)",
                "ENSG00000105369 (CD79A)",
                "ENSG00000103855 (CD276 / B7-H3)",
            ],
        )
        ensg_id = ensg_choice.split(" ", 1)[0]
        if st.button("Query Human Protein Atlas JSON"):
            try:
                with st.spinner(f"Fetching HPA JSON for {ensg_id}..."):
                    hpa_meta = fetch_hpa_gene_metadata(ensg_id, settings=settings)
                st.json(hpa_meta)
            except (DiscoveryError, ValueError) as exc:
                st.error(f"HPA lookup error: {exc}")

    with tab_cxg:
        cxg_kw = st.text_input("CELLxGENE collection keywords (comma-separated)", value="B-ALL, CD19, CAR T")
        if st.button("Search CELLxGENE Discover"):
            try:
                kws = [k.strip() for k in cxg_kw.split(",") if k.strip()]
                with st.spinner("Querying CZ CELLxGENE Discover API..."):
                    cxg_hits = search_cellxgene_collections(kws, settings=settings)
                st.write(f"Found {len(cxg_hits)} matching collections.")
                if cxg_hits:
                    st.dataframe(pd.DataFrame(cxg_hits), width="stretch", hide_index=True)
            except (DiscoveryError, ValueError) as exc:
                st.error(f"CELLxGENE lookup error: {exc}")


render_page()
