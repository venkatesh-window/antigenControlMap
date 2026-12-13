"""Data source provenance, licensing constraints, and scientific limitations."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from dashboard.components import load_verified_registry


def render_page() -> None:
    st.title("Data Sources and Scientific Limitations")
    st.caption(
        "Documents public data repositories, zero-budget access methods, licenses, and biological "
        "boundaries governing interpretation in this framework."
    )

    st.subheader("Public Data Repositories Investigated")
    sources_table = [
        {
            "Resource": "NCBI GEO",
            "URL": "https://www.ncbi.nlm.nih.gov/geo/",
            "Access Method": "NCBI E-utilities (esearch/esummary) + GEO SOFT / GEOparse",
            "Cost": "Free (no key required)",
            "Primary Role": "B-ALL CAR-T resistance RNA-seq/scRNA-seq, CD19 regulator knockouts (NUDT21/ZNF143), CITE-seq, Perturb-seq, LINCS",
        },
        {
            "Resource": "DepMap Portal",
            "URL": "https://depmap.org/portal/",
            "Access Method": "Portal browser download / Figshare public releases (automated portal API gated by human verification)",
            "Cost": "Free (CC BY 4.0 for DepMap Public)",
            "Primary Role": "Cell-line expression, CD19 copy-number/mutation irreversibility checks, CRISPR dependency, PRISM, CCLE proteomics",
        },
        {
            "Resource": "LINCS (L1000)",
            "URL": "https://lincsproject.org/",
            "Access Method": "NCBI GEO (GSE92742, GSE70138) / Clue.io",
            "Cost": "Free public GEO download",
            "Primary Role": "Bulk drug-induced transcriptional signatures; matched CellGemma l1000 decoder (not mixed with scRNA)",
        },
        {
            "Resource": "Human Protein Atlas",
            "URL": "https://www.proteinatlas.org/",
            "Access Method": "Official JSON API (ENSG*.json) & bulk TSVs",
            "Cost": "Free (CC BY-SA 3.0)",
            "Primary Role": "Healthy tissue RNA & IHC protein evidence for CD19, CD22, MS4A1, CD79A, CD276 (Pillar 4 safety)",
        },
        {
            "Resource": "Proteomics (PDC / PRIDE / ProteomicsDB)",
            "URL": "https://www.ebi.ac.uk/pride/",
            "Access Method": "PRIDE REST API, PDC GraphQL API, ProteomicsDB OData/REST",
            "Cost": "Free public repositories",
            "Primary Role": "Total protein vs surfaceome verification (distinguishing cell lysate MS from surface biotinylation/flow/ADT)",
        },
        {
            "Resource": "CZ CELLxGENE & Tahoe-100M & TISCH2",
            "URL": "https://cellxgene.cziscience.com/",
            "Access Method": "CELLxGENE REST API, Hugging Face tahoebio/Tahoe-100M (CC0-1.0), TISCH2 portal",
            "Cost": "Free public open science",
            "Primary Role": "B-ALL / B-cell single-cell cohorts, CITE-seq proteo-genomics, single-cell drug screen",
        },
    ]
    st.dataframe(
        pd.DataFrame(sources_table),
        width="stretch",
        hide_index=True,
        column_config={"URL": st.column_config.LinkColumn("URL")},
    )

    registry, _ = load_verified_registry()
    if registry is not None:
        stats = registry.compute_summary_stats()
        st.markdown("**Cataloged Records by Source**")
        src_df = pd.DataFrame(
            [{"Source": k, "Cataloged Datasets": v} for k, v in stats["source_counts"].items()]
        )
        st.dataframe(src_df, width="stretch", hide_index=True)

    st.markdown("---")
    st.subheader("Critical Scientific and Technical Limitations")
    st.markdown(
        """
        1. **RNA Expression Does Not Guarantee Cell-Surface Protein Presentation:** CAR-T cells recognize surface protein epitopes. Post-translational regulators such as **SPPL3** or trafficking complexes (**CUL1**, **CD81**) can alter surface CD19 density without proportionate mRNA changes.
        2. **Genomic Antigen Loss Is Typically Irreversible by Small Molecules:** Biallelic *CD19* deletion, frameshift mutations, or epitope-removing splicing isoforms cannot be restored simply by transcriptional drug induction and must be flagged before drug prioritization.
        3. **No B-ALL-Specific CellGemma Decoder Exists:** The 13 official `google/cellgemma-e4b` decoders cover K562 (CML), Jurkat (T-ALL), HepG2, RPE1, hESC, PBMCs, Tahoe-100M, SciPlex 3, EmeraldBay, LINCS L1000, and TISCH2. Cross-context predictions cannot be assumed valid for B-ALL without held-out validation or decoder calibration.
        4. **Bulk vs. Single-Cell Assay Mismatch:** Bulk L1000 profiles (`l1000` decoder) use different technology/normalization and exclude genes such as `CD276` and `SPPL3`; they must not be directly mixed with single-cell decoder outputs.
        5. **DepMap Automated Portal Gate:** Direct scraping of `depmap.org/portal/api/download/*` triggers an interactive verification gate; reproducible pipelines should obtain official DepMap Public releases via Figshare DOIs or documented manual portal downloads.
        6. **Research Use Only:** All datasets and future model scores represent computational hypotheses for laboratory follow-up, not medical advice or clinical decision support.
        7. **DepMap Copy-Number Exclusion:** `OmicsCNGene.csv` (1.33 GB) exceeded free-tier download size guardrails and was skipped; structural copy-number loss cannot be evaluated yet.
        8. **No Paired Perturbation Surface Proteomics:** Public datasets measure either baseline B-cell surfaceome (`PXD016800`) or post-KO bulk RNA (`GSE191007`), leaving experimental surface-protein restoration unverified.
        9. **Drug Candidates Are Hypotheses Only:** Without direct B-ALL drug-induced surface CD19 assays, small-molecule compounds derived from DGIdb/Tahoe-100M/ChEMBL are capped (`<= 0.45`) as mechanistic hypotheses.
        10. **Sample-Size Constraints:** `GSE153670` holds 27 B-ALL patients (`CR=19, NR=8`), `GSE153697` originates from 1 longitudinal patient across 2 timepoints, and `GSE255306` compares `n=1` resistant vs `n=1` parental REH cultures.
        """
    )


render_page()
