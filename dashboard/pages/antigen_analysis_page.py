"""Section 2 — Antigen Analysis: antigen escape, expression models & CellGemma audit."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

from dashboard.ui_components import (
    empty_state_panel,
    page_header,
    scientific_chart_container,
    scientific_disclaimer,
)
from src.visualization.phase51_charts import (
    chart_cellgemma_benchmark,
    chart_gse153697_escape,
    chart_gse73578_patient_ms4a1,
    chart_probeset_forest_gse78234,
    chart_rna_vs_abseq_gse302493,
)

_REPO_ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    page_header(
        "Antigen Analysis",
        "Inspect antigen escape, gene expression across B-ALL models, and CellGemma outputs. Choose a focus area below to view the primary chart.",
    )

    view = st.segmented_control(
        "Focus area",
        options=["Antigen escape", "Expression & models", "CellGemma outputs"],
        default="Antigen escape",
        label_visibility="collapsed",
        key="aa_view",
    ) or "Antigen escape"

    if view == "Antigen escape":
        ch = chart_rna_vs_abseq_gse302493()
        if ch is not None:
            scientific_chart_container(
                "RNA vs surface protein at untreated baseline (GSE302493, 21,522 cells)",
                "Baseline RNA alone misses substantial surface protein variation (for example, CD33: 92.9% AbSeq surface vs 7.0% scRNA).",
                lambda: st.altair_chart(ch, width="stretch"),
            )
        else:
            empty_state_panel("Chart data unavailable", "GSE302493 baseline summary file was not found.", status_badge="MISSING")

        with st.expander("Technical details"):
            c_sc = chart_gse153697_escape()
            if c_sc is not None:
                scientific_chart_container(
                    "Sorted relapse populations (GSE153697, n=1 patient)",
                    "Zero scRNA counts reflect both dropout and transcriptional loss, not confirmed surface negativity.",
                    lambda: st.altair_chart(c_sc, width="stretch"),
                )
            inv = _REPO_ROOT / "reports" / "phase49" / "phase49_dataset_inventory.csv"
            if inv.exists():
                st.dataframe(pd.read_csv(inv), width="stretch", hide_index=True)

        with st.expander("Learn more"):
            st.write(
                "Measuring mRNA does not prove a CAR-T target protein sits on the cell surface. "
                "This section compares single-cell RNA counts with baseline antibody-derived tag (AbSeq) surface measurements "
                "so researchers can separate real antigen loss from RNA dropout before designing drug assays."
            )

    elif view == "Expression & models":
        ch = chart_gse73578_patient_ms4a1()
        if ch is not None:
            scientific_chart_container(
                "Paired primary B-ALL patient MS4A1 response (GSE73578, n=36 patients)",
                "Glucocorticoid RNA trajectories (not HDACi). Patient median rises by +1.05 log2 at 24 hours.",
                lambda: st.altair_chart(ch, width="stretch"),
            )
        else:
            empty_state_panel("Chart data unavailable", "GSE73578 trajectory summary file was not found.", status_badge="MISSING")

        with st.expander("Technical details"):
            c_prb = chart_probeset_forest_gse78234()
            if c_prb is not None:
                scientific_chart_container(
                    "Panobinostat MS4A1 probesets across cell lines (GSE78234)",
                    "KOPN-8 rises consistently across probesets while REH and SEM remain near zero (I^2 = 98.8%).",
                    lambda: st.altair_chart(c_prb, width="stretch"),
                )
            mech = _REPO_ROOT / "reports" / "phase49" / "phase49_mechanisms_table.csv"
            if mech.exists():
                st.dataframe(pd.read_csv(mech), width="stretch", hide_index=True)

        with st.expander("Learn more"):
            st.write(
                "Cell-line results often diverge across genetic subtypes. Comparing multiple models and primary patient "
                "trajectories highlights which expression shifts replicate broadly and which depend on one cell line."
            )

    else:
        scientific_disclaimer(
            "CellGemma Stage 1 ran technically on 17 NALM6 targets, but its ranking weight remains 0.00 until a matched B-ALL decoder is available."
        )
        ch = chart_cellgemma_benchmark()
        if ch is not None:
            scientific_chart_container(
                "CellGemma Stage 1 signature overlap benchmark (weight = 0.00)",
                "Fisher exact odds ratio vs independent B-ALL signatures. Same-line baseline expression confounds overlap.",
                lambda: st.altair_chart(ch, width="stretch"),
            )
        else:
            empty_state_panel("Benchmark unavailable", "CellGemma multi-benchmark file was not found.", status_badge="MISSING")

        with st.expander("Technical details"):
            qc = _REPO_ROOT / "reports" / "phase28" / "phase28_qc_summary.csv"
            if qc.exists():
                st.dataframe(pd.read_csv(qc), width="stretch", hide_index=True)

        with st.expander("Learn more"):
            st.write(
                "Google's public CellGemma checkpoints lack a B-ALL-specific expression decoder. "
                "To prevent overclaiming, CellGemma outputs are audited transparently here for technical quality only and carry zero weight in drug rankings."
            )


main()
