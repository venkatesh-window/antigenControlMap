"""Section 6 — Reports: downloadable research outputs, provenance QC & historical archive."""

from __future__ import annotations

import json
import runpy
from pathlib import Path

import pandas as pd
import streamlit as st

from dashboard.ui_components import (
    animated_metric_card,
    page_header,
    scientific_disclaimer,
)
from src.visualization.phase51_charts import load_platform_live_stats

_REPO_ROOT = Path(__file__).resolve().parents[2]

_DOWNLOADS: list[tuple[str, str, str]] = [
    ("Phase 50 Priority Decisions (CSV)", "reports/phase50/phase50_l0_l7_priority_decisions.csv", "text/csv"),
    ("Phase 50 Experimental Program (CSV)", "reports/phase50/phase50_experimental_program.csv", "text/csv"),
    ("Phase 50 Safety Table (CSV)", "reports/phase50/phase50_four_layer_safety_table.csv", "text/csv"),
    ("Phase 49 Mechanisms Table (CSV)", "reports/phase49/phase49_mechanisms_table.csv", "text/csv"),
    ("Phase 29 Frozen Queue (CSV)", "reports/phase29/phase29_drug_target_antigen_hypotheses.csv", "text/csv"),
    ("Phase 28 CellGemma QC (CSV)", "reports/phase28/phase28_qc_summary.csv", "text/csv"),
    ("Phase 51 UI Component Inventory (CSV)", "reports/phase51/phase51_ui_component_inventory.csv", "text/csv"),
    ("Phase 51 Implementation Report (MD)", "reports/phase51/phase51_implementation_report.md", "text/markdown"),
]

_LEGACY_ARCHIVE: dict[str, str] = {
    "Phase 29 Drug Prioritization Explorer": "dashboard/pages/phase29_drug_prioritization_page.py",
    "Phase 46-50 Unified Discovery & Validation Explorer": "dashboard/pages/phase46_47_corrected_discovery_page.py",
    "Phase 51 Detailed Candidate Atlas": "dashboard/pages/phase51_candidate_showcase_page.py",
    "Phase 51 Full Flow & CAR-T Studio": "dashboard/pages/phase51_flow_lab_page.py",
    "Dataset Registry & Discovery (Phase 1)": "dashboard/pages/dataset_discovery_page.py",
    "Pillar & Measurement Matrix": "dashboard/pages/pillar_coverage_page.py",
    "Processed Datasets (Phase 2)": "dashboard/pages/processed_datasets_page.py",
    "CD19 Expression & DE (Phase 3)": "dashboard/pages/cd19_expression_and_de_page.py",
    "Cross-Dataset Validation": "dashboard/pages/cross_dataset_validation_page.py",
    "Phase 13 Evidence Ledger": "dashboard/pages/phase13_research_overview_page.py",
    "Phase 14 Escape, CITE-seq & ATAC": "dashboard/pages/phase14_multimodal_explorer_page.py",
    "Phase 15 CellGemma Execution & Validation": "dashboard/pages/phase15_execution_and_validation_page.py",
    "Scientific Limitations & Sources": "dashboard/pages/limitations_and_sources_page.py",
}


def main() -> None:
    page_header(
        "Reports",
        "Download verified research outputs, check artifact provenance integrity, or open detailed historical phase explorers on demand.",
    )

    stats = load_platform_live_stats()
    k1, k2, k3 = st.columns(3, gap="medium")
    with k1:
        animated_metric_card("Verified artifact hashes", stats["verified_artifact_hashes"], "21 frozen manifests intact", tone="emerald")
    with k2:
        animated_metric_card("CellGemma weight", "0.00", "Technical audit only", tone="violet")
    with k3:
        animated_metric_card("Validation status", "Awaiting Lab", "Zero fabricated results", tone="amber")

    st.markdown("#### Download core outputs")
    cols = st.columns(2, gap="medium")
    for idx, (label, rel_path, mime) in enumerate(_DOWNLOADS):
        fp = _REPO_ROOT / rel_path
        with cols[idx % 2]:
            if fp.exists():
                st.download_button(
                    label,
                    data=fp.read_bytes(),
                    file_name=fp.name,
                    mime=mime,
                    key=f"rep_dl_{idx}",
                    width="stretch",
                )
            else:
                st.caption(f"Unavailable: `{rel_path}`")

    with st.expander("Technical details — provenance & QC summaries"):
        p50_sum = _REPO_ROOT / "reports" / "phase50" / "phase50_summary.json"
        if p50_sum.exists():
            st.markdown("**Phase 50 summary JSON**")
            st.json(json.loads(p50_sum.read_text(encoding="utf-8")))
        inv = _REPO_ROOT / "reports" / "phase51" / "phase51_ui_component_inventory.csv"
        if inv.exists():
            st.markdown("**UI component inventory**")
            st.dataframe(pd.read_csv(inv), width="stretch", hide_index=True)

    with st.expander("Historical phase archive (Phases 0-50)"):
        st.caption(
            "All earlier research pages remain preserved here without cluttering primary navigation."
        )
        choice = st.selectbox(
            "Choose a historical explorer",
            options=["(Select a page to view)"] + list(_LEGACY_ARCHIVE.keys()),
            key="rep_archive_sel",
        )
        if choice != "(Select a page to view)":
            target = _REPO_ROOT / _LEGACY_ARCHIVE[choice]
            if target.exists():
                runpy.run_path(str(target), run_name="__main__")
            else:
                st.error(f"Missing page file: `{_LEGACY_ARCHIVE[choice]}`")

    scientific_disclaimer(
        "All downloaded tables reflect computational public-data analyses only unless accompanied by validated real laboratory uploads."
    )


main()
