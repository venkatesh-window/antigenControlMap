"""Streamlit rendering helpers for Phase 49 (10 tabs, zero frozen overwrites)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import streamlit as st


def render_phase49_view(report_dir: Path | None = None) -> None:
    """Render all 10 Phase 49 validation, escape, safety, and L0-L7 decision views."""
    p49 = report_dir or Path("reports/phase49")
    sj = p49 / "phase49_summary.json"
    if not sj.exists():
        st.error("Missing Phase 49 outputs. Run `python -m src.pipeline.phase49.run_phase49`.")
        return

    s49 = json.loads(sj.read_text(encoding="utf-8"))
    hist = s49.get("historical_manifests", {})

    k1, k2, k3, k4, k5 = st.columns(5)
    k1.metric("Phase 49 QC", f"{s49.get('qc_passed', 0)}/{s49.get('qc_total', 0)}")
    k2.metric("Post-Tx Surface", "0 Datasets")
    k3.metric("CAR-T Status", "AWAITING DATA")
    k4.metric("CellGemma Weight", "0.00")
    k5.metric("Hist. Manifests", f"{hist.get('ok', 0)} OK")

    st.caption(
        "Separate Phase 49 L0-L7 evidence ladder (frozen Phase 29, 46-47, and 48 outputs untouched). "
        "RNA-only evidence CANNOT qualify as surface restoration or experimental success."
    )

    def _csv_box(filename: str, key: str, caption: str | None = None) -> pd.DataFrame:
        fp = p49 / filename
        if not fp.exists():
            st.warning(f"Missing `{filename}`.")
            return pd.DataFrame()
        df = pd.read_csv(fp)
        if caption:
            st.caption(caption)
        st.dataframe(df, width="stretch", hide_index=True)
        st.download_button(
            f"Export {filename}",
            data=fp.read_bytes(),
            file_name=filename,
            mime="text/csv",
            key=f"p49_dl_{key}",
        )
        return df

    tabs = st.tabs([
        "1. Patient/PDX Validation",
        "2. Entinostat & Romidepsin CD22",
        "3. Panobinostat MS4A1",
        "4. HDACi Collateral Effects",
        "5. Single-Cell Escape",
        "6. RNA vs Protein (5-Tier)",
        "7. Dose/Time/Washout",
        "8. CAR-T Functional",
        "9. Safety & Normal Tissue",
        "10. L0-L7 GO/HOLD/NO-GO",
    ])

    with tabs[0]:
        st.subheader("Independent Patient & PDX Evidence (Anti-Pseudoreplication)")
        _csv_box("phase49_patient_pdx_validation.csv", "pat_pdx", "n_independent_patients_or_pdx distinguishes donors from mice/cells.")
        st.markdown("#### `GSE73578` Paired Primary Childhood B-ALL GC Trajectories (`0 -> 6 -> 24 h`)")
        fig3 = p49 / "figures" / "fig3_gse73578_patient_gc_trajectories.png"
        if fig3.exists():
            st.image(str(fig3))
        _csv_box("phase49_gse73578_patient_trajectories.csv", "g73578_traj")

    with tabs[1]:
        st.subheader("Entinostat (`GSE297397`) & Romidepsin (`GSE234091`) -> `CD22`")
        fig2 = p49 / "figures" / "fig2_entinostat_arid5b_romidepsin_concordance.png"
        if fig2.exists():
            st.image(str(fig2))
        st.markdown("#### `GSE297397` Entinostat (`500 nM`, `24 h`, `n=3`) & `ARID5B-KO`")
        st.json(s49.get("entinostat_summary", {}))
        _csv_box("phase49_entinostat_arid5b_panel.csv", "ent_panel")
        st.markdown("#### `GSE234091` Romidepsin (`2 nM`, `16 h`) WT vs `TP53-KO` & `RCH-ACV`")
        st.json(s49.get("romidepsin_summary", {}))
        _csv_box("phase49_romidepsin_deep_panel.csv", "rom_panel")
        _csv_box("phase49_romidepsin_combo_comparison.csv", "rom_combo")

    with tabs[2]:
        st.subheader("Panobinostat -> `MS4A1` (`GSE78234`, `GSE26790`, `GSE138177 n=1`)")
        fig5 = p49 / "figures" / "fig5_panobinostat_ms4a1_probeset_forest.png"
        if fig5.exists():
            st.image(str(fig5))
        st.json(s49.get("panobinostat_summary", {}))
        _csv_box("phase49_panobinostat_lodo_loco.csv", "pano_lodo")
        _csv_box("phase49_panobinostat_probeset_forest.csv", "pano_probes")
        _csv_box("phase49_gse138177_mllr_hdaci_exploratory.csv", "g138", "n=1/drug arm EXPLORATORY ONLY — zero p-values claimed.")

    with tabs[3]:
        st.subheader("Class-I vs Pan-HDACi Collateral & Mechanistic Comparison (Unpooled)")
        fig1 = p49 / "figures" / "fig1_hdaci_class_comparison_heatmap.png"
        if fig1.exists():
            st.image(str(fig1))
        _csv_box("phase49_hdaci_class_comparison.csv", "hdaci_comp")
        _csv_box("phase49_mechanisms_table.csv", "mechs")

    with tabs[4]:
        st.subheader("Single-Cell Antigen Escape (`GSE153697` `hash.ID` + `clusters`, `n=1` Patient) & `GSE302493` AbSeq")
        fig4 = p49 / "figures" / "fig4_gse153697_hash_escape_dropout_caveat.png"
        if fig4.exists():
            st.image(str(fig4))
        _csv_box("phase49_gse153697_coexpression_escape.csv", "sc_co", "Zero scRNA transcript count != biologically surface-negative cell (dropout inflates %==0).")
        _csv_box("phase49_gse153697_sc_distributions.csv", "sc_dist")
        st.markdown("#### `GSE302493` Adult B-ALL PDLTC Baseline BD AbSeq (`ALL-BV`, Untreated — NOT Post-Drug)")
        _csv_box("phase49_gse302493_abseq_baseline.csv", "abseq302")

    with tabs[5]:
        st.subheader("Strict 5-Tier Antigen Evidence Matrix (10 Antigens: A-E Separated)")
        _csv_box("phase49_five_tier_antigen_matrix.csv", "five_tier")
        st.info("Post-treatment surface protein (Tier D) and durable post-washout surface protein (Tier E) remain `NOT_EXPERIMENTALLY_MEASURED`.")

    with tabs[6]:
        st.subheader("Real RNA Dose/Time Points & Experimental Design Templates (Zero Invented EC50/IC50)")
        _csv_box("phase49_real_dose_time_rna.csv", "dose_real")
        _csv_box("phase49_experimental_templates.csv", "dose_tpl")

    with tabs[7]:
        st.subheader("CAR-T Functional Validation & Real Data Upload Readiness")
        st.warning(
            "Status: **`AWAITING_REAL_EXPERIMENTAL_DATA`**. Zero CAR-T co-culture killing or cytokine assays fabricated. "
            "Use Phase 29 Explorer Tabs 6-7 (`Phase 37`/`38`) or `src/pipeline/phase49/surface_dose_cart_safety.py` "
            "(`validate_phase49_real_upload`) for real laboratory CSV ingestion (rejects malformed & synthetic files)."
        )
        st.json(s49.get("external_gap_summary", {}))

    with tabs[8]:
        st.subheader("Expanded 10-Antigen Normal-Tissue Safety Profile (`CD33` Myeloid Priority)")
        fig6 = p49 / "figures" / "fig6_expanded_10antigen_safety_rna.png"
        if fig6.exists():
            st.image(str(fig6))
        _csv_box("phase49_expanded_safety_10antigens.csv", "safety10")

    with tabs[9]:
        st.subheader("Phase 49 L0-L7 Decisions, Dataset Inventory, Robustness & QC")
        _csv_box("phase49_l0_l7_go_hold_nogo_decisions.csv", "decisions", "GO denotes prospective wet-lab validation prioritization ONLY — NOT proven experimental success.")
        _csv_box("phase49_statistical_robustness.csv", "robustness")
        _csv_box("phase49_dataset_inventory.csv", "inventory")
        st.markdown("#### Automated Phase 49 QC Checks")
        st.dataframe(pd.DataFrame(s49.get("qc_checks", [])), width="stretch", hide_index=True)
        st.download_button(
            "Export phase49_summary.json",
            data=sj.read_bytes(),
            file_name="phase49_summary.json",
            mime="application/json",
            key="p49_dl_sum_json",
        )
