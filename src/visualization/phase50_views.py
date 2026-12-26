"""Streamlit rendering helpers for Phase 50 (10 tabs, zero frozen overwrites)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import streamlit as st


def render_phase50_view(report_dir: Path | None = None) -> None:
    """Render all 10 Phase 50 experimental readiness, flow, concordance, washout & CAR-T views."""
    p50 = report_dir or Path("reports/phase50")
    sj = p50 / "phase50_summary.json"
    if not sj.exists():
        st.error("Missing Phase 50 outputs. Run `python -m src.pipeline.phase50.run_phase50`.")
        return

    s50 = json.loads(sj.read_text(encoding="utf-8"))
    hist = s50.get("historical_manifests", {})

    k1, k2, k3, k4, k5 = st.columns(5)
    k1.metric("Phase 50 QC", f"{s50.get('qc_passed', 0)}/{s50.get('qc_total', 0)}")
    k2.metric("Post-Tx Flow/FCS", "AWAITING DATA")
    k3.metric("CAR-T Functional", "AWAITING DATA")
    k4.metric("CellGemma Weight", "0.00")
    k5.metric("Hist. Manifests", f"{hist.get('ok', 0)} OK")

    st.caption(
        "Experimental readiness framework (frozen Phase 29-49 outputs untouched). "
        "Zero fabricated fluorescence, washout, or CAR-T killing values."
    )

    def _csv_box(filename: str, key: str, caption: str | None = None) -> None:
        fp = p50 / filename
        if not fp.exists():
            st.warning(f"Missing `{filename}`.")
            return
        if caption:
            st.caption(caption)
        st.dataframe(pd.read_csv(fp), width="stretch", hide_index=True)
        st.download_button(
            f"Export {filename}",
            data=fp.read_bytes(),
            file_name=filename,
            mime="text/csv",
            key=f"p50_dl_{key}",
        )

    tabs = st.tabs([
        "1. Candidate Program",
        "2. Dose & Time Design",
        "3. Flow Cytometry & FCS",
        "4. Surface Density (MESF)",
        "5. RNA-Protein Concordance",
        "6. Washout Durability",
        "7. Viability & Collateral",
        "8. CAR-T & Carryover",
        "9. Safety (4-Layer)",
        "10. L0-L7 GO/HOLD/NO-GO",
    ])

    with tabs[0]:
        st.subheader("Phase 50 Candidate-Specific Experimental Program")
        _csv_box("phase50_experimental_program.csv", "prog", "Separates discovery, replication, negative/sentinel, and KO controls (n>=3 bio reps, 4 preferred).")
        st.markdown("#### Predefined Primary Endpoints (Locked Before Real Data Analysis)")
        _csv_box("phase50_predefined_endpoints.csv", "ep")

    with tabs[1]:
        st.subheader("Viability-Aware Dose-Response & Time-Course Design")
        st.info("Doses >=70% live-singlet viability AND no severe collateral CD19/PAX5 drop (`>= -0.415 log2`) are required; max RNA fold change alone is rejected.")
        p49_dr = Path("reports/phase49/phase49_real_dose_time_rna.csv")
        if p49_dr.exists():
            st.markdown("#### Existing Real RNA Dose/Time Points (Reference ONLY — NOT Viability or Surface Protein)")
            st.dataframe(pd.read_csv(p49_dr), width="stretch", hide_index=True)

    with tabs[2]:
        st.subheader("FCS 2.0/3.0/3.1 Flow-Cytometry Pipeline (`AWAITING_REAL_EXPERIMENTAL_DATA`)")
        st.warning("Pure-Python FCS parser (`src/pipeline/phase50/flow_cytometry.py`) supports binary HEADER/TEXT/DATA parsing, `$SPILLOVER` matrix validation, inverse compensation, singlet + live/dead gating, and bio-rep aggregation. Upload real CSV/FCS via Phase 29 Explorer Tabs 6-7 or `validate_phase50_lab_upload()`.")
        _csv_box("phase50_public_flow_dataset_inventory.csv", "pub_inv")

    with tabs[3]:
        st.subheader("Calibrated Surface-Antigen Density (`MESF` / `ABC`) vs Ordinary `MFI`")
        st.info("Quantibrite/MESF bead log-log calibration requires `R^2 >= 0.98` and `>=3` positive bead populations. Without beads, measurements remain tagged `ORDINARY_FLUORESCENCE_INTENSITY_NOT_CALIBRATED_MESF`.")
        for tname in s50.get("templates", []):
            tp = p50 / "templates" / tname
            if tp.exists():
                st.download_button(f"Download Template: {tname}", data=tp.read_bytes(), file_name=tname, mime="text/csv", key=f"p50_tpl_{tname}")

    with tabs[4]:
        st.subheader("Cross-Modality RNA vs Surface-Protein Concordance")
        fig1 = p50 / "figures" / "fig1_phase50_real_rna_vs_abseq_decoupling.png"
        if fig1.exists():
            st.image(str(fig1))
        _csv_box("phase50_rna_protein_concordance.csv", "rna_prot", "Baseline/relapse pairings ONLY — zero post-drug HDACi flow pairings exist yet.")

    with tabs[5]:
        st.subheader("Drug Washout & Durability Classifier (`AWAITING_REAL_EXPERIMENTAL_DATA`)")
        st.info("Outcomes: `TRANSIENT_RNA_INDUCTION`, `TRANSIENT_SURFACE_INDUCTION`, `DURABLE_SURFACE_RESTORATION`, `NO_RESTORATION`, `INCONCLUSIVE`. Durable restoration requires `>=24 h` washout, viability `>=70%`, `MESF log2FC >= +0.585`, and `>=50%` endpoint retention across `n>=3` bio reps.")

    with tabs[6]:
        st.subheader("Simultaneous 10-Marker Collateral Antigen & B-Cell Identity Monitor")
        fig2 = p50 / "figures" / "fig2_phase50_collateral_identity_tradeoff.png"
        if fig2.exists():
            st.image(str(fig2))
        _csv_box("phase50_collateral_identity_monitor.csv", "coll", "Flags any CD22 increase accompanied by PAX5/EBF1/IKZF1/CD19 suppression.")

    with tabs[7]:
        st.subheader("4-Factor Carryover-Controlled CAR-T Functional Validation (`AWAITING_REAL_EXPERIMENTAL_DATA`)")
        st.warning("Separates: (1) target-antigen density gain, (2) direct drug toxicity, (3) antigen-independent susceptibility (`KO-NEG` delta), and (4) drug carryover (`conditioned washout supernatant <= +5 pp`). Requires `>=2` donors, `UTD`, `CAR-T-only`, `UNT`, `washout`, and `KO-NEG` controls.")

    with tabs[8]:
        st.subheader("4-Layer Normal-Tissue Safety Table (`CD33` Myeloid Priority)")
        _csv_box("phase50_four_layer_safety.csv", "safety4", "Normal-tissue RNA, surface/IHC, drug-induced normal changes (unmeasured), and clinical toxicity strictly separated.")

    with tabs[9]:
        st.subheader("Phase 50 Separate L0-L7 GO/HOLD/NO-GO Decisions & QC")
        fig3 = p50 / "figures" / "fig3_phase50_l0_l7_readiness_gap.png"
        if fig3.exists():
            st.image(str(fig3))
        _csv_box("phase50_l0_l7_priority_decisions.csv", "decisions", "Separate from frozen Phase 29 & Phase 49 tables; zero auto-promotion.")
        st.dataframe(pd.DataFrame(s50.get("qc_checks", [])), width="stretch", hide_index=True)
        st.download_button("Export phase50_summary.json", data=sj.read_bytes(), file_name="phase50_summary.json", mime="application/json", key="p50_dl_sum")
