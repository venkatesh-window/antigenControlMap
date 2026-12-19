"""Phase 14 Page 4: Secondary Escape, GTEx/HPA Safety, Validation, AntigenBench, Ledger & Exports."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from config.settings import get_settings
from src.visualization.phase14_views import (
    format_nan_honest_table,
    load_p14_csv,
    load_p14_json,
    render_p14_csv_download,
    render_p14_header_banner,
)


def main() -> None:
    st.title("Phase 14: Safety, Independent Validation, AntigenBench & Exports")
    render_p14_header_banner()
    cfg = get_settings()
    fig_dir = cfg.reports_dir / "phase14" / "figures"

    tabs = st.tabs(
        [
            "15. Secondary Antigen Risk",
            "16. Normal-Tissue Safety",
            "17. Independent Validation",
            "18. AntigenBench",
            "19. Evidence Ledger",
            "20. Downloadable Reports",
        ]
    )

    with tabs[0]:
        st.subheader("Seven-Antigen Escape & Collateral Loss Risk (`CD19, CD22, MS4A1, CD79A, CD72, CD276, GPNMB`)")
        sec_df, _ = load_p14_csv("phase14_secondary_antigen_risk.csv")
        if sec_df is not None:
            st.dataframe(format_nan_honest_table(sec_df), use_container_width=True, hide_index=True)
            render_p14_csv_download(sec_df, "Download Secondary Antigen Risk CSV", "phase14_secondary_antigen_risk.csv", "p14_dl_sec")

    with tabs[1]:
        st.subheader("GTEx v8 (54 Tissues) + HPA v24+ (51 Tissues) Normal-Tissue Safety")
        gtex_df, _ = load_p14_csv("gtex_v8_safety_summary.csv")
        if gtex_df is not None:
            st.dataframe(format_nan_honest_table(gtex_df), use_container_width=True, hide_index=True)
            render_p14_csv_download(gtex_df, "Download GTEx v8 Safety CSV", "gtex_v8_safety_summary.csv", "p14_dl_gtex")
        f4 = fig_dir / "p14_fig4_gtex_vs_hpa_safety.png"
        if f4.exists():
            st.image(str(f4), caption="GTEx v8 vs HPA v24+ healthy non-lymphoid tissue counts (>=10 TPM/nTPM)")

    with tabs[2]:
        st.subheader("Data-Leakage & Split Independence Audit")
        lk_df, _ = load_p14_csv("phase14_leakage_audit.csv")
        if lk_df is not None:
            st.dataframe(format_nan_honest_table(lk_df), use_container_width=True, hide_index=True)
            render_p14_csv_download(lk_df, "Download Leakage Audit CSV", "phase14_leakage_audit.csv", "p14_dl_lk")

    with tabs[3]:
        st.subheader("AntigenBench: Ground-Truth Benchmarks vs Hypotheses")
        ab_m, _ = load_p14_json("antigenbench_metrics.json")
        if ab_m:
            c1, c2, c3, c4 = st.columns(4)
            c1.metric("Top-5 Reg Recovery", str(ab_m.get("top5_regulator_recovery", "N/A")))
            c2.metric("Top-10 Reg Recovery", str(ab_m.get("top10_regulator_recovery", "N/A")))
            c3.metric("Top-5 Drug Recovery", str(ab_m.get("top5_drug_recovery", "N/A")))
            c4.metric("Top-10 Drug Recovery", str(ab_m.get("top10_drug_recovery", "N/A")))
            st.caption(str(ab_m.get("two_route_agreement_improvement", "")))
        ab_df, _ = load_p14_csv("antigenbench.csv")
        if ab_df is not None:
            st.dataframe(format_nan_honest_table(ab_df), use_container_width=True, hide_index=True)
            render_p14_csv_download(ab_df, "Download AntigenBench CSV", "antigenbench.csv", "p14_dl_ab")

    with tabs[4]:
        st.subheader("Master Evidence Ledger (Phase 13 285 Records + Phase 14 Provenance)")
        led_p = cfg.reports_dir / "phase13" / "master_evidence_ledger.csv"
        if led_p.exists():
            led_df = pd.read_csv(led_p)
            st.caption(f"Loaded {len(led_df)} deduplicated Phase 13 source-verified ledger records.")
            st.dataframe(format_nan_honest_table(led_df), use_container_width=True, hide_index=True)
            render_p14_csv_download(led_df, "Download Master Evidence Ledger CSV", "master_evidence_ledger.csv", "p14_dl_led")

    with tabs[5]:
        st.subheader("Downloadable Phase 14 Research Reports")
        for md_name in (
            "PHASE14_PLAN.md",
            "PHASE14_PROGRESS.md",
            "PHASE14_FINAL_REPORT.md",
            "DATASET_INTEGRATION_REPORT.md",
            "CELLGEMMA_INFERENCE_REPORT.md",
            "SCIENTIFIC_VALIDATION_REPORT.md",
            "DATA_PROVENANCE.md",
            "LIMITATIONS.md",
            "REPRODUCIBILITY.md",
        ):
            mp = cfg.project_root / md_name
            if mp.exists():
                st.download_button(
                    label=f"Download {md_name}",
                    data=mp.read_bytes(),
                    file_name=md_name,
                    mime="text/markdown",
                    key=f"p14_md_{md_name}",
                )


if __name__ == "__main__":
    main()
