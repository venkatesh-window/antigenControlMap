"""Phase 14 Page 3: CellGemma Monitor, Virtual CRISPR, Regulator/Drug Ranking & Two-Route Agreement."""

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
    st.title("Phase 14: CellGemma Monitor, Regulators & Two-Route Drug Ranking")
    render_p14_header_banner()
    fig_dir = get_settings().reports_dir / "phase14" / "figures"

    tabs = st.tabs(
        [
            "10. CellGemma Monitor",
            "11. Virtual CRISPR Screen",
            "12. Regulator Ranking",
            "13. Drug Candidate Ranking",
            "14. Two-Route Agreement",
        ]
    )

    with tabs[0]:
        st.subheader("Live CellGemma Hardware, Revision & Decoder Compatibility Monitor")
        aud, _ = load_p14_json("phase14_cellgemma_audit.json")
        if aud:
            c1, c2, c3 = st.columns(3)
            c1.metric("Execution Status", str(aud.get("execution_status", "NOT EXECUTED")))
            c2.metric("B-ALL Decoder Exists", str(aud.get("b_all_decoder_exists", False)))
            c3.metric("Executed / Planned Pilots", f"{aud.get('executed_perturbations', 0)}/{aud.get('planned_pilot_perturbations', 0)}")
            lh = aud.get("local_hardware", {})
            st.markdown("**Local Hardware Blockers:**")
            for b in lh.get("blockers", []):
                st.write(f"- {b}")
        dec_df, _ = load_p14_csv("phase14_decoder_compatibility.csv")
        if dec_df is not None:
            st.dataframe(format_nan_honest_table(dec_df), use_container_width=True, hide_index=True)

    with tabs[1]:
        st.subheader("Virtual CRISPR Perturbation Pilot Matrix (All Unexecuted Values Preserved as NaN)")
        p_df, _ = load_p14_csv("phase14_cellgemma_pilot_predictions.csv")
        if p_df is not None:
            crispr = p_df[p_df["perturbation_type"] == "crispr_genetic"]
            st.dataframe(format_nan_honest_table(crispr), use_container_width=True, hide_index=True)
            render_p14_csv_download(p_df, "Download Pilot Matrix CSV", "phase14_cellgemma_pilot_predictions.csv", "p14_dl_cg")

    with tabs[2]:
        st.subheader("Upgraded Six-Pillar Regulator Ranking (Bootstrap CIs, Sensitivity & Ablation)")
        rk_df, _ = load_p14_csv("phase14_regulator_ranking.csv")
        stab, _ = load_p14_json("phase14_ranking_stability.json")
        if stab:
            st.caption(f"Multi-seed rank stability Spearman rho: {stab.get('seed_stability', {})}")
        if rk_df is not None:
            st.dataframe(format_nan_honest_table(rk_df), use_container_width=True, hide_index=True)
            render_p14_csv_download(rk_df, "Download Regulator Ranking CSV", "phase14_regulator_ranking.csv", "p14_dl_rk")
        f5 = fig_dir / "p14_fig5_ranking_bootstrap_ci.png"
        if f5.exists():
            st.image(str(f5), caption="Top 15 regulators with 95% inter-pillar bootstrap CI and 0.70 surface-proof cap")

    with tabs[3]:
        st.subheader("Drug Candidate Ranking (ChEMBL MoA + Safety + Secondary Escape Penalty)")
        dr_df, _ = load_p14_csv("phase14_two_route_drug_ranking.csv")
        if dr_df is not None:
            st.dataframe(format_nan_honest_table(dr_df), use_container_width=True, hide_index=True)
            render_p14_csv_download(dr_df, "Download Drug Ranking CSV", "phase14_two_route_drug_ranking.csv", "p14_dl_dr")

    with tabs[4]:
        st.subheader("Two-Route Agreement Status (Direct CellGemma vs Regulator-to-Drug Route)")
        dr_df, _ = load_p14_csv("phase14_two_route_drug_ranking.csv")
        if dr_df is not None:
            counts = dr_df["two_route_agreement_tier"].value_counts().reset_index()
            counts.columns = ["Agreement Tier", "Compound Count"]
            st.dataframe(counts, use_container_width=True, hide_index=True)
            st.info("HIGH_CONFIDENCE_TWO_ROUTE requires BOTH Route 1 (CellGemma) and Route 2 (Regulator-to-Drug MoA) executed and concordant. Currently Route 1 is NOT EXECUTED, so 0 compounds qualify for HIGH_CONFIDENCE_TWO_ROUTE.")


if __name__ == "__main__":
    main()
