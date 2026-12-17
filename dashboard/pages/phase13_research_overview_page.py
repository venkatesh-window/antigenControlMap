"""Phase 13 Scientific Evidence Integration & Final Research Overview Dashboard Page."""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import streamlit as st

from config.settings import get_settings
from src.visualization.phase13_views import (
    format_nan_honest_table,
    format_phase9_status_pill,
    load_phase13_csv,
    render_phase13_status_banner,
)


def main() -> None:
    st.title("Phase 13: Scientific Evidence Integration & Research Overview")
    audit, manifest = render_phase13_status_banner()
    if not audit:
        return

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Master Ledger Records", str((manifest or {}).get("ledger_record_count", 0)))
    c2.metric("Drug Hypotheses Audited", str((manifest or {}).get("drug_review_count", 0)))
    c3.metric("CellGemma Executed Runs", f"{audit.get('phase12_executed_perturbations', 0)}/{audit.get('phase12_planned_perturbations', 13)}")
    c4.metric("Wet-Lab Validations", str(audit.get("wetlab_experimentally_validated_count", 0)))

    tabs = st.tabs(
        [
            "1. Execution & Gaps",
            "2. Evidence Ledger",
            "3. Six-Pillar Ranking",
            "4. 82-Drug Audit & Escape",
            "5. Publication Figures",
        ]
    )

    with tabs[0]:
        st.subheader("Project Completion Status (Computational vs Cloud GPU vs Wet-Lab)")
        acts = audit.get("activities") or []
        if acts:
            act_df = pd.DataFrame(acts)[["phase", "activity", "status_label", "evidence", "source_artifact"]]
            act_df["badge"] = act_df["status_label"].map(format_phase9_status_pill)
            st.dataframe(act_df, use_container_width=True, hide_index=True)

        st.subheader("Outstanding Validation & Scientific Gaps")
        st.markdown(
            "- **Cloud CellGemma Inference (`deferred`):** `0/13` planned perturbations executed on free Colab T4 / Kaggle T4 x2; unexecuted values preserved strictly as `NaN`.\n"
            "- **Out-of-Context Decoders:** Zero B-ALL-specific decoder exists in `google/cellgemma-e4b`; `jurkat` (T-ALL) and `tahoe` (solid tumor) carry mandatory context-mismatch warnings.\n"
            "- **Surface CD19 Restoration (`not_executed`):** `GSE302493` AbSeq shows single-cell mRNA-to-surface decoupling (`CD19 rho=0.125`, `CD22 rho=0.0113` across `42,999` cells, `n=2` mice); post-treatment flow/CAR-T cytolysis has not been performed.\n"
            "- **Legacy Phase 11 (`not_executed`):** Confirmed absent in Git history and consolidated directly into Phase 13."
        )

    with tabs[1]:
        st.subheader("Master Scientific Evidence Ledger (Deduplicated & Source-Verified)")
        ledger_df, _ = load_phase13_csv("master_evidence_ledger.csv")
        if ledger_df is not None and not ledger_df.empty:
            fcol1, fcol2 = st.columns(2)
            pillars = ["ALL"] + sorted(ledger_df["pillar"].dropna().unique().tolist())
            layers = ["ALL"] + sorted(ledger_df["measurement_layer"].dropna().unique().tolist())
            sel_p = fcol1.selectbox("Filter by Pillar", pillars, key="p13_ledger_pillar")
            sel_l = fcol2.selectbox("Filter by Measurement Layer", layers, key="p13_ledger_layer")
            sub = ledger_df.copy()
            if sel_p != "ALL":
                sub = sub[sub["pillar"] == sel_p]
            if sel_l != "ALL":
                sub = sub[sub["measurement_layer"] == sel_l]
            st.caption(f"Showing {len(sub)} of {len(ledger_df)} verified evidence records (NaN preserved honestly).")
            st.dataframe(format_nan_honest_table(sub), use_container_width=True, hide_index=True)

    with tabs[2]:
        st.subheader("Reassessed Six-Pillar Candidate Ranking (Capped at <= 0.70)")
        rank_df, _ = load_phase13_csv("phase13_six_pillar_reassessment.csv")
        if rank_df is not None and not rank_df.empty:
            cols = [
                "phase13_rank",
                "gene_symbol",
                "phase13_index",
                "recomputed_weighted_index",
                "safety_concern_tier",
                "depmap_chronos_all",
                "depmap_chronos_b_cell",
                "pan_essential_flag",
                "hpa_non_lymphoid_tissues_ge_10ntpm",
                "b_all_deep_del",
                "contradictory_findings",
            ]
            st.dataframe(format_nan_honest_table(rank_df[cols]), use_container_width=True, hide_index=True)

    with tabs[3]:
        st.subheader("82-Compound Evidence Audit & Secondary Antigen Collateral Risks")
        drug_df, _ = load_phase13_csv("phase13_drug_evidence_review.csv")
        if drug_df is not None and not drug_df.empty:
            counts = drug_df["phase13_review_category"].value_counts().reset_index()
            counts.columns = ["Phase 13 Evidence Category", "Compound Count"]
            st.dataframe(counts, use_container_width=True, hide_index=True)
            st.caption("Direct B-ALL CD19 RNA restoration proven = 0/82; Surface-protein CD19 proven = 0/82; MALT1i MI-2 (GSE221273, external B-ALL cohort) triggers significant CD22/MS4A1/CD79A/CD72 collateral RNA loss.")
            st.dataframe(format_nan_honest_table(drug_df), use_container_width=True, hide_index=True)

    with tabs[4]:
        st.subheader("Publication-Ready Phase 13 Figures")
        cfg = get_settings()
        fig_dir = cfg.reports_dir / "phase13" / "figures"
        captions = {
            "fig1_six_pillar_ranking.png": "Fig 1. Six-Pillar Ranking Across 21 Regulators (<= 0.70 Ceiling)",
            "fig2_regulator_evidence_comparison.png": "Fig 2. Priority Regulator Evidence: CD19 Correlation vs Chronos Essentiality & HPA",
            "fig3_drug_evidence_classification.png": "Fig 3. Audit of 82 Compound Hypotheses & B-ALL RNA Contrasts (0/5 FDR<0.05)",
            "fig4_antigen_escape_tradeoff.png": "Fig 4. Six-Antigen Trade-Off Matrix Across Independent B-ALL Cohorts",
            "fig5_rna_protein_surface_concordance.png": "Fig 5. Level 1 RNA vs Level 2 CCLE Lysate vs Level 3 Surface AbSeq/PXD016800",
            "fig6_project_execution_status.png": "Fig 6. Phase 0-13 Execution Status Matrix (OUTCOME_C & 0 Wet-Lab Claims)",
        }
        for fname, cap in captions.items():
            fpath = fig_dir / fname
            if fpath.exists():
                st.image(str(fpath), caption=cap)


if __name__ == "__main__":
    main()
