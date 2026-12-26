"""Section 3 — Drug Discovery: clean 5-column candidate table, detail view & L0-L7 ceiling."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

from dashboard.components import format_candidate_summary_table, load_priority_candidates_df
from dashboard.ui_components import (
    candidate_card,
    empty_state_panel,
    page_header,
    scientific_chart_container,
    scientific_disclaimer,
)
from src.visualization.phase51_charts import chart_l0_l7_priority_bar, chart_p29_vs_v2_scores

_REPO_ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    page_header(
        "Drug Discovery",
        "Compare the five priority drug-antigen hypotheses and select any candidate to inspect its detailed evidence. Decisions remain prospective lab-test ratings only.",
    )

    df = load_priority_candidates_df()
    if df.empty:
        empty_state_panel("Candidate table missing", "reports/phase50/phase50_l0_l7_priority_decisions.csv was not found.", status_badge="MISSING")
        return

    f_col, s_col = st.columns([1.0, 2.0], gap="medium")
    with f_col:
        dec_filter = st.selectbox(
            "Filter by decision",
            options=["All", "GO", "HOLD", "NO-GO"],
            index=0,
            key="dd_dec_filter",
        )
    filtered = df if dec_filter == "All" else df[df["decision"] == dec_filter].reset_index(drop=True)

    summary_tbl = format_candidate_summary_table(filtered)
    with s_col:
        st.caption(f"Showing {len(filtered)} of {len(df)} priority candidates. Select a row or pick one below to open details.")

    sel = st.dataframe(
        summary_tbl,
        width="stretch",
        hide_index=True,
        on_select="rerun",
        selection_mode="single-row",
        key="dd_cand_tbl",
    )

    selected_idx = 0
    if sel and sel.selection and sel.selection.rows:
        selected_idx = int(sel.selection.rows[0])
    elif "dd_selected_id" in st.session_state:
        matches = filtered.index[filtered["phase50_candidate_id"] == st.session_state["dd_selected_id"]].tolist()
        if matches:
            selected_idx = int(matches[0])

    if not filtered.empty:
        labels = [f"{r.drug} -> {r.target_antigen} ({r.decision})" for r in filtered.itertuples()]
        selected_idx = min(selected_idx, len(labels) - 1)
        picked = st.selectbox(
            "Candidate details",
            options=list(range(len(labels))),
            index=selected_idx,
            format_func=lambda i: labels[i],
            key="dd_cand_pick",
        )
        row = filtered.iloc[int(picked)]
        st.session_state["dd_selected_id"] = str(row["phase50_candidate_id"])

        candidate_card(
            drug=str(row["drug"]),
            antigen=str(row["target_antigen"]),
            decision=str(row["decision"]),
            level_code=str(row["evidence_level_code"]),
            rna_summary=str(row["rna_evidence"]),
            model=str(row["cell_model"]),
            caveat=str(row["main_reason"]),
            scope=str(row["decision_scope"]),
        )

        with st.expander("Technical details — selected candidate"):
            d_cols = st.columns(2, gap="medium")
            with d_cols[0]:
                st.markdown(f"**Candidate ID:** `{row['phase50_candidate_id']}`")
                st.markdown(f"**Planned dose:** {row['planned_dose']}")
                st.markdown(f"**Duration:** {row['planned_duration']}")
                st.markdown(f"**Replicates:** {row['replicate_count']}")
                st.markdown(f"**Surface protein:** `{row['surface_protein_evidence']}`")
                st.markdown(f"**CAR-T functional:** `{row['cart_functional_evidence']}`")
            with d_cols[1]:
                st.markdown(f"**Washout durability:** `{row['washout_durability']}`")
                st.markdown(f"**Viability evidence:** `{row['viability_evidence']}`")
                st.markdown(f"**Collateral effects:** {row['collateral_antigen_effects']}")
                st.markdown(f"**Safety status:** `{row['safety_assessment']}`")
                st.markdown(f"**CellGemma weight:** `{row['cellgemma_weight']}`")
            st.caption(f"Full rationale: {row['reason']}")

    ch = chart_l0_l7_priority_bar()
    if ch is not None:
        scientific_chart_container(
            "Current evidence ceiling vs laboratory proof thresholds",
            "Dashed amber = L4 (post-treatment surface protein); dashed cyan = L6 (CAR-T killing). No candidate has crossed L4 yet.",
            lambda: st.altair_chart(ch, width="stretch"),
        )

    scientific_disclaimer(
        "A GO rating means the candidate is ready for prospective laboratory testing only. It does not claim surface-antigen restoration or clinical benefit."
    )

    with st.expander("Learn more"):
        st.write(
            "Candidates are graded on an eight-step ladder (L0 database association through L7 replicated functional CAR-T proof). "
            "Public RNA-seq studies can advance a candidate to L1 only. Moving to L4-L7 requires post-treatment calibrated flow cytometry, "
            "washout durability, and carryover-controlled CAR-T killing assays."
        )

    with st.expander("Advanced drug-target catalog (Phase 29 frozen queue)"):
        c_p29 = chart_p29_vs_v2_scores()
        if c_p29 is not None:
            scientific_chart_container(
                "Frozen Phase 29 vs Phase 46-47 v2 score comparison",
                "Penalty updates audited separately without overwriting frozen Phase 29 rankings.",
                lambda: st.altair_chart(c_p29, width="stretch"),
            )
        q_path = _REPO_ROOT / "reports" / "phase29" / "phase29_drug_target_antigen_hypotheses.csv"
        if q_path.exists():
            q_df = pd.read_csv(q_path)
            st.caption(f"Total cataloged hypotheses: {len(q_df)} (showing top 25).")
            cols_keep = [c for c in ("compound_name", "target_antigen", "confidence_tier", "priority_score", "primary_dataset") if c in q_df.columns]
            st.dataframe(q_df[cols_keep].head(25) if cols_keep else q_df.head(25), width="stretch", hide_index=True)


main()
