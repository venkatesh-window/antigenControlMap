"""Unified Phase 29 Drug Prioritization Explorer (Authoritative Phases 27-29 Read-Only View)."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from src.visualization.phase29_views import (
    COMPACT_RANKING_COLUMNS,
    CONFIDENCE_TIERS,
    CORE5_ANTIGENS,
    EVIDENCE_TYPES,
    available_risk_statuses,
    build_candidate_evidence_detail,
    build_markdown_export,
    compute_phase29_summary,
    filter_prioritization_df,
    filter_watchlist_df,
    format_ranking_export_df,
    load_phase29_bundle,
    resolve_reports_dir,
)


def _render_evidence_inspector(bundle, filtered_queue: pd.DataFrame, filtered_watchlist: pd.DataFrame) -> None:
    st.subheader("Separated Multi-Modal Evidence Inspector")
    st.caption(
        "Each biological modality is displayed in its own separate panel. RNA expression, baseline surface "
        "proteomics, total whole-cell lysate proteomics, ChEMBL biochemical potency, and CellGemma Stage 1 "
        "technical token emissions are never pooled."
    )

    source_choice = st.radio(
        "Inspect entry from",
        options=["Prioritization Queue", "Quarantined Watchlist"],
        horizontal=True,
        key="p32_inspector_source",
    )
    pool = filtered_queue if source_choice == "Prioritization Queue" else filtered_watchlist
    if pool.empty:
        st.info(f"No rows available in **{source_choice}** under the current filters. Adjust filters to inspect evidence.")
        return

    labels: list[str] = []
    for i, r in pool.iterrows():
        rk = r["priority_rank"] if "priority_rank" in r and pd.notna(r["priority_rank"]) else r.get("watchlist_rank", i + 1)
        labels.append(
            f"#{rk} | {r['compound_name']} ({r['molecule_chembl_id']}) -> {r['target_antigen']} "
            f"[{r['confidence_tier']}, score={r['conservative_score_0_to_0_70']}]"
        )
    sel_idx = st.selectbox(
        "Select candidate hypothesis",
        options=list(range(len(labels))),
        format_func=lambda idx: labels[idx],
        key=f"p32_sel_{source_choice}",
    )
    selected_row = pool.iloc[sel_idx]
    detail = build_candidate_evidence_detail(bundle, selected_row)

    # Experimental status & score breakdown (verbatim from CSV)
    st.error(
        f"**Experimental Validation Status:** `{detail['experimental_validation_status']}` — "
        "Do **not** interpret computational rankings or RNA shifts as validated antigen restoration."
    )
    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Confidence Tier", detail["confidence_tier"])
    m2.metric("Phase 29 Score (cap 0.70)", f"{detail['score']:.4f}" if detail["score"] is not None else "N/A")
    m3.metric("CellGemma Weight", f"{detail['cellgemma_weight']:.1f}")
    m4.metric("B-ALL Decoder Matched", "False (0/13)" if not detail["b_all_decoder_matched"] else "True")

    score_cols = [
        "rna_component",
        "chembl_bioactivity_component",
        "cellgemma_component",
        "safety_penalty",
        "collateral_penalty",
        "same_dataset_cd19_cd22_down_penalty",
        "dispersion_small_n_penalty",
        "unresolved_id_penalty",
        "score_ceiling_enforced",
    ]
    present_score = {c: selected_row[c] for c in score_cols if c in selected_row.index}
    with st.expander("Phase 29 Verbatim Scoring Components (Read-Only)", expanded=False):
        st.dataframe(pd.DataFrame([present_score]), width="stretch", hide_index=True)

    # 1. RNA evidence
    st.markdown("#### 1. RNA Evidence (Platform-Separated; Never Pooled)")
    if pd.notna(detail["welch_fdr_kopn8"]):
        st.caption(
            f"`KOPN-8` unpaired Welch BH FDR (`welch_fdr_kopn8`): **`{detail['welch_fdr_kopn8']}`** — "
            "compare explicitly alongside paired BH `adjusted_p_value` in the table below. "
            "Missing or filtered measurements are never interpreted as negative experimental results."
        )
    else:
        st.caption("Missing or filtered RNA measurements are never interpreted as negative experimental results.")
    if detail["same_dataset_cd19_or_cd22_down"]:
        st.warning(
            "Same-dataset `CD19`/`CD22` RNA downregulation detected: "
            f"`{detail['same_dataset_cd19_or_cd22_down_detail']}`."
        )
    if not detail["rna_evidence"].empty:
        st.dataframe(detail["rna_evidence"], width="stretch", hide_index=True)
    else:
        st.info(detail["rna_note"])

    # 2. Protein evidence strictly partitioned into 3 sub-blocks
    st.markdown(f"#### 2. Protein Evidence for `{detail['target_antigen']}` (Strictly Separated Compartments)")
    p_tab1, p_tab2, p_tab3 = st.tabs([
        "Baseline Surface Protein (AbSeq / Surfaceome)",
        "Baseline Total Lysate (NOT Surface)",
        "Post-Treatment Surface & Unprocessed",
    ])
    with p_tab1:
        st.caption("Baseline unperturbed surface assays only (`MENDELEY_X6KKJP7XYV` AbSeq, `PXD016800` biotin-LC-MS/MS). Not post-treatment rescue.")
        if not detail["baseline_surface_protein"].empty:
            st.dataframe(detail["baseline_surface_protein"], width="stretch", hide_index=True)
        else:
            st.info(f"No baseline surface-protein records available for `{detail['target_antigen']}`.")
    with p_tab2:
        st.caption("`CCLE_PROTEOMICS_2020` measures **whole-cell lysate total protein**, NOT cell-surface membrane abundance.")
        if not detail["baseline_total_lysate_protein"].empty:
            st.dataframe(detail["baseline_total_lysate_protein"], width="stretch", hide_index=True)
        else:
            st.info(f"No baseline total-lysate proteomics records available for `{detail['target_antigen']}`.")
    with p_tab3:
        st.warning("**Post-treatment surface-antigen restoration:** `NOT_EXPERIMENTALLY_MEASURED` (`0` assays).")
        if not detail["post_tx_or_unprocessed_protein"].empty:
            st.dataframe(detail["post_tx_or_unprocessed_protein"], width="stretch", hide_index=True)

    # 3. ChEMBL primary-target evidence & normal-tissue safety
    st.markdown("#### 3. ChEMBL Primary-Target Evidence & Normal-Tissue Safety Context")
    st.caption(f"Evidence scope: `{detail['chembl_bioactivity_scope']}` (primary-target potency != direct antigen binding unless target == antigen).")
    if not detail["chembl_evidence"].empty:
        st.dataframe(detail["chembl_evidence"], width="stretch", hide_index=True)
    else:
        st.info("No ChEMBL evidence rows linked to this compound.")

    if not detail["safety_context"].empty:
        st.dataframe(detail["safety_context"], width="stretch", hide_index=True)
        if detail["target_antigen"] in ("CD33", "CD38"):
            st.warning(f"`{detail['target_antigen']}` is missing from the local GTEx/HPA 20-22-gene safety panels (`MISSING_FROM_LOCAL_SAFETY_PANEL`).")
    else:
        st.info(f"No local safety-context row available for `{detail['target_antigen']}`.")

    # 4. CellGemma Stage 1 technical emissions & Phase 28 QC
    st.markdown("#### 4. CellGemma Stage 1 Technical Emissions & Phase 28 QC (Non-Scoring, `weight = 0.0`)")
    st.warning(
        "Out-of-context technical token emissions only (`0/13` B-ALL-matched official `ExpressionDecoder` "
        "checkpoints; **`cellgemma_weight = 0.0`**). **NOT biological evidence.**"
    )
    qcs = detail["phase28_qc_summary"]
    if qcs:
        qc1, qc2, qc3, qc4 = st.columns(4)
        qc1.metric("Phase 28 Targets", f"{qcs.get('n_records', 'N/A')} PASS_WITH_QC_FLAGS")
        qc2.metric("Potentially Truncated", f"{qcs.get('potentially_truncated_count', 'N/A')}/17")
        qc3.metric("Zero-DOWN Early Stops", f"{qcs.get('zero_down_early_stop_count', 'N/A')}/17")
        qc4.metric("Dropped Signed Tokens", str(qcs.get("total_dropped_signed_tokens", "N/A")))

    if not detail["cellgemma_antigen_emissions"].empty:
        st.caption(f"Technical emission status: `{detail['cellgemma_emission_status']}` (`cellgemma_weight = 0.0`, non-scoring).")
        st.dataframe(detail["cellgemma_antigen_emissions"], width="stretch", hide_index=True)
    else:
        rk_note = (
            f" (`Source:` prompt rank `#{detail['cellgemma_antigen_rank_tok_source']}`, outside official `top_k=1000` window)"
            if detail.get("cellgemma_antigen_rank_tok_source")
            else ""
        )
        st.info(
            f"**Technical Emission Status: `{detail['cellgemma_emission_status']}`** — "
            f"`{detail['target_antigen']}` was emitted `0/17` times in Phase 27 Stage 1 technical outputs{rk_note}. "
            "`cellgemma_weight = 0.0` (out-of-context technical output; not a biological prediction or negative experimental result)."
        )

    if not detail["cellgemma_intermediate_emissions"].empty:
        with st.expander("Intermediate Target Technical Emissions (non-scoring)", expanded=False):
            st.dataframe(detail["cellgemma_intermediate_emissions"], width="stretch", hide_index=True)

    if not detail["phase28_target_qc_rows"].empty:
        with st.expander("Per-Target Phase 28 QC Flags for Emitting Perturbations", expanded=False):
            st.dataframe(detail["phase28_target_qc_rows"], width="stretch", hide_index=True)

    # 5. Uncertainty, adverse, and unresolved flags
    st.markdown("#### 5. Uncertainty, Adverse & Unresolved Flags")
    if detail["on_watchlist"]:
        st.error(f"QUARANTINED WATCHLIST ENTRY — role: `{selected_row.get('hypothesis_direction_role', 'UNKNOWN')}`")
    if detail["uncertainty_flags"]:
        st.markdown(" ".join(f"`{fl}`" for fl in detail["uncertainty_flags"]))
    else:
        st.info("No uncertainty flags recorded.")


def render_page() -> None:
    st.title("Phase 29 Drug Prioritization Explorer")
    st.caption(
        "Workflow: CAR-T Antigen Selection -> Drug Identification -> Authoritative Phase 29 Ranking -> "
        "Modality-Separated Evidence Inspection -> CSV/Markdown Export"
    )
    st.warning(
        "**Scientific Boundary:** `0/13` official CellGemma `ExpressionDecoder` checkpoints match B-ALL "
        "(`cellgemma_weight = 0.0`). **`HIGH = 0`**. Post-treatment surface-antigen restoration is "
        "**`NOT_EXPERIMENTALLY_MEASURED`** and CAR-T efficacy validation is **`NOT_PERFORMED`**. "
        "All rankings are read-only Phase 29 computational hypotheses."
    )

    bundle = load_phase29_bundle()
    if not bundle.is_ready:
        st.error(
            "Unable to load the required authoritative Phase 29 CSV files. "
            "Verify that these repository-relative files exist and are readable:"
        )
        for rel in bundle.missing_required:
            st.code(rel)
        for err in bundle.errors:
            st.write(f"- {err}")
        return

    if bundle.missing_optional:
        st.info(
            "Some optional supporting evidence tables are absent (`"
            + ", ".join(bundle.missing_optional)
            + "`); ranking, filtering, and exports remain available."
        )

    summary = compute_phase29_summary(bundle)
    if not summary["matches_expected_invariants"]:
        st.error("Authoritative Phase 29 invariant check failed: " + "; ".join(summary["discrepancies"]))

    # Summary KPI strip (derived live from authoritative CSVs)
    k1, k2, k3, k4, k5, k6 = st.columns(6)
    k1.metric("Total Hypotheses", str(summary["total_hypotheses"]), help=f"{summary['prioritization_rows']} queue + {summary['watchlist_rows']} watchlist")
    k2.metric("Resolved Queue Drugs", str(summary["resolved_queue_drugs"]))
    k3.metric("HIGH", str(summary["HIGH"]))
    k4.metric("MODERATE", str(summary["MODERATE"]))
    k5.metric("LOW", str(summary["LOW"]))
    k6.metric("INSUFFICIENT_EVIDENCE", str(summary["INSUFFICIENT_EVIDENCE"]))

    # Interactive filters
    assert bundle.prioritization is not None
    assert bundle.watchlist is not None
    all_risks = available_risk_statuses(pd.concat([bundle.prioritization, bundle.watchlist], ignore_index=True))

    with st.container(border=True):
        st.markdown("**Filter Controls**")
        fc1, fc2, fc3 = st.columns([1.4, 1.4, 1.2])
        with fc1:
            sel_antigens = st.multiselect(
                "CAR-T Target Antigen",
                options=list(CORE5_ANTIGENS),
                default=list(CORE5_ANTIGENS),
                key="p32_antigens",
            )
        with fc2:
            drug_query = st.text_input(
                "Search Drug Name or ChEMBL ID",
                value="",
                placeholder="e.g., Panobinostat, Dexamethasone, CHEMBL483254",
                key="p32_drug_search",
            )
        with fc3:
            sel_tiers = st.multiselect(
                "Confidence Tier",
                options=list(CONFIDENCE_TIERS),
                default=list(CONFIDENCE_TIERS),
                key="p32_tiers",
            )

        fc4, fc5, fc6 = st.columns([1.6, 1.6, 0.8])
        with fc4:
            sel_ev_types = st.multiselect(
                "Evidence Type",
                options=list(EVIDENCE_TYPES),
                default=list(EVIDENCE_TYPES),
                key="p32_ev_types",
            )
        with fc5:
            sel_risks = st.multiselect(
                "Risk Status (collateral_risk_class)",
                options=all_risks,
                default=all_risks,
                key="p32_risks",
            )
        with fc6:
            st.write("")
            same_ds_only = st.checkbox(
                "CD19/CD22 down flag only",
                value=False,
                key="p32_same_ds_only",
            )

    filtered_queue = filter_prioritization_df(
        bundle.prioritization,
        antigens=sel_antigens,
        drug_query=drug_query,
        confidence_tiers=sel_tiers,
        evidence_types=sel_ev_types,
        risk_statuses=sel_risks,
        same_dataset_down_only=same_ds_only,
    )
    filtered_wl = filter_watchlist_df(
        bundle.watchlist,
        antigens=sel_antigens,
        drug_query=drug_query,
        confidence_tiers=sel_tiers,
        evidence_types=sel_ev_types,
        risk_statuses=sel_risks,
        same_dataset_down_only=same_ds_only,
    )

    tab_queue, tab_detail, tab_wl, tab_figs = st.tabs([
        f"Prioritization Queue ({len(filtered_queue)} / {summary['prioritization_rows']})",
        "Evidence Inspector",
        f"Quarantined Watchlist ({len(filtered_wl)} / {summary['watchlist_rows']})",
        "Figures & Provenance",
    ])

    with tab_queue:
        st.caption(
            "Authoritative read-only queue from `reports/phase29/phase29_candidate_prioritization.csv`. "
            "The 11 adverse, discordant, checkpoint-caution, and unresolved rows remain quarantined in the **Quarantined Watchlist** tab."
        )
        if filtered_queue.empty:
            st.info(
                "No prioritization-queue hypotheses match the current filter combination. "
                "Try clearing the drug search or restoring antigen/tier/risk selections."
            )
        else:
            export_df = format_ranking_export_df(filtered_queue)
            view_mode = st.radio(
                "Table column view (exports always include all 26 audit columns)",
                options=["Compact Core View", "Full Audit View (26 cols)"],
                horizontal=True,
                key="p34_col_view",
            )
            if view_mode == "Compact Core View":
                show_cols = [c for c in COMPACT_RANKING_COLUMNS if c in export_df.columns]
                st.dataframe(export_df[show_cols], width="stretch", hide_index=True)
            else:
                st.dataframe(export_df, width="stretch", hide_index=True)

            filters_applied = {
                "antigens": sel_antigens,
                "drug_query": drug_query or "(all)",
                "confidence_tiers": sel_tiers,
                "evidence_types": sel_ev_types,
                "risk_statuses": sel_risks,
                "same_dataset_cd19_or_cd22_down_only": same_ds_only,
            }
            md_report = build_markdown_export(
                filtered_queue,
                filters_applied=filters_applied,
                summary=summary,
                watchlist_count_visible=len(filtered_wl),
            )
            dl1, dl2 = st.columns(2)
            with dl1:
                st.download_button(
                    label=f"Export Filtered Ranking CSV ({len(export_df)} rows)",
                    data=export_df.to_csv(index=False).encode("utf-8"),
                    file_name="phase29_filtered_drug_prioritization.csv",
                    mime="text/csv",
                    key="p32_dl_csv",
                )
            with dl2:
                st.download_button(
                    label=f"Export Filtered Ranking Markdown ({len(export_df)} rows)",
                    data=md_report.encode("utf-8"),
                    file_name="phase29_filtered_drug_prioritization.md",
                    mime="text/markdown",
                    key="p32_dl_md",
                )

    with tab_detail:
        _render_evidence_inspector(bundle, filtered_queue, filtered_wl)

    with tab_wl:
        st.error(
            "**Quarantined Watchlist — Strictly Separate from Prioritization Queue:** "
            "Includes `Malt1-Mi2` (`UNRESOLVED_CHEMBL_ID`, collateral RNA loss risk `1.00`), "
            "`Dexamethasone -> CD19/CD22`, `Panobinostat -> CD33`, and `CD276` checkpoint-induction cautions."
        )
        if filtered_wl.empty:
            st.info("No quarantined watchlist entries match the current antigen/drug/tier/evidence filters.")
        else:
            wl_cols = [
                c
                for c in (
                    "watchlist_rank",
                    "compound_name",
                    "molecule_chembl_id",
                    "target_antigen",
                    "hypothesis_direction_role",
                    "confidence_tier",
                    "conservative_score_0_to_0_70",
                    "supporting_rna_datasets",
                    "collateral_risk_score",
                    "collateral_risk_class",
                    "uncertainty_flags",
                )
                if c in filtered_wl.columns
            ]
            st.dataframe(filtered_wl[wl_cols], width="stretch", hide_index=True)
            st.download_button(
                label=f"Export Filtered Watchlist CSV ({len(filtered_wl)} rows)",
                data=filtered_wl[wl_cols].to_csv(index=False).encode("utf-8"),
                file_name="phase29_filtered_watchlist.csv",
                mime="text/csv",
                key="p32_dl_wl_csv",
            )

    with tab_figs:
        st.subheader("Authoritative Phase 29 Figures & Source Tables")
        rep_dir = resolve_reports_dir()
        fig_dir = rep_dir / "phase29" / "figures"
        for fname, caption in [
            ("fig1_evidence_availability_heatmap.png", "Fig 1: 10-Antigen Evidence Availability Matrix"),
            ("fig2_rna_evidence_by_modality_facet.png", "Fig 2: Strictly Faceted B-ALL RNA Evidence"),
            ("fig3_baseline_rna_vs_abseq_decoupling.png", "Fig 3: Paired Diagnosis/Relapse RNA vs Surface AbSeq"),
            ("fig4_cellgemma_stage1_qc_vs_stage_c_overlap.png", "Fig 4: CellGemma Stage 1 QC vs Stage C Overlap (w=0.0)"),
            ("fig5_hypothesis_tier_and_uncertainty_profile.png", "Fig 5: Conservative Tiers (HIGH=0, MODERATE=2) & Flags"),
            ("fig6_safety_and_collateral_risk_matrix.png", "Fig 6: GTEx v8 Safety & Secondary-Antigen Collateral Risk"),
        ]:
            fp = fig_dir / fname
            if fp.exists():
                st.image(str(fp), caption=caption, width="stretch")

        st.markdown("**Authoritative Source Files (Repository-Relative)**")
        st.markdown(
            "- `reports/phase29/phase29_candidate_prioritization.csv`\n"
            "- `reports/phase29/phase29_drug_target_antigen_hypotheses.csv`\n"
            "- `reports/phase29/phase29_adverse_and_unresolved_watchlist.csv`\n"
            "- `reports/phase29/phase29_rna_evidence.csv`\n"
            "- `reports/phase29/phase29_surface_and_total_protein_evidence.csv`\n"
            "- `reports/phase29/phase29_chembl_drug_target_evidence.csv`\n"
            "- `reports/phase29/phase29_cellgemma_technical_emissions.csv`\n"
            "- `reports/phase29/phase29_cohort_safety_context.csv`\n"
            "- `reports/phase28/phase28_qc_summary.json`\n"
            "- `reports/phase28/phase28_target_qc.csv`"
        )


render_page()
