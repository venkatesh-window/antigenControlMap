"""Phase 46-47: Corrected Drug Discovery, Independent Validation & Prototype Explorer (v2)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import streamlit as st

from src.visualization.phase46_47_views import filter_v2_df, load_phase46_47_bundle
from src.visualization.phase49_views import render_phase49_view
from src.visualization.phase50_views import render_phase50_view


def _render_phase48_extended_view() -> None:
    """Render Phase 48 5-HDACi, Entinostat, drug-class, single-cell escape & workflow tabs."""
    p48 = Path("reports/phase48")
    sj = p48 / "phase48_summary.json"
    if not sj.exists():
        st.error("Missing Phase 48 outputs. Run `python -m src.pipeline.phase48.run_phase48`.")
        return
    s48 = json.loads(sj.read_text(encoding="utf-8"))
    ent = json.loads((p48 / "phase48_entinostat_candidate_record.json").read_text(encoding="utf-8"))

    k1, k2, k3, k4 = st.columns(4)
    k1.metric("Phase 48 Status", s48.get("experimental_data_status", "AWAITING_REAL_EXPERIMENTAL_DATA"))
    k2.metric("Phase 48 QC", f"{s48.get('qc_passed', 0)}/{s48.get('qc_total', 0)}")
    k3.metric("CellGemma Weight", "0.00")
    k4.metric("Manifests Intact", f"{s48['historical_manifests_verified']['ok']} OK")

    t = st.tabs([
        "1. Phase 48 Go/No-Go & Drug Classes",
        "2. Entinostat -> CD22 & ARID5B KO",
        "3. Romidepsin, Givinostat PDX & Vorinostat",
        "4. Single-Cell Antigen Escape",
        "5. CellGemma Multi-Benchmark",
        "6. Surface/CAR-T & Power Readiness",
    ])
    with t[0]:
        st.subheader("Phase 48 Unified Go / No-Go Decisions (Zero P29/P46-47 Overwrite)")
        st.dataframe(pd.read_csv(p48 / "phase48_go_no_go_decisions.csv"), width="stretch", hide_index=True)
        st.markdown("#### Expanded Drug-Class Catalog (Small Molecules vs Targeting Biologics)")
        st.dataframe(pd.read_csv(p48 / "phase48_drug_class_catalog.csv"), width="stretch", hide_index=True)
    with t[1]:
        st.subheader("Independent Candidate Record: Entinostat (`CHEMBL27759`) -> `CD22` (`GSE297397`)")
        st.warning("Separate Phase 48 record (`merged_into_phase29_or_p46 = False`). Surface protein `NOT_EXPERIMENTALLY_MEASURED`.")
        st.json(ent)
    with t[2]:
        st.subheader("`GSE234091` Class-I HDACi Romidepsin (`2 nM`, `16 h`) + `Cytarabine`")
        rdf = pd.read_csv(p48 / "phase48_gse234091_romidepsin.csv")
        st.dataframe(rdf[rdf["is_core5"] == True], width="stretch", hide_index=True)  # noqa: E712
        st.markdown("#### `GSE234091` Romidepsin + Cytarabine RNA Interaction (RNA FPKM ONLY)")
        st.dataframe(pd.read_csv(p48 / "phase48_gse234091_rom_arac_combo.csv"), width="stretch", hide_index=True)
        st.markdown("#### `GSE77270` `Givinostat` (`0.2 uM`, `6 h`, `5` Paired `CRLF2`-r BCP-ALL PDXs)")
        st.dataframe(pd.read_csv(p48 / "phase48_gse77270_givinostat_pdx.csv"), width="stretch", hide_index=True)
        st.markdown("#### `GSE34880` `Vorinostat` (`3` Primary ALL Pairs & `REH` Dose-Response) + `GSE304223` `Albendazole`")
        st.dataframe(pd.read_csv(p48 / "phase48_gse34880_vorinostat_patients.csv"), width="stretch", hide_index=True)
        st.dataframe(pd.read_csv(p48 / "phase48_gse34880_vorinostat_reh_dose.csv"), width="stretch", hide_index=True)
        st.dataframe(pd.read_csv(p48 / "phase48_gse304223_albendazole.csv"), width="stretch", hide_index=True)
    with t[3]:
        st.subheader("`GSE153697` Cell-Level Antigen Distributions & Negative Subpopulations (`n=1` Patient)")
        st.dataframe(pd.read_csv(p48 / "phase48_gse153697_coexpression_neg_fracs.csv"), width="stretch", hide_index=True)
        st.dataframe(pd.read_csv(p48 / "phase48_gse153697_single_cell_distributions.csv"), width="stretch", hide_index=True)
        st.markdown("#### Mendeley Pre/Relapse RNA vs AbSeq Decoupling & `GSE255306` Adaptive Resistance")
        st.dataframe(pd.read_csv(p48 / "phase48_mendeley_pre_relapse_decoupling.csv"), width="stretch", hide_index=True)
        st.dataframe(pd.read_csv(p48 / "phase48_gse255306_adaptive_resistance.csv"), width="stretch", hide_index=True)
    with t[4]:
        st.subheader("CellGemma Stage 1 Multi-Signature Overlap Benchmark (Strictly Weight = 0.00)")
        st.dataframe(pd.read_csv(p48 / "phase48_cellgemma_multi_benchmark.csv"), width="stretch", hide_index=True)
        st.caption(f"PRIDE discovery status: {s48.get('pride_discovery_result', '')}")
    with t[5]:
        st.subheader("Pilot RNA Sample-Size Guidance & Experimental Readiness (`AWAITING_REAL_EXPERIMENTAL_DATA`)")
        st.json(s48.get("pilot_sample_size_guidance", {}))
        st.info("Use `src/pipeline/phase48/surface_and_cart_workflows.py` plus Phase 29 Explorer Tabs 6 & 7 (`Phase 37` / `Phase 38`) to ingest calibrated MESF flow cytometry, CAR-T cytotoxicity, and raw-count RNA-seq CSVs.")


def main() -> None:
    st.title("Phase 46-48: Corrected Drug Discovery & Comprehensive Validation (v2)")
    st.caption(
        "Scientifically corrected v2 framework preserving frozen Phase 29 historical outputs untouched. "
        "CellGemma weight = 0.00 | Primary-target potency restoration weight = 0.00 | "
        "Post-treatment surface protein = NOT_EXPERIMENTALLY_MEASURED | Zero clinical efficacy claims."
    )

    mode = st.radio(
        "Explorer View",
        options=[
            "Phase 46-47 Core (10 Tabs)",
            "Phase 48 Extended Validation (6 Tabs)",
            "Phase 49 Patient, Escape & Evidence (10 Tabs)",
            "Phase 50 Experimental, Flow & CAR-T (10 Tabs)",
        ],
        horizontal=True,
        key="p46_p48_mode",
    )
    if mode == "Phase 48 Extended Validation (6 Tabs)":
        _render_phase48_extended_view()
        return
    if mode == "Phase 49 Patient, Escape & Evidence (10 Tabs)":
        render_phase49_view()
        return
    if mode == "Phase 50 Experimental, Flow & CAR-T (10 Tabs)":
        render_phase50_view()
        return

    bundle = load_phase46_47_bundle()
    if not bundle.is_ready:
        st.error(f"Missing Phase 46-47 artifacts: {bundle.missing}. Run `python -m src.pipeline.phase46_47.run_phase46_47`.")
        return

    counts = bundle.summary.get("counts", {})
    qc = bundle.summary.get("qc_controls", {})

    # Global filters
    with st.sidebar:
        st.markdown("### Phase 46-47 v2 Filters")
        all_ags = sorted(bundle.v2_queue["routed_target_antigen"].dropna().astype(str).unique().tolist()) if not bundle.v2_queue.empty else []
        sel_ags = st.multiselect("Antigen (v2 routed)", options=all_ags, default=all_ags, key="p46_ags")
        drug_q = st.text_input("Search drug / ChEMBL / target", value="", key="p46_drug_q")
        tier_opts = ["MODERATE", "LOW", "INSUFFICIENT_EVIDENCE"]
        sel_tiers = st.multiselect("Confidence Tier (v2)", options=tier_opts, default=tier_opts, key="p46_tiers")
        dec_opts = ["GO", "CONDITIONAL_GO", "HOLD", "NO_GO", "INSUFFICIENT_EVIDENCE"]
        sel_decs = st.multiselect("Go / No-Go Decision", options=dec_opts, default=dec_opts, key="p46_decs")
        safe_opts = ["RISK_IDENTIFIED", "NO_RISK_IDENTIFIED_WITH_EVIDENCE", "RISK_DATA_MISSING", "INSUFFICIENT_EVIDENCE"]
        sel_safe = st.multiselect("Safety State", options=safe_opts, default=safe_opts, key="p46_safe")

    fq = filter_v2_df(bundle.v2_queue, antigens=sel_ags, drug_query=drug_q, tiers=sel_tiers, decisions=sel_decs, safety_states=sel_safe)
    fw = filter_v2_df(bundle.v2_watchlist, antigens=sel_ags, drug_query=drug_q, tiers=sel_tiers, decisions=sel_decs, safety_states=sel_safe)

    k1, k2, k3, k4, k5 = st.columns(5)
    k1.metric("v2 Queue Rows", counts.get("v2_queue", 0))
    k2.metric("Quarantined Watchlist", counts.get("v2_watchlist", 0))
    k3.metric("Unmapped Indirect Review", counts.get("v2_unmapped_indirect_review", 0))
    k4.metric("CellGemma Weight", "0.00")
    k5.metric("QC Rules Passed", f"{qc.get('passed_checks', 0)}/{qc.get('total_checks', 0)}")

    tabs = st.tabs([
        "1. Overview & Go/No-Go",
        "2. Corrected v2 Ranking & P29 Delta",
        "3. Mechanisms & CellGemma Context",
        "4. Independent Public Drug RNA & PDX",
        "5. Patient-Level B-ALL Cohorts",
        "6. RNA vs Protein (7 Categories)",
        "7. Combinations & Dose-Response",
        "8. Safety, Watchlist & Unmapped",
        "9. Sensitivity, Benchmark & QC",
        "10. Experimental Handoff (P37/P38)",
    ])

    with tabs[0]:
        st.subheader("Research Overview & Candidate Go / No-Go Decision Engine")
        st.info(
            "Core question: Can drugs restore CAR-T target-antigen surface expression in resistant B-ALL while "
            "preserving specificity and minimizing collateral risks? **Status:** RNA-only computational hypotheses "
            "(`L1`/`L2` ceiling); post-treatment surface-protein restoration and CAR-T sensitization remain unmeasured."
        )
        direct_comp = bundle.comparison[bundle.comparison["target_antigen"].isin(["CD19", "CD22", "MS4A1", "CD33", "CD276"])]
        if not direct_comp.empty:
            st.dataframe(
                direct_comp[["compound_name", "target_antigen", "v2_destination", "v2_rank", "v2_tier", "v2_score", "v2_evidence_level", "v2_go_no_go", "safety_state", "collateral_state"]],
                width="stretch",
                hide_index=True,
            )
            st.download_button(
                "Export Direct Comparison CSV",
                data=direct_comp.to_csv(index=False).encode("utf-8"),
                file_name="phase46_47_p29_vs_v2_comparison.csv",
                mime="text/csv",
                key="p46_dl_comp",
            )

    with tabs[1]:
        st.subheader(f"Corrected v2 Prioritization Queue ({len(fq)} / {len(bundle.v2_queue)})")
        show_cols = [
            "v2_rank", "is_tied_rank", "compound_name", "molecule_chembl_id", "routed_target_antigen",
            "confidence_tier_v2", "scientific_evidence_level", "go_no_go_decision", "v2_score",
            "eff_rna_comp", "eff_indep_repl_comp", "eff_target_bio_rel", "eff_collateral_penalty",
            "eff_safety_penalty", "eff_small_n_penalty", "eff_global_de_storm_penalty",
            "safety_state", "collateral_state", "evidence_completeness_0_to_1",
            "independent_ext_rna_datasets", "score_explanation",
        ]
        avail_cols = [c for c in show_cols if c in fq.columns]
        st.dataframe(fq[avail_cols], width="stretch", hide_index=True)
        st.download_button(
            "Export Filtered v2 Queue CSV",
            data=fq.to_csv(index=False).encode("utf-8"),
            file_name="phase46_47_v2_queue_filtered.csv",
            mime="text/csv",
            key="p46_dl_queue",
        )
        st.markdown("#### Original Phase 29 vs Corrected Phase 46-47 v2 Score Delta")
        if not bundle.comparison.empty:
            chart_df = bundle.comparison[bundle.comparison["v2_destination"] == "PRIORITIZATION_QUEUE"].head(12)
            if not chart_df.empty:
                c = chart_df.set_index(chart_df["compound_name"] + " -> " + chart_df["target_antigen"])[["p29_score", "v2_score"]]
                st.bar_chart(c)
        st.markdown("#### Rerouting & ChEMBL Deduplication Audit Log")
        st.dataframe(bundle.reroute_log.head(50), width="stretch", hide_index=True)

    with tabs[2]:
        st.subheader("Antigen-Loss Mechanisms & CellGemma Contextual Audit")
        st.dataframe(bundle.mechanisms, width="stretch", hide_index=True)
        st.markdown("#### CellGemma Stage 1 Emissions vs Independent Biology (Weight Strictly 0.00)")
        st.dataframe(bundle.cellgemma_audit, width="stretch", hide_index=True)
        st.json(bundle.summary.get("cellgemma_context_audit", {}))

    with tabs[3]:
        st.subheader("Independent Public Drug Perturbation & PDX Datasets")
        if not bundle.public_drug_rna.empty:
            ds_opts = sorted(bundle.public_drug_rna["dataset_id"].unique().tolist())
            sel_ds = st.multiselect("Dataset", options=ds_opts, default=ds_opts, key="p46_pub_ds")
            psub = bundle.public_drug_rna[bundle.public_drug_rna["dataset_id"].isin(sel_ds)]
            st.dataframe(psub, width="stretch", hide_index=True)
        st.markdown("#### In Vivo PDX Bone Marrow (`GSE309451`, `HBALL10` CHEMO vs Vehicle)")
        st.dataframe(bundle.pdx, width="stretch", hide_index=True)

    with tabs[4]:
        st.subheader("Independent Patient-Level B-ALL Cohorts")
        st.caption("Never pool patient cohorts across platforms or treat pre-infusion baseline differences as drug-restoration proof.")
        if not bundle.patients.empty:
            p_ds = sorted(bundle.patients["dataset_id"].unique().tolist())
            sel_pds = st.multiselect("Patient Cohort", options=p_ds, default=p_ds, key="p46_pat_ds")
            st.dataframe(bundle.patients[bundle.patients["dataset_id"].isin(sel_pds)], width="stretch", hide_index=True)

    with tabs[5]:
        st.subheader("Strict 7-Category RNA vs Protein Separation Matrix")
        st.caption("Baseline RNA, post-tx RNA, baseline total lysate, baseline surface protein, post-tx total, post-tx surface, and functional CAR-T response are never conflated.")
        st.dataframe(bundle.modality_matrix, width="stretch", hide_index=True)

    with tabs[6]:
        st.subheader("Drug Combinations & Dose-Response / Therapeutic-Window Analysis")
        st.markdown("#### Provisional Combination Hypotheses")
        st.dataframe(bundle.combo_hypotheses, width="stretch", hide_index=True)
        st.markdown("#### `GSE215385` Real `NALM6` RNA Dose-Response (`0 / 5 / 50 nM` Dexamethasone, `24 h`, `n=3`)")
        if not bundle.dose_response.empty:
            d_gene = st.selectbox("Gene for dose-response curve", options=sorted(bundle.dose_response["target_gene"].unique()), key="p46_dr_gene")
            dsub = bundle.dose_response[bundle.dose_response["target_gene"] == d_gene]
            st.line_chart(dsub.set_index("dose_nm")[["delta_vs_veh_log2cpm"]])
            st.dataframe(dsub, width="stretch", hide_index=True)
        st.markdown("#### `GSE215385` Transcriptional Interaction (`Dex + Idelalisib` — RNA ONLY, NOT Viability/CAR-T Synergy)")
        st.dataframe(bundle.combo_rna, width="stretch", hide_index=True)

    with tabs[7]:
        st.subheader("Expanded Safety Panel, Quarantined Watchlist & Unmapped Indirect Review")
        st.markdown("#### 7-Antigen Safety Panel (GTEx + HPA + DepMap — RNA/IHC/CN/Clinical Toxicity Separated)")
        st.dataframe(bundle.safety_panel, width="stretch", hide_index=True)
        st.markdown(f"#### Quarantined Watchlist ({len(fw)} / {len(bundle.v2_watchlist)})")
        st.dataframe(fw[[c for c in ["watchlist_rank_v2", "compound_name", "routed_target_antigen", "hypothesis_direction_role_v2", "go_no_go_decision", "safety_state", "collateral_state", "decision_rationale"] if c in fw.columns]], width="stretch", hide_index=True)
        st.markdown(f"#### Unmapped Indirect Pathway Review ({len(bundle.v2_unmapped)} rows removed from default `CD19`)")
        st.dataframe(bundle.v2_unmapped[[c for c in ["unmapped_rank_v2", "compound_name", "molecule_chembl_id", "linked_intermediate_target", "original_target_antigen", "routed_target_antigen", "n_source_records_merged", "moa_status"] if c in bundle.v2_unmapped.columns]].head(50), width="stretch", hide_index=True)

    with tabs[8]:
        st.subheader("Sensitivity Analysis, Methodological Benchmarking & 16-Rule Automated QC")
        st.markdown("#### Sensitivity Analysis (Ablation, +/-25% Weight Perturbation, Missing Evidence, LODO, Cell-Line Drop)")
        st.dataframe(bundle.sensitivity, width="stretch", hide_index=True)
        st.markdown("#### Comparative Benchmarking (Methodological Comparison — NO Ground-Truth Restoration Labels)")
        st.dataframe(bundle.benchmark, width="stretch", hide_index=True)
        st.markdown("#### 16-Rule Automated Data-Quality & Scientific Controls")
        st.dataframe(pd.DataFrame(qc.get("checks", [])), width="stretch", hide_index=True)

    with tabs[9]:
        st.subheader("Experimental Validation & CAR-T Functional Handoff (Phase 36 / 37 / 38)")
        st.warning(
            "Phase 37 (RT-qPCR, flow cytometry, viability, CAR-T cytotoxicity) and Phase 38 (PyDESeq2 raw integer counts) "
            "remain `AWAITING_REAL_EXPERIMENTAL_DATA` / `AWAITING_REAL_BULK_RNASEQ_DATA`. "
            "Use the **Phase 29 Drug Prioritization Explorer -> Tabs 6 & 7** to upload real validated experimental CSVs "
            "for automated Gate `G1`-`G6` evaluation."
        )
        st.download_button(
            "Export Full Phase 46-47 Summary JSON",
            data=json.dumps(bundle.summary, indent=2, default=str).encode("utf-8"),
            file_name="phase46_47_summary.json",
            mime="application/json",
            key="p46_dl_json",
        )


main()
