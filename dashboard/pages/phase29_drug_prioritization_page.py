"""Unified Phase 29 Drug Prioritization Explorer (Authoritative Phases 27-29 Read-Only View)."""

from __future__ import annotations

from pathlib import Path
import tempfile

import pandas as pd
import streamlit as st

from src.pipeline.phase37.runner import load_phase37_dashboard_state
from src.pipeline.phase37.schemas import INPUT_FILE_SCHEMAS
from src.pipeline.phase38.dashboard_loader import load_phase38_dashboard_state
from src.pipeline.phase38.schemas import PHASE38_TARGET_ANTIGENS, SUPPORTED_UPLOAD_FILES, SYNTHETIC_WATERMARK
from src.pipeline.phase38.upload_workflow import (
    build_independent_evidence_comparison,
    execute_confirmed_upload_analysis,
    stage_and_validate_uploads,
)
from src.visualization.phase29_views import (
    COMPACT_RANKING_COLUMNS,
    CONFIDENCE_TIERS,
    CORE5_ANTIGENS,
    EVIDENCE_TYPES,
    PHASE35_SUPPLEMENTAL_GENES,
    PHASE35_SUPPLEMENTAL_LABELS,
    available_risk_statuses,
    build_candidate_evidence_detail,
    build_markdown_export,
    compute_phase29_summary,
    filter_prioritization_df,
    filter_supplemental_by_genes,
    filter_watchlist_df,
    format_ranking_export_df,
    load_phase29_bundle,
    load_phase35_supplemental_bundle,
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


def _render_phase35_supplemental_tab() -> None:
    """Render isolated Phase 35 safety & Phase 34 GSE302493 baseline context (never alters Phase 29 scores)."""
    st.subheader("Phase 35 Supplemental Safety & Baseline Context")
    badges = " | ".join(f"`{lbl}`" for lbl in PHASE35_SUPPLEMENTAL_LABELS)
    st.error(
        f"**Context Labels:** {badges} — "
        "This supplemental view is strictly **read-only** and is **never fed into Phase 29 scores** "
        "(`Panobinostat -> CD22 = 0.355`, `Panobinostat -> MS4A1 = 0.355`, "
        "`Dexamethasone -> CD33 = 0.120`, `cellgemma_weight = 0.0`). "
        "Normal-tissue RNA/IHC does **not** prove clinical toxicity, and baseline PDX/cell-line data "
        "do **not** demonstrate post-treatment antigen restoration."
    )

    supp = load_phase35_supplemental_bundle()
    if supp.missing_files:
        st.warning(
            "Missing supplemental evidence file(s): `"
            + "`, `".join(supp.missing_files)
            + "`. Available sections are still shown."
        )
    if supp.errors:
        for err in supp.errors:
            st.error(err)
    if not supp.is_any_ready:
        st.info("No Phase 35 supplemental safety or GSE302493 baseline files are currently available.")
        return

    sel_supp_genes = st.multiselect(
        "Filter supplemental safety gene panel (GTEx v8 / HPA / DepMap CN)",
        options=list(PHASE35_SUPPLEMENTAL_GENES),
        default=list(PHASE35_SUPPLEMENTAL_GENES),
        key="p36_supp_genes",
    )

    sec_gtex, sec_hpa, sec_cn, sec_gse = st.tabs([
        "GTEx v8 RNA (TPM)",
        "Human Protein Atlas (nTPM & IHC)",
        "DepMap 24Q4 Copy Number",
        "GSE302493 Baseline AbSeq & RNA",
    ])

    with sec_gtex:
        st.markdown("**Modality:** Bulk normal-tissue median RNA (`TPM`) | **Labels:** `BASELINE ONLY` | `NOT CLINICALLY VALIDATED`")
        st.caption(
            "Source: **GTEx Portal API v2** — `dataset_version = gtex_v8 / GENCODE v26 / GRCh38.p12` "
            "(`54` total tissues = `51` non-lymphoid + `3` lymphoid/blood: `Whole_Blood`, `Spleen`, "
            "`Cells_EBV-transformed_lymphocytes`). Units (`TPM`) are strictly separate from HPA `nTPM`."
        )
        gtex_sum = filter_supplemental_by_genes(supp.safety_summary, sel_supp_genes)
        if not gtex_sum.empty:
            gtex_sum_cols = [
                c
                for c in (
                    "gene_symbol",
                    "ensembl_id",
                    "gtex_gencode_id",
                    "gtex_tissues_total",
                    "gtex_non_lymphoid_total",
                    "gtex_non_lymphoid_ge_1_tpm",
                    "gtex_non_lymphoid_ge_10_tpm",
                    "gtex_max_non_lymphoid_tpm",
                    "gtex_top3_non_lymphoid",
                    "gtex_whole_blood_tpm",
                    "clinical_toxicity_proven",
                    "phase29_score_impact",
                )
                if c in gtex_sum.columns
            ]
            st.markdown("##### Gene-Level GTEx v8 Summary")
            st.dataframe(gtex_sum[gtex_sum_cols], width="stretch", hide_index=True)

        gtex_df = filter_supplemental_by_genes(supp.gtex_v8, sel_supp_genes)
        if gtex_df.empty:
            st.info("No GTEx v8 tissue rows match the selected gene filter (or file unavailable).")
        else:
            missing_n = int((gtex_df["evidence_status"].astype(str) != "MEASURED").sum()) if "evidence_status" in gtex_df.columns else 0
            st.caption(f"Showing `{len(gtex_df)}` tissue-gene rows (`non-MEASURED / missing rows = {missing_n}`).")
            st.dataframe(gtex_df, width="stretch", hide_index=True)

    with sec_hpa:
        st.markdown("**Modality:** Sorted tissue/blood RNA (`nTPM`) + IHC metadata | **Labels:** `BASELINE ONLY` | `NOT CLINICALLY VALIDATED`")
        st.caption(
            "Source: **Human Protein Atlas JSON API** (`https://www.proteinatlas.org/{ENSG}.json`, "
            "live snapshot fetched `2026-12-25`; version tag is not embedded in per-gene JSON). "
            "Unreturned tissue/blood keys represent unenriched or unreported fields, **never zero expression**."
        )
        hpa_sum = filter_supplemental_by_genes(supp.safety_summary, sel_supp_genes)
        if not hpa_sum.empty:
            hpa_sum_cols = [
                c
                for c in (
                    "gene_symbol",
                    "ensembl_id",
                    "hpa_rna_tissue_specificity",
                    "hpa_rna_blood_specificity",
                    "hpa_ihc_reliability",
                    "hpa_subcellular_location",
                    "hpa_data_version_note",
                    "clinical_toxicity_proven",
                    "phase29_score_impact",
                )
                if c in hpa_sum.columns
            ]
            st.markdown("##### HPA Specificity, IHC Reliability & Missing-Evidence Indicators")
            st.dataframe(hpa_sum[hpa_sum_cols], width="stretch", hide_index=True)
            if "hpa_ihc_reliability" in hpa_sum.columns:
                missing_ihc = hpa_sum[hpa_sum["hpa_ihc_reliability"].astype(str).str.contains("MISSING", case=False, na=True)]
                if not missing_ihc.empty:
                    mg = ", ".join(missing_ihc["gene_symbol"].astype(str).tolist())
                    st.warning(
                        f"**Missing Evidence Indicator (`MISSING_NOT_REPORTED`):** `{mg}` lacks reported "
                        "HPA IHC reliability and/or subcellular localization metadata. Empty HPA "
                        "`RNA tissue specific nTPM` entries (`Low tissue specificity`) do **not** mean zero RNA."
                    )

        hpa_df = filter_supplemental_by_genes(supp.hpa_evidence, sel_supp_genes)
        if hpa_df.empty:
            st.info("No HPA measured tissue/blood nTPM rows match the selected gene filter (or file unavailable).")
        else:
            st.markdown("##### HPA Measured Tissue- and Blood-Cell-Specific `nTPM` Rows")
            st.dataframe(hpa_df, width="stretch", hide_index=True)

    with sec_cn:
        st.markdown("**Modality:** Somatic cell-line absolute copy number (`CN`) & damaging mutations | **Labels:** `BASELINE ONLY` | `NOT POST-TREATMENT`")
        st.caption(
            "Source: **DEPMAP_24Q4_PUBLIC** (`OmicsAbsoluteCNGene.csv`, `OmicsSomaticMutationsMatrixDamaging.csv`, "
            "`Model.csv`; `1,607` pan-cancer / `220` lymphoid / `33` B-ALL lines). "
            "**`combined_with_normal_tissue_expression = False`** — tumor cell-line genomics are never pooled with GTEx/HPA normal-tissue expression."
        )
        cn_df = filter_supplemental_by_genes(supp.depmap_cn, sel_supp_genes)
        if cn_df.empty:
            st.info("No DepMap 24Q4 copy-number rows match the selected gene filter (or file unavailable).")
        else:
            st.dataframe(cn_df, width="stretch", hide_index=True)

    with sec_gse:
        st.markdown("**Modality:** Unperturbed baseline PDX CITE-seq/AbSeq (`CLR`) & WTA mRNA (`log1p CP10k`) | **Labels:** `BASELINE ONLY` | `NOT POST-TREATMENT` | `NOT CLINICALLY VALIDATED`")
        gse_meta = supp.gse302493_summary or {}
        st.warning(
            "**Not a post-treatment restoration assay:** "
            f"`{gse_meta.get('disease_context', 'Adult BCP-ALL PDX (PDLTC-CR, 1 human donor, 2 NSG mice M72/M73)')}` | "
            f"`is_post_treatment_restoration_assay = {gse_meta.get('is_post_treatment_restoration_assay', False)}` | "
            f"`post_treatment_surface_protein_status = {gse_meta.get('post_treatment_surface_protein_status', 'NOT_EXPERIMENTALLY_MEASURED')}`. "
            "Individual cells (`42,999` across `M72`/`M73`) are **not** independent biological replicates."
        )
        absent_genes = gse_meta.get("absent_panel_abseq_genes", [])
        if absent_genes:
            st.info(
                "**Missing AbSeq Panel Coverage Indicator:** Absent from `GSE302493` `51`-tag `pAbO` AbSeq panel: `"
                + "`, `".join(str(g) for g in absent_genes)
                + "` (absent measurement != zero protein)."
            )

        if supp.gse302493_abseq is None or supp.gse302493_abseq.empty:
            st.info("`reports/phase34/gse302493_baseline_abseq_rna_concordance.csv` is unavailable.")
        else:
            gse_df = supp.gse302493_abseq.copy()
            abseq_cols = [
                c
                for c in (
                    "dataset_id",
                    "gsm_accession",
                    "sample_label",
                    "mouse_id",
                    "n_cells",
                    "gene_symbol",
                    "abseq_epitope_col",
                    "n_pabo_tags_in_clr",
                    "abseq_clr_mean",
                    "abseq_clr_median",
                    "abseq_pct_nonzero",
                    "treatment_condition",
                    "post_treatment_surface_protein_status",
                )
                if c in gse_df.columns
            ]
            rna_cols = [
                c
                for c in (
                    "dataset_id",
                    "gsm_accession",
                    "sample_label",
                    "mouse_id",
                    "n_cells",
                    "gene_symbol",
                    "abseq_epitope_col",
                    "rna_present_in_wta",
                    "rna_log1p_cp10k_mean",
                    "rna_pct_nonzero",
                    "single_cell_spearman_rho",
                    "single_cell_spearman_p",
                    "treatment_condition",
                )
                if c in gse_df.columns
            ]
            st.markdown("##### Baseline Surface AbSeq Observations (`CLR`, `51`-tag denominator — `NOT POST-TREATMENT`)")
            st.dataframe(gse_df[abseq_cols], width="stretch", hide_index=True)

            st.markdown("##### Baseline WTA mRNA (`log1p CP10k`) & Within-Cell RNA–AbSeq Rank Concordance (Strictly Separate Table)")
            st.caption(
                "Note: `CD44` has two distinct epitopes (`G44-26` vs `L178`) with opposite within-cell Spearman "
                "correlations (`-0.0797` vs `+0.4436` in `M72`), illustrating epitope-specific measurement limits."
            )
            st.dataframe(gse_df[rna_cols], width="stretch", hide_index=True)

            bulk_note = gse_meta.get("bulk_cd44_sorted_matrix")
            if isinstance(bulk_note, dict) and bulk_note.get("present"):
                st.caption(
                    f"Companion sorted bulk RNA-seq matrix archived locally (not drug perturbation): "
                    f"`{bulk_note.get('n_gene_rows')} genes`, columns `{bulk_note.get('sample_cols')}` — "
                    f"{bulk_note.get('note', '')}"
                )

    st.markdown("**Supplemental Source Files (Repository-Relative; Excluded from Phase 29 Scoring)**")
    st.markdown(
        "- `reports/phase35/phase35_safety_summary.csv`\n"
        "- `reports/phase35/phase35_gtex_v8_tissue_expression.csv`\n"
        "- `reports/phase35/phase35_hpa_safety_evidence.csv`\n"
        "- `reports/phase35/phase35_depmap_cn_safety_context.csv`\n"
        "- `reports/phase34/gse302493_baseline_abseq_rna_concordance.csv`\n"
        "- `reports/phase34/gse302493_baseline_summary.json`"
    )


def _render_phase38_upload_workflow() -> None:
    """Safe, non-executing interactive upload -> preview -> validate -> confirm -> run workflow."""
    with st.expander("Interactive Experimental Data Upload & Validation (Phase 38)", expanded=False):
        st.caption(
            "Supported filenames: `"
            + "`, `".join(str(v["filename"]) for v in SUPPORTED_UPLOAD_FILES.values())
            + "`. Files are staged into an isolated temporary folder, never executed as code, "
            "and never overwrite historical raw datasets. Explicit provenance selection and confirmation are required."
        )
        uploaded = st.file_uploader(
            "Upload CSV / TSV / sha256sums.txt files",
            type=["csv", "tsv", "txt"],
            accept_multiple_files=True,
            key="p38_file_uploader",
        )
        if uploaded:
            file_map = {uf.name: uf.getvalue() for uf in uploaded}
            b1, b2 = st.columns([2, 1])
            with b1:
                if st.button("Preview & Validate Uploaded Files", key="p38_validate_btn"):
                    try:
                        stage_dir = Path(tempfile.mkdtemp(prefix="antigen_p38_stage_"))
                        rep = stage_and_validate_uploads(file_map, stage_dir)
                        st.session_state["p38_upload_validation"] = rep
                    except Exception as exc:
                        st.error(f"Upload staging failed safely without modifying repository data: {exc}")
            with b2:
                if st.button("Clear Staged Upload", key="p38_clear_upload_btn"):
                    st.session_state.pop("p38_upload_validation", None)
        else:
            st.session_state.pop("p38_upload_validation", None)

        val_rep = st.session_state.get("p38_upload_validation")
        if val_rep:
            if val_rep.get("errors"):
                st.error("Validation errors detected:\n" + "\n".join(f"- {e}" for e in val_rep["errors"]))
            if val_rep.get("warnings"):
                st.warning("Warnings:\n" + "\n".join(f"- {w}" for w in val_rep["warnings"]))
            st.dataframe(pd.DataFrame(val_rep.get("files", [])), width="stretch", hide_index=True)

            previews = val_rep.get("previews", {})
            if previews:
                pv_name = st.selectbox("Preview uploaded table (top 5 rows)", options=list(previews.keys()), key="p38_pv_sel")
                st.dataframe(pd.DataFrame(previews[pv_name]), width="stretch", hide_index=True)

            prov_choice = st.radio(
                "Explicit provenance classification (required — never auto-assigned as REAL)",
                options=["UNSELECTED", "REAL_EXPERIMENTAL_DATA", "SYNTHETIC_TEST_FIXTURE"],
                horizontal=True,
                key="p38_prov_choice",
            )
            confirmed = st.checkbox(
                "I confirm the selected provenance class and authorize analysis of the validated staged copy.",
                value=False,
                key="p38_confirm_run",
            )
            can_run = bool(val_rep.get("valid_for_analysis") and confirmed and prov_choice != "UNSELECTED")
            if st.button("Run Validated Analysis", disabled=not can_run, key="p38_run_btn"):
                out_dir = Path(tempfile.mkdtemp(prefix="antigen_p38_run_"))
                res = execute_confirmed_upload_analysis(
                    val_rep,
                    out_dir,
                    provenance_class=prov_choice,
                    explicit_user_confirmation=confirmed,
                )
                st.session_state["p38_last_session_result"] = res
                st.session_state["p38_last_session_outdir"] = str(out_dir)
                st.success(f"Analysis finished (provenance=`{prov_choice}`, outputs isolated in temporary run directory).")


def _render_phase38_bulk_rnaseq_tab() -> None:
    """Render Phase 38 Bulk RNA-seq PyDESeq2 results without modifying Phase 29 scores."""
    st.subheader("Phase 38 Bulk RNA-seq (PyDESeq2 Raw Integer Counts)")
    st.caption(
        "Raw unnormalized integer counts only (`TPM/FPKM/VST` rejected). Bulk RNA-seq is kept strictly "
        "separate from RT-qPCR, surface flow cytometry, cell health, and CAR-T cytotoxicity. "
        "Zero Phase 29 score impact."
    )

    state = load_phase38_dashboard_state()
    session_res = st.session_state.get("p38_last_session_result")
    bulk_payload = None
    p37_payload = None
    run_fig_dir: Path | None = None
    prov_label = state["data_provenance_class"]
    display_status = state["status"]

    if state["is_real_experimental_data"] and state["payload"] is not None:
        bulk_payload = state["payload"]
        run_fig_dir = resolve_reports_dir() / "phase38" / "runtime_real_run" / "figures"
        p37_state = load_phase37_dashboard_state()
        p37_payload = p37_state.get("payload")
    elif session_res and session_res.get("bulk_rnaseq_executed"):
        bulk_payload = session_res["bulk_rnaseq_results"]
        p37_payload = session_res.get("phase37_results")
        prov_label = str(session_res.get("provenance_class", "UNKNOWN"))
        display_status = f"SESSION_RUN_{prov_label}"
        out_base = st.session_state.get("p38_last_session_outdir")
        if out_base:
            run_fig_dir = Path(out_base) / "bulk_rnaseq_outputs" / "figures"

    k1, k2, k3, k4 = st.columns(4)
    k1.metric("Bulk RNA-seq Status", display_status)
    k2.metric("Data Provenance", prov_label)
    k3.metric("Surface Protein From RNA", "NEVER")
    k4.metric("Phase 29 Score Impact", "NONE")

    if bulk_payload is None:
        st.warning(
            f"**Missing-Data & Provenance Notice:** {state['message']} "
            f"(Expected real-data path: `{state['results_path']}`)."
        )
        st.markdown("##### Independent 5-Modality Evidence Comparison Scaffold (Zero Pooling / Zero Double Counting)")
        comp_df = build_independent_evidence_comparison(None, None)
        st.dataframe(comp_df, width="stretch", hide_index=True)
        return

    if prov_label != "REAL_EXPERIMENTAL_DATA":
        st.error(f"**{SYNTHETIC_WATERMARK}** — Interactive session output only; NOT biological evidence.")
    else:
        st.info("**PROVENANCE:** `REAL_EXPERIMENTAL_DATA` (RNA abundance only — NOT surface-protein restoration or clinical efficacy).")

    cfg = bulk_payload.get("config", {})
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Design Formula", str(cfg.get("design_formula", "N/A")))
    c2.metric("Genes Tested", str(cfg.get("n_genes_tested", 0)))
    c3.metric("Sig (padj < alpha)", str(cfg.get("n_sig_padj_alpha", 0)))
    c4.metric("Fit Type Used", str(cfg.get("fit_type_used", "N/A")))

    st.markdown("##### Target-Antigen Summaries (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`, `CD79A`, `CD72`)")
    st.dataframe(pd.DataFrame(bulk_payload.get("target_antigens", [])), width="stretch", hide_index=True)

    b_meta, b_figs, b_de, b_cmp, b_prov = st.tabs([
        "Samples, Groups & Batch",
        "PCA, Distance Heatmap & Volcano",
        "Top DE Results",
        "5-Modality Comparison (Unpooled)",
        "QC Warnings & Provenance",
    ])
    with b_meta:
        st.dataframe(pd.DataFrame(bulk_payload.get("sample_metadata", [])), width="stretch", hide_index=True)
        st.caption(f"Biological replicates per condition: `{cfg.get('bio_reps_per_condition', {})}` | Batch levels: `{cfg.get('batch_levels', [])}`")
    with b_figs:
        if run_fig_dir and run_fig_dir.exists():
            for fn, cap in [
                ("fig1_bulk_rnaseq_pca.png", "PCA on log2(normalized counts + 1)"),
                ("fig2_bulk_rnaseq_sample_distance_heatmap.png", "Sample-Distance Heatmap (Euclidean)"),
                ("fig3_bulk_rnaseq_volcano.png", "Differential Expression Volcano Plot"),
            ]:
                fp = run_fig_dir / fn
                if fp.exists():
                    st.image(str(fp), caption=cap, width="stretch")
        else:
            st.info("Generated figure PNGs are unavailable for this run.")
    with b_de:
        st.dataframe(pd.DataFrame(bulk_payload.get("top_de_genes", [])), width="stretch", hide_index=True)
    with b_cmp:
        st.dataframe(build_independent_evidence_comparison(bulk_payload, p37_payload), width="stretch", hide_index=True)
    with b_prov:
        warns = cfg.get("warnings", [])
        if warns:
            for w in warns:
                st.warning(w)
        else:
            st.info("No QC warnings recorded.")
        st.json({"software_versions": bulk_payload.get("software_versions", {}), "input_manifest": bulk_payload.get("input_manifest", {})})


def _render_phase37_validation_tab() -> None:
    """Render prospective Phase 37 experimental validation status (never modifies Phase 29 scores)."""
    st.subheader("Phase 37 Experimental Validation (Prospective Pipeline)")
    st.caption(
        "Displays ONLY verified `REAL_EXPERIMENTAL_DATA` packages ingested through `src/pipeline/phase37/`. "
        "Synthetic unit-test fixtures under `tests/phase37/fixtures/` are blocked from this view. "
        "Phase 29 computational scores remain completely unchanged."
    )

    state = load_phase37_dashboard_state()
    s1, s2, s3, s4 = st.columns(4)
    s1.metric("Ingestion Status", state["status"])
    s2.metric("Data Provenance", state["data_provenance_class"])
    s3.metric("Real Data Loaded", "True" if state["is_real_experimental_data"] else "False")
    s4.metric("Phase 29 Score Impact", "NONE")

    if not state["is_real_experimental_data"] or state["payload"] is None:
        st.warning(
            f"**Missing-Data & Provenance Notice:** {state['message']} "
            f"(Expected path when wet-lab data return: `{state['results_path']}`)."
        )
        st.markdown("##### Supported Phase 36/37 Immutable Input Schemas")
        schema_rows = [
            {
                "table_key": k,
                "filename": sc.filename,
                "required": sc.required,
                "mandatory_cols": len(sc.mandatory_columns),
                "primary_key": ", ".join(sc.primary_key),
                "description": sc.description,
            }
            for k, sc in INPUT_FILE_SCHEMAS.items()
        ]
        st.dataframe(pd.DataFrame(schema_rows), width="stretch", hide_index=True)

        st.markdown("##### Endpoint Tier Status (`AWAITING_REAL_EXPERIMENTAL_DATA`)")
        tier_rows = [
            {"Tier": "Tier A — RNA (RT-qPCR)", "Status": "NOT_INGESTED", "Bio Replicates": 0, "Rule": "BH q<0.05 & log2FC>=+0.585 (never yields SUCCESS alone)"},
            {"Tier": "Tier B — Surface Protein (Flow)", "Status": "NOT_INGESTED", "Bio Replicates": 0, "Rule": "Live singlets >=10k, calibrated MESF >=1.5x or >=+20 pp at q<0.05"},
            {"Tier": "Tier C — Cell Health", "Status": "NOT_INGESTED", "Bio Replicates": 0, "Rule": "Phase 36 >=70% live viability gate"},
            {"Tier": "Tier D — Functional CAR-T", "Status": "NOT_INGESTED", "Bio Replicates": 0, "Rule": ">=2 donors, UTD + KO-NEG controls, mixedlm interaction q<0.05"},
            {"Tier": "Final Outcome Classification", "Status": "INSUFFICIENT_DATA", "Bio Replicates": 0, "Rule": "SUCCESS / PARTIAL_SUCCESS / FAILURE / INSUFFICIENT_DATA"},
        ]
        st.dataframe(pd.DataFrame(tier_rows), width="stretch", hide_index=True)
        _render_phase38_upload_workflow()
        return

    payload = state["payload"]
    st.info(
        f"**Provenance:** `{payload.get('data_provenance_class')}` | "
        f"**SHA-256 Verified:** `{payload.get('sha256_verified')}` | "
        f"**Excluded QC Records:** `{payload.get('excluded_samples_count', 0)}` | "
        "All results represent *in vitro* validation only (NOT clinical efficacy)."
    )
    qcs = payload.get("qc_summary", {})
    qc1, qc2, qc3, qc4 = st.columns(4)
    qc1.metric("RNA Bio-Rep Rows Passed", str(qcs.get("tier_a_rna", {}).get("bio_rep_rows_passed", 0)))
    qc2.metric("Surface Flow Rows Passed", str(qcs.get("tier_b_surface_flow", {}).get("rows_passed", 0)))
    qc3.metric("Cell Health Flasks Passed", str(qcs.get("tier_c_cell_health", {}).get("rows_passed", 0)))
    qc4.metric("CAR-T Donors", str(qcs.get("tier_d_cart", {}).get("unique_donors", 0)))

    outcomes = payload.get("outcomes", [])
    st.markdown("##### Final Outcome Classification")
    if outcomes:
        st.dataframe(pd.DataFrame(outcomes), width="stretch", hide_index=True)
    else:
        st.info("No hypothesis outcome records present.")

    t_a, t_b, t_c, t_d = st.tabs([
        "Tier A: RNA Endpoint",
        "Tier B: Surface Protein Endpoint",
        "Tier C: Cell Health Endpoint",
        "Tier D: CAR-T Functional Endpoint",
    ])
    for tab_obj, key, empty_msg in [
        (t_a, "rna_stats", "No RNA endpoint statistics available."),
        (t_b, "surface_stats", "No surface-protein endpoint statistics available."),
        (t_c, "cell_health_summary", "No cell-health summary available."),
        (t_d, "cart_stats", "Optional CAR-T functional assay not provided."),
    ]:
        with tab_obj:
            rows = payload.get(key, [])
            if rows:
                st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)
            else:
                st.info(empty_msg)

    warns = list(payload.get("ingestion_warnings", [])) + list(payload.get("qc_warnings", []))
    if warns:
        with st.expander("Ingestion & QC Warnings", expanded=True):
            for w in warns:
                st.write(f"- {w}")
    _render_phase38_upload_workflow()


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

    with st.expander("Scientific Interpretation & Confidence-Tier Guide (Read First)", expanded=False):
        st.markdown(
            "- **What this system predicts:** Computational, hypothesis-generating priority scores (capped at `0.70` without wet-lab proof) over `296` drug-target-antigen hypotheses (`285` queue + `11` quarantined watchlist) in B-ALL — **not** clinical efficacy or proven antigen restoration.\n"
            "- **Confidence tiers:** Derived conservatively from biological-evidence completeness, independent replication, test sensitivity, ChEMBL target linkage, and adverse/collateral penalties (`HIGH = 0`, `MODERATE = 2`, `LOW = 224`, `INSUFFICIENT_EVIDENCE = 70`).\n"
            "- **RNA vs surface protein:** RNA upregulation does **not** prove cell-surface restoration; prior B-ALL datasets (e.g., `MENDELEY_X6KKJP7XYV`) document surface `CD19` collapse despite flat RNA.\n"
            "- **Baseline vs post-treatment protein:** `PXD016800` and `GSE302493` AbSeq measure **unperturbed baseline** surface antigen; `CCLE_PROTEOMICS_2020` measures **whole-cell lysate** (not surface). Post-treatment surface restoration remains `NOT_EXPERIMENTALLY_MEASURED`.\n"
            "- **CellGemma weight (`0.0`):** `0/13` official `google/cellgemma-e4b` `ExpressionDecoder` checkpoints match B-ALL; Phase 27 Stage 1 outputs carry `17/17` Phase 28 QC flags and contribute **zero** ranking weight.\n"
            "- **Why `Panobinostat -> CD22` and `Panobinostat -> MS4A1` remain `MODERATE` (`0.355`):** Both rely on a single cell line (`KOPN-8`, `GSE78234`, `n=4` pairs; non-significant in `REH`/`SEM`), `CD22` fails unpaired Welch BH FDR (`0.1760` vs paired `0.0300`), and neither has post-treatment surface-flow or CAR-T validation.\n"
            "- **Why `HIGH = 0`:** Achieving `HIGH` requires validated post-treatment surface-antigen gain and functional proof, neither of which exists yet.\n"
            "- **Required next evidence:** Prospective Phase 36 wet-lab validation (`>= 3–4` bio reps, `>= 70%` viability, calibrated `MESF`/flow cytometry, washout persistence, and conditional `>= 2`-donor `CAR-T` vs `UTD` + `KO-NEG` killing). See `reports/phase40/phase40_scientific_interpretation.md` and `reports/phase40/phase40_research_demo_guide.md`."
        )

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

    tab_queue, tab_detail, tab_wl, tab_figs, tab_supp, tab_p37, tab_p38 = st.tabs([
        f"Prioritization Queue ({len(filtered_queue)} / {summary['prioritization_rows']})",
        "Evidence Inspector",
        f"Quarantined Watchlist ({len(filtered_wl)} / {summary['watchlist_rows']})",
        "Figures & Provenance",
        "Phase 35 Supplemental Safety & Baseline Context",
        "Phase 37 Experimental Validation",
        "Phase 38 Bulk RNA-seq",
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

    with tab_supp:
        _render_phase35_supplemental_tab()

    with tab_p37:
        _render_phase37_validation_tab()

    with tab_p38:
        _render_phase38_bulk_rnaseq_tab()


render_page()
