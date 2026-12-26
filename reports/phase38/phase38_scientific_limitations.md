# Phase 38 — Scientific Limitations

1. **No new real experimental data:** `AWAITING_REAL_BULK_RNASEQ_DATA` (`0` real bulk RNA-seq datasets analyzed in Phase 38); synthetic counts validate software behavior only, not biology.
2. **RNA != surface protein != CAR-T efficacy:** Bulk RNA-seq captures mRNA abundance across pooled cells only (`surface_protein_status = NOT_MEASURED_BY_RNASEQ`) and cannot detect isoform/trafficking defects, post-translational loss, or CAR-T killing.
3. **No double counting across RNA assays:** Bulk RNA-seq (`A_BULK_RNASEQ_DESEQ2`) and RT-qPCR (`B_RTQPCR`) are displayed side by side (`pooled_with_other_modalities = False`) and never combined into one meta-analytic `p`-value.
4. **Confounded / small-`n` designs:** Disconnected batch-condition designs are rejected outright rather than adjusted incorrectly; `n = 2` biological replicates are rejected by default (`min_bio_reps_per_group = 3`).
5. **Single-contrast adapter scope:** Current PyDESeq2 adapter evaluates one pairwise contrast (`treated_level` vs `reference_level`) per uploaded matrix; multi-line or multi-timepoint cohorts should be uploaded separately per cell line to preserve Phase 36's no-cross-line-pooling rule.
6. **External Phase 27 Stage 1 archive:** `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B) remains unpublished pending explicit user approval for GitHub Release `v1.0-phase27-stage1`.
7. **Manual browser visual check pending:** All 7 Explorer tabs are verified via headless `AppTest`; a human visual spot-check in `streamlit run app.py` is recommended before live demos.
