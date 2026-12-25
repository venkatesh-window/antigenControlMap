# Phase 30 — Final Research Presentation Outline (13 Slides)

**Project:** *CellGemma-Powered Antigen Control Map*  
**Authoritative Commit:** `68b8609441917a87f35a4b432dcf8568217f80ca`  
**Mandatory Grounding Rule:** Every figure and metric cites actual Phase 27–29 repository artifacts. Zero invented impact percentages or unvalidated efficacy claims.

---

### Slide 1 — Title & Project Scope
- **Main message:** A zero-budget (INR 0), reproducible, multi-modal computational framework investigating CAR-T target-antigen loss in B-ALL with strict scientific safeguards.
- **Exact content:** Full research title; repository commit `68b8609`; target panel (`CD19`, `CD22`, `MS4A1`/`CD20`, `CD33`, `CD276`); headline status badge (`0/13` B-ALL decoders, `cellgemma_weight = 0.0`, `HIGH = 0`, `MODERATE = 2`, post-treatment surface restoration `NOT EXPERIMENTALLY MEASURED`).
- **Recommended figure/table:** Clean title slide with summary badge strip (no fabricated graphics).
- **Suggested visual layout:** Minimal hero title left-aligned; compact 4-card numeric status footer (`Phases 0–29`, `296` hypotheses, `17/17` Stage 1 QC'd, `INR 0`).

### Slide 2 — The Problem: Multi-Layer CAR-T Antigen Escape
- **Main message:** Antigen-negative relapse after CD19 CAR-T arises from distinct genetic, transcriptional, splicing, and post-translational mechanisms — requiring multi-layer modeling.
- **Exact content:** Genetic deletions/truncations (irreversible via RNA modulation), transcriptional repression (`PAX5`, `EBF1`, `ZNF143`), RNA stability/splicing (`NUDT21`, `SRSF3`), trafficking/glycosylation (`SPPL3`, `CD81`); note B-ALL diploid baseline CN `2.0` (`DepMap 24Q4`).
- **Recommended figure/table:** Structured diagram summarizing the 4 escape layers + `reports/phase5/phase5_copy_number_summary.csv` CN summary.
- **Suggested visual layout:** Horizontal 4-column mechanism swimlane across the center; small callout strip at bottom showing diploid CN status.

### Slide 3 — Six-Pillar Architecture & Phases 0–29 Evolution
- **Main message:** Linear, traceable engineering progressed from registry setup to real Kaggle Stage 1 execution, technical QC, and fail-closed Phase 29 integration.
- **Exact content:** Six research pillars; timeline grouping Phases 0–3 (registry/baseline), 4–15 (six pillars, cloud gates, multimodal CAR-T; Phase 11 absent/consolidated in Phase 13), 16–26 (external audits, `cropseq_nalm6.rds`, Stage 2 POC, Stage 1 bundle), 27 (DESeq2, ChEMBL, Kaggle Stage 1), 28 (QC), 29 (conservative integration).
- **Recommended figure/table:** Table from [README.md](../README.md) Section 2 + [phase29_evidence_inventory.csv](../reports/phase29/phase29_evidence_inventory.csv) (`43` sources).
- **Suggested visual layout:** Top-half horizontal chevron timeline; bottom-half 2x3 pillar grid.

### Slide 4 — Evidence Availability & Strict Modality Separation
- **Main message:** RNA, baseline surface protein, total-cell lysate protein, and CellGemma technical tokens are never pooled or treated as interchangeable.
- **Exact content:** 10 antigens x 9 evidence layers highlighting `POST_TREATMENT_SURFACE_RESTORATION = NOT_EXPERIMENTALLY_MEASURED` across every antigen, `CCLE` marked total lysate (NOT surface), and `Mendeley`/`PXD016800` marked baseline only.
- **Recommended figure/table:** [fig1_evidence_availability_heatmap.png](../reports/phase29/figures/fig1_evidence_availability_heatmap.png).
- **Suggested visual layout:** Full-width heatmap with compact 3-bullet callout below explaining the red `NONE` column.

### Slide 5 — Why RNA Alone Cannot Prove Surface Restoration
- **Main message:** Primary paired diagnosis-to-relapse B-ALL data prove surface `CD19` protein collapses dramatically despite near-flat mRNA.
- **Exact content:** `MENDELEY_X6KKJP7XYV` (`n=3` paired patients): `CHP105->R` (`RNA +0.0305` vs `AbSeq -2.3822`), `CHP136->R` (`-0.1245` vs `-2.9292`), `UP29B->R` (`-0.1293` vs `-2.5417`); single-cell `rho` inverts from positive to negative. Emphasize observational relapse (NOT drug rescue).
- **Recommended figure/table:** [fig3_baseline_rna_vs_abseq_decoupling.png](../reports/phase29/figures/fig3_baseline_rna_vs_abseq_decoupling.png).
- **Suggested visual layout:** Left 65% chart; right 35% patient delta mini-table + single warning box (`RNA != Surface Protein`).

### Slide 6 — B-ALL RNA Evidence Across Strictly Faceted Modalities
- **Main message:** Each RNA platform retains its own unit, scale, replicate count, and caveat without cross-modality meta-analysis.
- **Exact content:** Panel A `GSE214319` PyDESeq2 (`n=2 vs 2`; `REH-WT` mean-fit Jaccard `0.0041`; `CD276` filtered); Panel B `GSE78234` RMA (`n=4 vs 4`; `Jurkat` excluded); Panel C `GSE272398` `ZNF217` KO (`n=2 vs 2` per sgRNA contrast; `6` libraries total); Panel D `E-MTAB-13204` `NALM6_noNK` (`n=1` pooled lane; `3` sgRNAs != bio replicates).
- **Recommended figure/table:** [fig2_rna_evidence_by_modality_facet.png](../reports/phase29/figures/fig2_rna_evidence_by_modality_facet.png).
- **Suggested visual layout:** Large 2x2 faceted figure occupying ~80% of canvas with crisp caption footer.

### Slide 7 — Phase 27 Real Kaggle Stage 1 Execution
- **Main message:** Genuine `google/cellgemma-e4b` Stage 1 inference executed cleanly on free hardware, but zero official decoders match B-ALL.
- **Exact content:** Kaggle `GPU T4 x2`, `single_best_gpu` (all `623` modules on GPU `1`, `0.0 GiB` on GPU `0`, peak VRAM `10.41–10.42 GiB`, `4-bit NF4 FP16`), `17/17` `NALM6_noNK` targets, `0` NK cells, `0` NaN/Inf logits, `4/4` manifest SHA-256 OK, **`0/13` B-ALL-matched decoders**, `CD19` outside `top_k=1000` (`#1767`/`#1833`).
- **Recommended figure/table:** [fig3_nalm6_cropseq_17targets_antigens.png](../reports/phase27/figures/fig3_nalm6_cropseq_17targets_antigens.png) + compact execution-spec table.
- **Suggested visual layout:** Left 50% execution/decoder audit table; right 50% CROP-seq context figure.

### Slide 8 — Phase 28 Technical Quality Control of Stage 1 Emissions
- **Main message:** Rigorous QC revealed generation-limit truncation, zero-DOWN early stops, vocabulary drops, and stochastic repetitions — all preserved verbatim.
- **Exact content:** `17/17` `PASS_WITH_QC_FLAGS`; **`11/17` potentially truncated** (`JAK1` `256/256`; `10` Gate 2 `512/512`); **`6/17` early-stopped (`0` DOWN)**; **`113` dropped signed tokens** (`112` in tokenizer/KG + `1` `-Y` in `KIAA0922`); `39` duplicate rows; `2` U/D self-overlaps (`KLF16:TCL1A`, `ZC3H11A:HLA-DRA`); **`CD19` = `0/17`**.
- **Recommended figure/table:** [fig2_generation_limit_truncation.png](../reports/phase28/figures/fig2_generation_limit_truncation.png) & [fig4_cellgemma_stage1_qc_vs_stage_c_overlap.png](../reports/phase29/figures/fig4_cellgemma_stage1_qc_vs_stage_c_overlap.png).
- **Suggested visual layout:** Side-by-side 2-panel graphic (left: truncation bars; right: QC-annotated Stage C overlap heatmap with `w = 0.0` banner).

### Slide 9 — Dynamic ChEMBL Discovery & Safety/Collateral Risk
- **Main message:** ChEMBL evidence characterizes primary-target biochemical potency — not direct antigen binding — and must be weighed against normal-tissue and collateral-loss risk.
- **Exact content:** `14/28` Stage C targets resolved in ChEMBL, `70` PubChem-enriched compounds (`203` bioactivity + `60` mechanism = `263` total Stage D molecules), `254` pChEMBL rows, `5/6` cohort drugs (`Malt1-Mi2` unresolved); `GTEx v8` ubiquitous flags (`CD276`, `CD81`, `NUDT21`, `SRSF3`, `SPPL3`, `PRDX1`); `GSE221273` `Malt1-Mi2` collateral risk `1.00`; `Decitabine` `CD276` `+1.3024` checkpoint caution; `CD33`/`CD38` missing from local 20–22-gene safety panel.
- **Recommended figure/table:** [fig5_chembl_dynamic_bioactivity.png](../reports/phase27/figures/fig5_chembl_dynamic_bioactivity.png) & [fig6_safety_and_collateral_risk_matrix.png](../reports/phase29/figures/fig6_safety_and_collateral_risk_matrix.png).
- **Suggested visual layout:** Split 50/50 side-by-side charts with 2 concise takeaway bullets underneath.

### Slide 10 — Phase 29 Conservative Tiering & Uncertainty Profile
- **Main message:** Fail-closed scientific rules block `HIGH` confidence and assign zero weight to out-of-context CellGemma emissions.
- **Exact content:** **`296` total hypotheses** (`285` prioritization + `11` watchlist); **`HIGH = 0`**, **`MODERATE = 2`**, **`LOW = 224`**, **`INSUFFICIENT_EVIDENCE = 70`**; `cellgemma_weight = 0.0`; top uncertainty flags (`CELLGEMMA_OOC_0_OF_13`, `NO_POST_TREATMENT_SURFACE_PROTEIN`, `BIOCHEMICAL_ONLY_NO_BALL_DRUG_RNA`, `SAME_DS_CD19_CD22_DOWN`).
- **Recommended figure/table:** [fig5_hypothesis_tier_and_uncertainty_profile.png](../reports/phase29/figures/fig5_hypothesis_tier_and_uncertainty_profile.png).
- **Suggested visual layout:** Full-width 2-panel chart with thin summary metric ribbon above (`296 | HIGH: 0 | MOD: 2 | LOW: 224 | INSUFF: 70`).

### Slide 11 — Lead RNA-Only Hypotheses vs Downgraded / Watchlisted Signals
- **Main message:** Only two single-line `KOPN-8` Panobinostat hypotheses remain `MODERATE`, while `Dexamethasone -> CD33` was downgraded to `LOW` and `Malt1-Mi2` was quarantined.
- **Exact content:**
  - `Panobinostat -> CD22` (`MODERATE`, `0.3550`): `KOPN-8` only, **paired `padj = 0.0300` vs Welch `adjusted_p_value_welch = 0.1760`**, HDAC potency (not direct `CD22` binding).
  - `Panobinostat -> MS4A1` (`MODERATE`, `0.3550`): `KOPN-8` only, **paired `0.0073` & Welch `0.0247`**, HDAC potency (not direct `MS4A1` binding).
  - `Dexamethasone -> CD33` (`LOW`, `0.1200`): two sublines in one `n=2 vs 2` study, VST `NALM6 padj = 0.0916`, same-dataset `CD19`/`CD22` down penalty (`-0.08`), `NOT_IN_PHASE14_RISK_TABLE`, `MISSING_FROM_LOCAL_SAFETY_PANEL`.
  - Watchlist (`11` rows): `Malt1-Mi2` (`UNRESOLVED_CHEMBL_ID`), `Dexamethasone -> CD19/CD22`, `Panobinostat -> CD33` (`SEM`), `CD276` checkpoint rows.
- **Recommended figure/table:** Compact comparison table from [phase29_candidate_prioritization.csv](../reports/phase29/phase29_candidate_prioritization.csv) + [phase29_adverse_and_unresolved_watchlist.csv](../reports/phase29/phase29_adverse_and_unresolved_watchlist.csv).
- **Suggested visual layout:** Top 55% 3-row lead-candidate table; bottom 45% red-bordered watchlist strip.

### Slide 12 — Limitations & Scientific Integrity Guardrails
- **Main message:** Transparent reporting of missing evidence is a strength of the framework — preventing premature biological or clinical claims.
- **Exact content:** `0/13` B-ALL decoders; `0` post-treatment surface-protein assays; `0` CAR-T cytolysis assays; `11/17` truncated & `6/17` zero-DOWN Stage 1 outputs; small-`n` / single-line RNA limits; `31/40` tracked vs `8/40` gitignored vs `1/40` external reproducibility inputs; `145` automated tests passed (prior to Phase 30 doc tests).
- **Recommended figure/table:** Bullet matrix paired with SHA-256 verification scorecard (`P27: 36/36 + 10/10`, `P28: 13/13`, `P29: 19/19`, `40/40` inputs unchanged).
- **Suggested visual layout:** 2-column layout (left: scientific boundaries; right: verification & reproducibility scorecard).

### Slide 13 — Proposed Wet-Lab Validation & Next Steps
- **Main message:** All computational outputs serve to focus a testable, controlled wet-lab validation plan — none are completed experiments.
- **Exact content:** Dose/time-course `Panobinostat` + controls in `KOPN-8`, `NALM6`, `REH`, `SEM` (`n >= 3` bio replicates); **paired RT-qPCR/RNA-seq + surface flow cytometry (MFI, `%`+)** for `CD19`/`CD22`/`MS4A1`/`CD33`/`CD276`; viability/apoptosis; antigen-dependent CAR-T co-culture cytolysis; primary relapse samples; future B-ALL-specific `ExpressionDecoder` training only when replicated perturbation data permit.
- **Recommended figure/table:** [reports/phase20/phase20_experimental_validation_blueprint.md](../reports/phase20/phase20_experimental_validation_blueprint.md) workflow diagram.
- **Suggested visual layout:** 5-step left-to-right experimental gate diagram with clear `PROPOSED — NOT EXECUTED` header label.
