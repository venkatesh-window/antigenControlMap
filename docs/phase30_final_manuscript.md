# CellGemma-Guided Discovery of Drugs Potentially Associated with Restoring CAR-T Target Antigens in Treatment-Resistant B-ALL

**Authoritative Computational Commit:** `68b8609441917a87f35a4b432dcf8568217f80ca` (`main`, Phases 0–29)  
**Total Software & Dataset Budget:** INR 0 (open-source Python, public repositories, free cloud GPU)  
**Document Type:** Final computational research manuscript (hypothesis-generating only; zero wet-lab efficacy claims)

---

## 1. Title and Abstract

**Title:** *CellGemma-Powered Antigen Control Map: A Six-Pillar Computational Framework for Discovering Antigen-Restoration Mechanisms and Drug Candidates in CAR-T Resistance*

**Abstract:** Target-antigen loss limits durable remission after chimeric antigen receptor T-cell (CAR-T) therapy in B-cell acute lymphoblastic leukemia (B-ALL). Here we present a reproducible, zero-budget computational framework spanning Phases 0–29 (Phase 11 intentionally absent and consolidated in Phase 13) that evaluates candidate regulators and small molecules potentially associated with `CD19`, `CD22`, `MS4A1` (`CD20`), `CD33`, and `CD276` (`B7-H3`) expression while strictly separating incompatible biological modalities. We integrated NCBI raw-count bulk RNA-seq (`GSE214319`, PyDESeq2, `n=2 vs 2`), microarray pharmacotranscriptomics (`GSE78234`, `n=4 vs 4`), CRISPR knockout RNA-seq (`GSE272398`, `n=2 vs 2` per sgRNA contrast; `6` libraries across `2` sgRNAs + scramble), single-lane NALM6 CROP-seq pseudobulk (`E-MTAB-13204` / `syn53165493`, `n=1` pooled lane), baseline surface-protein assays (`MENDELEY_X6KKJP7XYV` AbSeq, `PXD016800` biotin-LC-MS/MS), baseline whole-cell lysate proteomics (`CCLE_PROTEOMICS_2020`), dynamic ChEMBL v35 target/potency queries, normal-tissue safety atlases (`GTEx v8`, `HPA`), and genuine `google/cellgemma-e4b` Stage 1 cloud execution (`17/17` `NALM6_noNK` targets). Across `13` upstream CellGemma `ExpressionDecoder` checkpoints, **`0/13` matched B-ALL**. Phase 28 technical quality control flagged all `17/17` Stage 1 outputs as `PASS_WITH_QC_FLAGS` (`11/17` potentially truncated, `6/17` early-stopped with zero DOWN emissions, `113` dropped signed tokens, `39` duplicate rows, `2` within-target self-overlaps, and `0/17` `CD19` emissions); accordingly, Phase 29 assigned **`cellgemma_weight = 0.0`**. Among **`296`** conservatively tiered Phase 29 hypotheses (`285` prioritization queue, `11` adverse/unresolved watchlist), **`HIGH = 0`**, **`MODERATE = 2`** (`Panobinostat -> CD22` score `0.3550`; `Panobinostat -> MS4A1` score `0.3550`), **`LOW = 224`** (including `Dexamethasone -> CD33`, score `0.1200`), and **`INSUFFICIENT_EVIDENCE = 70`**. Because post-treatment surface-antigen restoration is **`NOT EXPERIMENTALLY MEASURED`** and CAR-T cytolysis/efficacy validation is **`NOT PERFORMED`**, all prioritized pairs remain RNA-only hypotheses requiring prospective experimental testing.

---

## 2. Introduction and Research Motivation

Anti-CD19 CAR-T therapy achieves high initial response rates in relapsed/refractory B-ALL, yet antigen-low or antigen-negative relapse remains a critical failure mode. Prior computational screening workflows often conflate bulk mRNA shifts with cell-surface epitope availability, pool incompatible platforms (RNA-seq, microarray, single-cell pseudobulk), or treat foundation-model token outputs as validated biology. This project was designed as a transparent, INR 0, reproducible research platform that enforces strict modality separation, provenance hashing, failure disclosure, and conservative confidence ceilings from data discovery (Phase 0–1) through final multi-modal integration (Phase 29).

---

## 3. CAR-T Antigen Escape in B-ALL

Antigen loss in B-ALL operates across distinct molecular layers that differ in drug reversibility and observability:
- **Genetic loss or truncation:** Copy-number deletions or frameshift mutations (audited via `DepMap 24Q4` absolute copy number; baseline B-ALL median diploid CN `2.0` for `CD19`, `CD22`, `MS4A1`).
- **Transcriptional / splicing / RNA-stability regulation:** Perturbations of `PAX5`, `EBF1`, `IKZF1`, `ZNF143`, `NUDT21`, `SRSF3`, or alternative polyadenylation/splicing pathways (`GSE191007`, `GSE225754`/`GSE225755`, `GSE190841`).
- **Post-translational trafficking and glycosylation:** Mechanisms such as `SPPL3` or chaperone `CD81` that can alter surface presentation independently of steady-state mRNA.

Empirical paired single-cell evidence already available locally confirms this decoupling: in Domizi et al. (2025) (`MENDELEY_X6KKJP7XYV`, `n=3` matched primary diagnosis/relapse patient pairs), surface `CD19` AbSeq collapsed by **`-2.3822` to `-2.9292` CLR units** while mean `CD19` RNA shifted by only **`+0.0305` to `-0.1293` log1p units**, and within-sample single-cell correlation inverted from positive (`+0.2601` to `+0.4909`) to negative (`-0.1042` to `-0.1182`). Similarly, in single-patient `GSE153697` (`n=1`), post-CAR-T `T2-CD19neg` relapse cells retained B-cell identity (`1.1330`) and detectable `CD19` mRNA (`46.47%` nonzero). Thus, **RNA upregulation can never be treated as proof of surface-protein restoration**.

---

## 4. Research Objectives

1. Construct a verified, provenance-hashed public-dataset registry covering B-ALL antigen-loss contexts (`CD19`, `CD22`, `MS4A1`/`CD20`, `CD33`, `CD276`, plus extended markers `CD79A`, `CD72`, `CD81`, `CD38`, `GPNMB`).
2. Evaluate genuine `google/cellgemma-e4b` feasibility, decoder compatibility, target visibility (`top_k=1000`), and Stage 1 execution on free cloud GPU without fabricating predictions.
3. Integrate drug-treatment and genetic-perturbation RNA evidence, baseline surface and total-lysate protein layers, dynamic ChEMBL bioactivity records, and normal-tissue safety atlases without cross-modality pooling.
4. Prioritize candidate hypotheses conservatively under fail-closed scientific safeguards that block `HIGH` confidence until post-treatment surface-protein restoration is experimentally measured.

---

## 5. Overall Computational Architecture

The codebase is organized into modular Python packages under `src/` with six research pillars (Context/Mechanism, Regulator Discovery, RNA-to-Protein Validation, Drug Safety/Selectivity, Secondary Antigen Escape, and Multi-Context Validation):
- **Phases 0–3:** Dataset registry (`data/registry/`), preprocessing (`src/preprocessing/`), baseline differential expression, correlations, and pathway enrichment (`src/baseline/`).
- **Phases 4–15:** Six-pillar scoring (`src/pillars/`), DepMap CN (`src/genetics/`), HPA/GTEx safety (`src/safety/`), multimodal CAR-T datasets (`src/preprocessing/phase14_multimodal.py`), free-cloud CellGemma compatibility and technical-vs-B-ALL eligibility gates (`src/cellgemma/`, `src/cloud/`), and Streamlit UI (`app.py`, Phases 0–15 views).
- **Phases 16–26:** External B-ALL dataset audits (`GSE272398`, `GSE214319`, `GSE78234`), separate-modality integration (Phase 18), prioritization baseline (Phase 19), prospective wet-lab blueprint (Phase 20), `0/13` decoder audit (Phase 21), `E-MTAB-13204` (`cropseq_nalm6.rds`) integrity verification (Phases 22–24), isolated Stage 2 PyTorch POC (Phase 25), and Stage 1 prompt preparation plus self-contained Kaggle bundle (Phase 26).
- **Phase 27 (`src/pipeline/phase27/`):** End-to-end automated Stages A–F (`GSE214319` NCBI raw-count PyDESeq2, `E-MTAB-13204` `NALM6_noNK` pseudobulk/pathways, dynamic ChEMBL v35 discovery, addendum corrections) plus real Kaggle `GPU T4 x2` Stage 1 execution (`17/17` targets).
- **Phase 28 (`src/pipeline/phase28/`):** Read-only technical QC of the immutable Phase 27 Kaggle output ZIP (`29,457` B, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`).
- **Phase 29 (`src/pipeline/phase29/`):** Isolated, CPU-only, read-only biological evidence integration (`43` inventoried sources, `40/40` hashed inputs unchanged post-run, fail-closed scientific invariant gate).

---

## 6. Dataset Selection and Provenance

Core verified sources feeding Phases 27–29 (full hashes in [DATA_PROVENANCE.md](../DATA_PROVENANCE.md) and [phase29_evidence_inventory.csv](../reports/phase29/phase29_evidence_inventory.csv)):
- **`GSE214319` (bulk RNA-seq, dexamethasone vs vehicle, `n=2 vs 2`):** `NALM6`, `REH-WT`, `REH-GCR`. Primary modality in Phase 29 is NCBI raw integer counts analyzed via PyDESeq2 (`19,784`, `21,278`, and `22,035` tested genes). Author VST (`GSE214319_VST_data_cell_lines.xlsx`) is retained strictly as a non-primary orthogonal check (`is_primary_for_dataset = False`) to prevent double-counting.
- **`GSE78234` (`GPL570` RMA microarray, panobinostat 5 nM 24h vs untreated, `n=4 vs 4`):** `KOPN-8`, `REH`, `SEM`, plus T-ALL comparator `Jurkat` (`is_b_all = False`, excluded from B-ALL support counts).
- **`GSE272398` (bulk RNA-seq, `RSEM-DESeq2`, `ZNF217` KO vs scramble, `n=2 vs 2` per sgRNA contrast; `6` libraries total: `2` `sgZNF217-1164` + `2` `sgZNF217-833` + `2` `sgScramble`):** `KOPN-8` (`sgZNF217-1164`, `sgZNF217-833`).
- **`E-MTAB-13204` / `syn53165493` (`cropseq_nalm6.rds`, `867.07 MiB` local, gitignored):** Strictly `CROPseq_NALM6_noNK` monoculture (`0` NK co-culture cells; `17` perturbation targets; `n_biological_replicates = 1` single pooled lane; `3` sgRNAs per target are not biological replicates).
- **Baseline protein sources:** `MENDELEY_X6KKJP7XYV` (`bd_rhapsody_citeseq_abseq_clr`; `CD19`, `MS4A1`, `CD38` only; `BM17492` healthy bridge excluded from malignant deltas), `PXD016800` (`lcms_surfaceome_biotin_log2`; `27` baseline samples covering `9/10` panel antigens; `GPNMB` absent; `Bcell` healthy reference), and `CCLE_PROTEOMICS_2020` (`lcms_total_lysate_proteomics`; `REH`, `NALM6`, `SEM` total whole-cell lysate, never surface protein). `GSE302493` raw archive remains unprocessed in Phase 29.
- **ChEMBL v35 & safety references:** Phase 27 Stage D queried `28` Stage C-derived targets dynamically (`14/28` resolved to human ChEMBL target IDs; `70` PubChem-enriched subset compounds in `stage_d_discovered_compounds.csv`; `203` bioactivity molecules + `60` disjoint mechanism molecules = `263` total Stage D molecules; `254` human pChEMBL records; `61` mechanism rows) plus `6` cohort drugs (`5/6` resolved; `Malt1-Mi2` fuzzy match to `CHEMBL4568735` rejected). Safety/CN references cover `22` genes (`GTEx v8`), `20` genes (`HPA P5`), and `20` genes (`DepMap 24Q4 CN`).
- **Exclusions:** `GSE169152` quarantined (corrupted decimals); `CYTOBANK_121064/121078/121091` and `DRUGBANK_PUBLIC` blocked (auth/registration); `GSE190841_cd19_apa_events.csv` has `0` data rows; five pretraining-overlapping datasets (`TAHOE_100M`, `FIGSHARE_29498366`, `GSE92742`, `GSE139944`, `GSE133344`) excluded from independent validation.

---

## 7. RNA, Surface-Protein, Total-Protein, and Perturbation Evidence Integration

Phase 29 builds strictly separated tables (`phase29_rna_evidence.csv`, `232` rows; `phase29_surface_and_total_protein_evidence.csv`, `171` rows; `phase29_cellgemma_technical_emissions.csv`, `86` rows; `phase29_chembl_drug_target_evidence.csv`, `272` rows; `phase29_cohort_safety_context.csv`) and never pools effect sizes across incompatible platforms (`DESeq2 log2FC`, `delta RMA log2`, `RSEM log2FC`, `delta log1p CP10K`, `reused_phase19_direction_only`, `AbSeq CLR`, `LFQ surfaceome`, `total lysate`). Cross-source harmonization maps `KIAA0922` -> `TMEM131L`, `CD20`/`CD20/MS4A1`/AbSeq epitopes -> `MS4A1`, `KOPN8` -> `KOPN-8`, and `REH-WT` -> `REH`, while keeping `REH-GCR` distinct from `REH`, `Jurkat` marked `is_b_all = False`, and `Malt1-Mi2` explicitly `UNRESOLVED_CHEMBL_ID`. Legacy cohorts `GSE212591`, `GSE34880`, and `GSE221273` carry direction-only labels (`n_replicates_per_arm = 0`) and are flagged accordingly. See [fig1_evidence_availability_heatmap.png](../reports/phase29/figures/fig1_evidence_availability_heatmap.png), [fig2_rna_evidence_by_modality_facet.png](../reports/phase29/figures/fig2_rna_evidence_by_modality_facet.png), and [fig3_baseline_rna_vs_abseq_decoupling.png](../reports/phase29/figures/fig3_baseline_rna_vs_abseq_decoupling.png).

---

## 8. CellGemma Methodology and Actual Execution Results

Official `google/cellgemma-e4b` (pinned revision `6212145e0131d3744171739ea5232afc6aaa7c76`, Apache 2.0) was audited in Phases 1–26. Across all `13` upstream `ExpressionDecoder` checkpoints (`dong`, `emeraldbay`, `hepg2`, `jurkat`, `k562`, `l1000`, `norman`, `parse`, `rpe1`, `sciplex`, `tahoe`, `tisch`, `vcc`), **`0/13` match B-ALL**, and zero community B-ALL decoders were found. Within the `NALM6_noNK` official `top_k=1000` `Source:` prompt window, `CD19` (`#1767` tok-matched / `#1833` all-21,501), `CD22` (`#3311`), `MS4A1` (`#9807`), `CD33` (`#9321`), `CD276` (`#12687`), `CD79A` (`#1191`), `CD72` (`#3206`), and `PAX5` (`#1033`) all fall outside `top_k=1000` (`CD81` `#245` and `EBF1` `#828` are visible).

In Phase 27, genuine Stage 1 inference was executed on **Kaggle Notebooks Free (`GPU T4 x2`)** using the `single_best_gpu` strategy (`4-bit NF4 FP16`, all `623` modules placed on GPU `1`, `0.0 GiB` on GPU `0`, peak VRAM `10.41–10.42 GiB`, `0` offloaded modules, `129.24s` model load). All **`17/17`** `CROPseq_NALM6_noNK` perturbation targets completed (`0` NK cells, `0` NaN/Inf logits, `4/4` internal manifest SHA-256 checks passed, `17/17` local prompt hashes matched). Earlier Phase 14/15 `NOT EXECUTED` records reflect pre-Kaggle local-workstation execution checks and are preserved as historical snapshots.

---

## 9. Phase 28 Technical Quality-Control Findings

Read-only QC of `phase27_kaggle_cellgemma_outputs.zip` ([reports/phase28/phase28_qc_report.md](../reports/phase28/phase28_qc_report.md)) found:
- **Overall QC classification:** **`17/17` `PASS_WITH_QC_FLAGS`** (`0` `FAIL_INTEGRITY`).
- **Generation-limit hits (flagged `POTENTIALLY_TRUNCATED`, not automatically invalid):** **`11/17`** (`1` Gate 1 `JAK1` at `256/256`; `10` Gate 2 targets at `512/512`: `FADD`, `IFNGR2`, `JAK2`, `KIAA0922`, `KLF16`, `PRKCQ`, `RFXAP`, `SPN`, `SPPL3`, `ZC3H11A`).
- **Early-stopping targets with zero DOWN emissions:** **`6/17`** (`CASP8`, `CHD7`, `CMIP`, `HMG20A`, `RAPGEF6`, `STAT1`).
- **Raw-vs-parsed vocabulary discrepancies:** **`113` dropped signed tokens** across `13/17` targets (`112` valid in `tokenizer.json` non-bracket `added_tokens` and `kg_sentences.json` but excluded by the `21,501`-gene NALM6 filter; `1` token `-Y` in `KIAA0922` position `245` absent from all checked local vocabularies; `0` exact re-parse mismatches; `0` non-`+`/`-` tokens).
- **Duplicate symbols (preserved verbatim):** `39` rows (`39` excess UP, `2` excess DOWN across `13/17` targets).
- **Within-target UP/DOWN self-overlaps:** `2` gene-target pairs (`KLF16:TCL1A`, `ZC3H11A:HLA-DRA`).
- **Priority-panel technical emissions (NOT biological evidence):** **`CD19` = `0/17`**, `CD22` = `3/17` UP, `MS4A1` = `9/17` UP, `CD79A` = `4/17` UP / `1/17` DOWN, and `0/17` for `CD33`, `CD276`, `CD72`, `CD81`, `PAX5`, and `EBF1`. Of Phase 27 Stage C's `28` derived targets, `15/28` appear in raw emissions (`8/14` ChEMBL-resolved targets).

See [fig2_generation_limit_truncation.png](../reports/phase28/figures/fig2_generation_limit_truncation.png) and [fig4_cellgemma_stage1_qc_vs_stage_c_overlap.png](../reports/phase29/figures/fig4_cellgemma_stage1_qc_vs_stage_c_overlap.png).

---

## 10. Phase 29 Conservative Evidence Integration

Phase 29 enforced fail-closed scientific invariants (`validate_phase29_scientific_invariants()`):
- **`cellgemma_weight = 0.0`** and `b_all_decoder_matched = False` across all tables.
- **`HIGH` confidence strictly forbidden** until post-treatment surface-protein restoration is experimentally measured (`post_treatment_surface_protein_status = NOT_EXPERIMENTALLY_MEASURED`).
- **Directional role separated from confidence tier:** Adverse (`ADVERSE_SIGNAL_RNA_DOWN`), discordant (`MIXED_LINE_DISCORDANT_RNA`), checkpoint-caution (`CHECKPOINT_UP_CAUTION_RNA_ONLY`), and unresolved-ID (`Malt1-Mi2`) rows are quarantined into `phase29_adverse_and_unresolved_watchlist.csv`.
- **`MODERATE` replication & collateral eligibility gate:** Requires `RESTORATION_HYPOTHESIS_RNA_ONLY`, resolved `molecule_chembl_id`, `collateral_risk_score < 0.8`, non-direction-only source, **`n_up_n3 >= 1` OR `n_independent_rna_up_datasets >= 2`** (two sublines inside one `n=2 vs 2` dataset do **not** satisfy independent replication), and **no** significant `CD19`/`CD22` RNA downregulation by the same drug in the same B-ALL dataset (triggers fail-closed disqualification and `-0.08` penalty).
- **ChEMBL component scope (`+0.12`):** Explicitly tagged `biochemical_potency_primary_drug_target_not_direct_antigen_binding` (reflecting primary-target biochemical potency on `HDAC` enzymes or `Glucocorticoid receptor`, not direct binding to `CD22`, `MS4A1`, or `CD33`).
- **Score ceiling:** `0.70` maximum; `car_t_efficacy_claimed = False`; `clinical_efficacy_claimed = False`.

---

## 11. Candidate Prioritization Results

Across **`296`** total hypotheses (`285` prioritization queue + `11` watchlist; [phase29_candidate_prioritization.csv](../reports/phase29/phase29_candidate_prioritization.csv), [fig5_hypothesis_tier_and_uncertainty_profile.png](../reports/phase29/figures/fig5_hypothesis_tier_and_uncertainty_profile.png)): **`HIGH = 0`**, **`MODERATE = 2`**, **`LOW = 224`**, **`INSUFFICIENT_EVIDENCE = 70`**.

| Rank | Compound | ChEMBL ID | Antigen | Tier | Score | Indep. Datasets / B-ALL RNA | Statistical / Scope Caveats |
|---:|---|---|---|---:|---:|---|---|
| 1 | `Panobinostat` | `CHEMBL483254` | `CD22` | **`MODERATE`** | **`0.3550`** | `1` (`GSE78234`, `n=4 vs 4`, `KOPN-8` `+0.7361` delta RMA log2) | `FLAG_SINGLE_LINE_KOPN8_ONLY`; **`FLAG_PAIRED_ONLY_WELCH_FDR_0_176`** (paired BH `padj = 0.0300` vs Welch BH `adjusted_p_value_welch = 0.1760`); non-sig in `REH`/`SEM`; HDAC potency, not direct `CD22` binding |
| 2 | `Panobinostat` | `CHEMBL483254` | `MS4A1` | **`MODERATE`** | **`0.3550`** | `1` (`GSE78234`, `n=4 vs 4`, `KOPN-8` `+2.7958` delta RMA log2) | `FLAG_SINGLE_LINE_KOPN8_ONLY`; both paired (`0.0073`) and Welch (`0.0247`) significant in `KOPN-8` only; non-sig in `REH`/`SEM`; `FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED`; HDAC potency, not direct `MS4A1` binding |
| 3 | `Dexamethasone` | `CHEMBL384467` | `CD33` | **`LOW`** | **`0.1200`** | `1` (`GSE214319`, `n=2 vs 2`; `NALM6 +1.8440`, `REH-GCR +2.1867`, `REH-WT` inconclusive) | Downgraded from `MODERATE` (two sublines in one `n=2` dataset; orthogonal VST `NALM6 padj = 0.0916`; same-dataset `CD19`/`CD22` RNA down penalty `-0.08`); `NOT_IN_PHASE14_RISK_TABLE`; `MISSING_FROM_LOCAL_SAFETY_PANEL`; GR agonism, not direct `CD33` binding |

*(Score arithmetic: Panobinostat = `0.25 + 0.12 - 0.015 = 0.3550`; Dexamethasone `CD33` = `0.14 + 0.12 - 0.06 - 0.08 = 0.1200`.)*

---

## 12. Adverse and Collateral-Risk Analysis

Eleven direct cohort drug-antigen pairs were quarantined in [phase29_adverse_and_unresolved_watchlist.csv](../reports/phase29/phase29_adverse_and_unresolved_watchlist.csv) ([fig6_safety_and_collateral_risk_matrix.png](../reports/phase29/figures/fig6_safety_and_collateral_risk_matrix.png)):
- **`Malt1-Mi2` (`5` rows, `UNRESOLVED_CHEMBL_ID`):** Fuzzy match to `CHEMBL4568735` rejected; Phase 14 collateral RNA risk `1.00` (`UNACCEPTABLE_COLLATERAL_LOSS`: `CD22`, `MS4A1`, `CD79A`, `CD72` down in `GSE221273`).
- **`Dexamethasone -> CD19` (`LOW`, `MIXED_LINE_DISCORDANT_RNA`):** `NALM6` `RNA_UP` (`+0.4818`) vs `REH-GCR` `RNA_DOWN` (`-2.4254`) in `GSE214319` (`n=2 vs 2`).
- **`Dexamethasone -> CD22` (`LOW`, `ADVERSE_SIGNAL_RNA_DOWN`):** `NALM6` (`-1.2577`) and `REH-GCR` (`-2.4940`) downregulated.
- **`Panobinostat -> CD33` (`LOW`, `ADVERSE_SIGNAL_RNA_DOWN`):** `SEM` downregulated (`-0.6273`, paired `padj = 0.0127`, Welch `padj = 0.1760`).
- **Checkpoint-induction caution (`CD276`):** `Decitabine`, `5-Azacytidine`, and `Vorinostat` (`LOW`, `CHECKPOINT_UP_CAUTION_RNA_ONLY`, direction-only legacy source; `CD276` also exhibits `33/51` non-lymphoid `GTEx v8` tissues `>= 10 TPM`).
- **Normal-tissue panel limits:** `GTEx v8` flags ubiquitous expression for `PRDX1`, `CD81`, `NUDT21`, `SRSF3`, `SPPL3`, `CD276`, and `ZNF143`; `CD33` and `CD38` are absent from the local 20–22-gene safety panel.

---

## 13. Discussion

The key scientific takeaway is discipline rather than hype. Executing `google/cellgemma-e4b` Stage 1 technically on Kaggle demonstrated engineering feasibility on free hardware (`10.42 GiB` peak VRAM), yet rigorous QC and decoder auditing (`0/13` B-ALL match, `11/17` truncations, `CD19` `0/17` outside `top_k=1000`, `2` self-contradictions) confirmed that those emissions cannot be used to score B-ALL hypotheses. Independently, `Panobinostat` in `GSE78234` yields the strongest remaining RNA-only signals (`MS4A1` surviving both paired and Welch FDR in `KOPN-8`; `CD22` surviving paired FDR `0.0300` but **not** Welch FDR `0.1760`), neither replicating in `REH` or `SEM`. Tightening Phase 29's replication and same-dataset collateral gates cleanly prevented `Dexamethasone -> CD33` from being over-promoted from `LOW` to `MODERATE`. No clinical or therapeutic recommendation can be drawn from these computational results.

---

## 14. Proposed Wet-Lab Validation (NOT Yet Performed)

Building on [reports/phase20/phase20_experimental_validation_blueprint.md](../reports/phase20/phase20_experimental_validation_blueprint.md), prospective validation **would** require (none executed here):
1. Dose- and time-course titrations of `Panobinostat` (and comparator vehicle/untreated controls; plus genetic `ZNF217`/`IKZF1` controls where appropriate) across `KOPN-8`, `NALM6`, `REH`, and `SEM` with `n >= 3` independent biological replicates.
2. **Paired post-treatment RNA (RT-qPCR / RNA-seq) AND surface-protein flow cytometry** (MFI and `%`-positive cells) for `CD19`, `CD22`, `MS4A1`, `CD33`, and `CD276` to directly test RNA-to-surface concordance and secondary-antigen escape.
3. Viability and apoptosis assays (distinguishing specific antigen upregulation from drug cytotoxicity).
4. Functional antigen-dependent CAR-T co-culture cytolysis assays against treated vs vehicle B-ALL blasts.
5. Confirmation in primary relapsed CD19-low/negative B-ALL samples and normal hematopoietic controls.

---

## 15. Limitations

Full itemized list in [LIMITATIONS.md](../LIMITATIONS.md): `0/13` B-ALL decoders; `cellgemma_weight = 0.0`; `11/17` truncated and `6/17` zero-DOWN Phase 28 outputs; `113` dropped tokens; `0` post-treatment surface-protein assays; `0` CAR-T killing assays; `Panobinostat -> CD22` Welch FDR `0.1760` and single-line `KOPN-8` restriction; `GSE214319` `n=2 vs 2` dispersion fragility (`REH-WT` Jaccard `0.0041`) and orthogonal VST discordance; `E-MTAB-13204` `n=1` pooled lane; `Malt1-Mi2` unresolved ChEMBL ID; `14/28` Stage C targets without ChEMBL targets; missing `CD33`/`CD38` local safety panel and `Dexamethasone` Phase 14 risk entry; empty `GSE190841_cd19_apa_events.csv`; unprocessed `GSE302493` raw archive; external `Downloads` ZIP portability gap; and Phase 11 absence.

---

## 16. Reproducibility and Data Availability

All code, tests, registries, reports, 18 authoritative Phase 27–29 figures, and SHA-256 manifests are tracked in Git (`68b8609441917a87f35a4b432dcf8568217f80ca`, linear history). Live-hashed submission index: [reports/phase30/phase30_submission_manifest.json](../reports/phase30/phase30_submission_manifest.json). Exact commands, dependency notes (`pydeseq2>=0.7.0,<1.0.0`; optional `torch`), and the `31/40` tracked vs `8/40` gitignored vs `1/40` external input breakdown are documented in [REPRODUCIBILITY.md](../REPRODUCIBILITY.md) and [docs/phase30_reproducibility_checklist.md](phase30_reproducibility_checklist.md). Raw datasets (`data/raw/`), `cropseq_nalm6.rds`, and model weights are excluded from Git and remain accessible under their public licenses (see [DATA_PROVENANCE.md](../DATA_PROVENANCE.md)).

---

## 17. Conclusion and Future Directions

This project delivers a rigorously audited, reproducible, INR 0 computational framework demonstrating how to combine multi-modal B-ALL transcriptomics, baseline surface/lysate proteomics, dynamic ChEMBL bioactivity data, safety atlases, and foundation-model perturbation telemetry without overstating biological conclusions. Future work should prioritize: (1) prospective wet-lab surface-protein and CAR-T cytolysis testing of `Panobinostat -> CD22/MS4A1` in `KOPN-8` and multi-line panels, (2) collecting or generating replicated B-ALL perturbation cohorts sufficient to train and hold-out validate a genuinely B-ALL-matched `ExpressionDecoder`, (3) expanding local safety/collateral-risk matrices to cover `CD33`, `CD38`, and `Dexamethasone`, and (4) publishing the `29.5 KB` `phase27_kaggle_cellgemma_outputs.zip` alongside a permanent release tag for turnkey fresh-clone reproduction.
