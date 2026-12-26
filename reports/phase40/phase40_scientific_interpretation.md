# Phase 40 — Scientific Interpretation & Epistemic Boundaries

This document states cautiously and unambiguously what `antigenControlMap` actually demonstrates, what it does **not** demonstrate, and what evidence is still required before making biological or translational claims.

---

## 1. What the System Actually Predicts and Prioritizes
`antigenControlMap` integrates public B-ALL perturbation RNA datasets, baseline surface/lysate proteomics, ChEMBL primary-target bioactivity, normal-tissue expression atlases (`GTEx v8`, `HPA`), DepMap copy-number context, and QC-flagged CellGemma technical outputs to **rank testable *in vitro* drug-target-antigen hypotheses** (`296` total: `285` queue + `11` quarantined watchlist). It does **not** predict patient response, clinical efficacy, or confirmed protein restoration.

## 2. How Confidence Tiers Are Calculated
Frozen Phase 29 scores are capped at `0.70` (reserving higher confidence for validated post-treatment surface-protein and functional data) and adjusted by:
- Direct B-ALL RNA perturbation evidence and independent replication count
- Small-`n` / dispersion / paired-vs-Welch sensitivity penalties (e.g., `Dexamethasone -> CD33` downgraded from `MODERATE` to `LOW = 0.120` because two sublines came from a single `n=2 vs 2` dataset with same-dataset `CD19`/`CD22` downregulation)
- ChEMBL biochemical potency against the drug's primary target (e.g., HDAC inhibition — NOT direct binding to `CD22` or `MS4A1`)
- Safety/collateral-risk and unresolved-identifier penalties (e.g., `Malt1-Mi2` quarantined on the `11`-row watchlist)
- CellGemma component strictly **`0.0`**

Resulting immutable distribution: **`HIGH = 0`**, **`MODERATE = 2`**, **`LOW = 224`**, **`INSUFFICIENT_EVIDENCE = 70`**.

## 3. Why RNA Expression Does Not Prove Surface-Antigen Restoration
Transcription is necessary but **not sufficient** for CAR-accessible cell-surface antigen density. Post-transcriptional regulation, exon skipping/splicing, ER retention, impaired N-glycosylation (`SPPL3`), shedding, or membrane trafficking can decouple mRNA from surface epitopes — directly illustrated in this project's `MENDELEY_X6KKJP7XYV` dataset (surface `CD19` collapse despite flat RNA) and `GSE302493` (`CD44` epitopes showing opposite within-cell RNA–AbSeq correlations: `-0.0797` vs `+0.4436`).

## 4. Why Baseline Protein Evidence Differs From Post-Treatment Protein Evidence
- **`PXD016800` surfaceome** and **`GSE302493` AbSeq** measure **unperturbed baseline** cells (no `Panobinostat` treatment; `PDLTC-CR` is `n=1` human donor across 2 mice).
- **`CCLE_PROTEOMICS_2020`** measures **whole-cell lysate total protein**, which includes intracellular/ER pools invisible to CAR-T cells.
- **Post-treatment surface-protein restoration** (`Panobinostat`-treated live singlets, calibrated `MESF` / `% positive`) remains **`NOT_EXPERIMENTALLY_MEASURED`**.

## 5. Why CellGemma Technical Emissions Have Zero Ranking Weight
`0/13` official `google/cellgemma-e4b` `ExpressionDecoder` checkpoints match human B-ALL (`jurkat` is T-ALL; `tahoe` is solid-tumor). Although Stage 1 executed technically on Kaggle (`17/17` `NALM6_noNK` prompts), Phase 28 QC flagged all `17/17` outputs as `PASS_WITH_QC_FLAGS` (`11/17` potentially truncated, `6/17` early-stopped with `0` DOWN tokens, `113` dropped signed tokens, `CD19 = 0/17`). Therefore `cellgemma_weight = 0.0` is scientifically mandatory.

## 6. Why `Panobinostat -> CD22` and `Panobinostat -> MS4A1` Remain `MODERATE`
- Both score **`0.355`** based on `GSE78234` **`KOPN-8` only** (`n=4` pairs, `5 nM / 24 h`). Neither replicated significantly in `REH` or `SEM` (and `SEM` showed a `CD33` RNA drop, `-0.6273`, paired BH `padj = 0.0127`).
- `Panobinostat -> CD22` is significant under paired BH (`0.0300`) **yet fails unpaired Welch BH FDR (`0.1760`)**.
- `Panobinostat -> MS4A1` (`+2.7958` RMA `log2FC`, paired `0.0073`, Welch `0.0247`) starts from baseline `PXD016800` surface `ND (0/3)` across `KOPN-8`/`REH`/`SEM`.
- Neither hypothesis has post-treatment surface-flow or functional CAR-T validation.

## 7. Why No `HIGH`-Confidence Candidates Exist
Assigning `HIGH` confidence without post-treatment live-gated surface-protein confirmation across independent biological replicates/models and functional CAR-T sensitization would overstate computational RNA correlations. `HIGH = 0` is an intentional scientific safeguard, not a pipeline failure.

## 8. Experimental Evidence Still Required
To move beyond `MODERATE` computational hypotheses, execute the pre-registered Phase 36 protocol (`reports/phase36/`):
1. Stage 0 authentication (STR, mycoplasma, antibody titration incl. `FMC63`, `AB-POS`/`KO-NEG`, `>= 2` drug-stable RT-qPCR reference genes).
2. Stage 1 viability/dose-finding (`Panobinostat` `0.5–25 nM` × `6–48 h`, `n = 3` bio reps, locking `>= 70%` live doses).
3. Stage 2 powered paired validation (`n >= 3` min; `n >= 4` paired recommended) measuring **separate** RNA, calibrated surface flow (`MESF`, `gMFI`, `%+`, `FSC-A` normalization), viability/apoptosis, `H3K27ac` PD control, and `+24/+48 h` washout persistence.
4. Conditional Stage 3 functional CAR-T cytotoxicity (`>= 2` healthy T-cell donors, donor-matched `UTD`, `KO-NEG` specificity control, E:T series `0.25:1–2:1`), plus downstream testing in antigen-low/relapsed primary patient blasts under ethics/IRB approval.
