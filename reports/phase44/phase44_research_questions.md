# Phase 44 — Open Scientific Research Questions

The completed computational phases (`0`–`44`) establish a rigorously audited, zero-overclaim prioritization framework—and simultaneously isolate the exact scientific uncertainties that **cannot** be resolved computationally with currently available public data.

---

## 1. Surface-Protein Translation & Trafficking (Highest Priority)
1. **Does Panobinostat-induced `CD22` or `MS4A1` RNA upregulation in `KOPN-8` translate into CAR-accessible cell-surface protein?**
   - Current status: `NOT_EXPERIMENTALLY_MEASURED`. `MENDELEY_X6KKJP7XYV` and `PXD016800` demonstrate baseline-only data (including non-detection of `MS4A1` in `PXD016800` `KOPN-8/REH/SEM`), so post-transcriptional or trafficking bottlenecks remain untested.
2. **Are `CD22` increases in `KOPN-8` robust to alternative statistical assumptions and independent replication?**
   - In `GSE78234` (`n=4 vs 4`), `KOPN-8 CD22` passes paired BH (`0.029995`) but **not** Welch BH (`0.1760`).

## 2. Subtype Restriction vs Generalizability Across B-ALL
3. **Why are `Panobinostat -> CD22` and `Panobinostat -> MS4A1` significant only in `KOPN-8` and null in `REH` and `SEM`?**
   - `KOPN-8` carries `MLL` rearrangement (`t(11;19)`). Is responsiveness restricted to a specific epigenetic/cytogenetic subtype, chromatin accessibility state, dose, or exposure window—or does it extend to other B-ALL lines and primary relapsed blasts?
4. **How do Panobinostat and Dexamethasone behave in antigen-loss / CAR-T-resistant isogenic models versus antigen-positive baseline cell lines?**
   - Existing perturbation cohorts (`GSE78234`, `GSE214319`) do not directly test CAR-T-escape clones that have lost surface `CD19` or `CD22`.

## 3. Collateral Escape, Checkpoint Induction & Normal-Tissue Safety
5. **Does Panobinostat induce clinically meaningful loss of `CD33` (seen as `RNA_DOWN` in `SEM`, `delta_rma_log2 = -0.6273`, `padj = 0.0127`) or unwanted changes in `CD19`/`CD276` at the cell surface?**
6. **Does Dexamethasone's `CD33` RNA increase (`GSE214319`, `n=2 vs 2`) persist with `n >= 3`–`4` replicates, and does simultaneous `CD19`/`CD22` downregulation rule it out as a CAR-T restoration strategy?**
   - In addition, Phase 35 HPA/GTEx data highlight substantial normal myeloid `CD33` expression (`myeloid DC = 213.7 nTPM`, `classical monocyte = 166.7 nTPM`), requiring careful therapeutic-window analysis.

## 4. Functional CAR-T Recognition & Persistence
7. **After drug washout, is any surface-antigen gain durable enough and sufficiently dense (in `MESF` and `%+`) to increase antigen-specific CAR-T cytotoxicity relative to untransduced T cells (`UTD`) and `KO-NEG` specificity controls?**
8. **Does prior HDAC-inhibitor or glucocorticoid exposure impair T-cell fitness or alter target-cell apoptosis sensitivity in ways that confound apparent lysis?**

## 5. Foundation Model Context Gap (CellGemma)
9. **When (and if) a verified B-ALL-specific official `ExpressionDecoder` becomes available, does CellGemma Stage 1 + Stage 2 predict experimentally measured perturbation effects above global-mean baselines?**
   - Until then (`0/13` B-ALL-matched decoders; `CD22` `#3311`, `CD33` `#9321`, `MS4A1` `#9807` all outside `top_k=1000`), CellGemma remains strictly non-contributing (`cellgemma_weight = 0.0`).
