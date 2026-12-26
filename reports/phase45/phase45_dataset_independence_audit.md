# Phase 45 — Dataset Independence & Evidence Correlation Audit

**Objective:** Determine whether apparently multi-layered evidence actually derives from independent experiments, cell lines, biological replicates, publications, patient cohorts, and measurement technologies—and flag duplicated or correlated sources that could inflate confidence.

---

## 1. Master Independence Matrix (Primary Phase 29 + Phase 35 Inputs)

| Source / Dataset ID | Publication / Origin | Modality | Cell Models / Cohort | True Independent `n` for Drug-Antigen Claims | Independent of Other Rows? |
| --- | --- | --- | --- | --- | --- |
| **`GSE78234`** | `PMID: 28690313` (`Leukemia`, 2018) | Affymetrix `GPL570` microarray (RMA `log2`) | `KOPN-8`, `REH`, `SEM` (B-ALL) + `Jurkat` (T-ALL) | **`1` study, `n=4` paired reps/line, `1` drug (`Panobinostat`)** | **Yes** as a drug study; shares cell lines (`KOPN-8`, `REH`, `SEM`) with `GSE272398`/`PXD016800` |
| **`GSE214319` (`PyDESeq2` raw)** | `PMID: 37217509` (`Nat Commun`, 2023) | Bulk RNA-seq (`GPL24676`, raw counts) | `NALM6`, `REH-WT`, `REH-GCR` (`NR3C1` OE) | **`1` study, `n=2` reps/arm/line, `1` drug (`Dexamethasone`)** | **Primary** for `GSE214319` |
| **`GSE214319` (`VST`)** | **Same `PRJNA884735` samples as above** | Bulk RNA-seq (`DESeq2` VST) | Same `12` cell-line samples | **`0` additional independent samples** | **NO — CORRELATED RE-PROCESSING** (correctly marked `is_primary_for_dataset=False`) |
| **`GSE272398`** | `PMID: 40093906` (`Theranostics`, 2025) | Bulk RNA-seq (`RSEM` + `DESeq2`) | `KOPN-8` (`sgZNF217` KO, `2` sgRNAs) | **`1` study, `n=2` reps/sgRNA, `1` gene KO** | **Yes** as study; shares `KOPN-8` cell line & WT-baseline context |
| **`GSE212591` / `GSE221273` / `GSE34880`** | Legacy Phase 7–14 reused summaries | `RNA_DIRECTION_ONLY_REUSED` | Direction-only (`n=0` in Phase 29 table) | **`0` quantitative replicate stats stored in Phase 29** | Partially audited; legacy `Phase19_reused_BALL_panel` labels only |
| **`E-MTAB-13204` (`syn53165493`)** | NALM6 CROP-seq (`noNK` subset) | 10x scRNA-seq | `NALM6` only (`17` genetic targets) | **`1` cell line, `0` drug perturbations** | **Single upstream parent** for Stage C pathways -> `266` ChEMBL indirect rows -> Phase 27/28 CellGemma emissions |
| **`GSE153697`** | Pre/post-CAR-T B-ALL | scRNA-seq | **`1` patient only** | **`n=1` patient cohort** | Independent context only; NOT multi-patient validation |
| **`GSE176418`** | CAR-T-exposed NALM6 | SMART-seq2 scRNA | `NALM6` only | **`1` cell line** | Shares `NALM6` line with `E-MTAB-13204` & `GSE214319` |
| **`GSE225754_GSE225755`** | Pooled `shIKZF1` RNA/ATAC | Bulk RNA + ATAC | B-ALL genetic knockdown | Genetic only; `0` drug tests | Independent perturbation modality |
| **`PXD016800`** | Baseline biotin-surfaceome | LC-MS proteomics | `BEL-1`, `BV-173`, `KOPN-8`, `REH`, `RS4;11`, `SEM`, `SUP-B15`, `TOM-1`, `Normal_B_cell` | **`0` post-treatment perturbations** | Baseline protein only; shares cell lines |
| **`MENDELEY_X6KKJP7XYV`** | Baseline primary-sample AbSeq | BD Rhapsody CITE-seq/AbSeq | Primary B-ALL + healthy bridge | **`0` post-treatment perturbations** | Baseline protein only |
| **`CCLE_PROTEOMICS_2020`** | Baseline total lysate | Mass spec total lysate | `REH`, `NALM6`, `SEM` | **`0` surface or post-treatment rows** | Baseline non-surface only |
| **ChEMBL (`272` rows)** | Public biochemical DB | Biochemical `pChEMBL`/MoA | Cell-free / heterogeneous human assays | **`0` B-ALL perturbation tests** | **Shared across all 5 antigen rows per cohort drug** |
| **CellGemma (`86` rows)** | `google/cellgemma-e4b` Stage 1 on `E-MTAB-13204` | Technical LLM token emissions | `NALM6 noNK` `17` prompts | **`0` biological observations (`weight = 0.0`)** | **100% derived from `E-MTAB-13204` prompts** |
| **GTEx v8 / HPA / DepMap 24Q4** | Public baseline tissue/CN atlases | Bulk RNA / IHC / somatic CN | Healthy tissues / `33` B-ALL lines | **`0` drug-perturbation tests** | Baseline safety/CN context only |

---

## 2. Six Concrete Non-Independence & Duplication Risks

1. **Single-Study Drug Support (`1` paper per leading drug):**
   - `Panobinostat -> CD22` and `Panobinostat -> MS4A1` rely on **ONE single publication (`GSE78234`, `PMID: 28690313`)**, **ONE microarray chip platform (`GPL570`)**, **ONE dose (`5 nM`)**, **ONE exposure time (`24 h`)**, and **ONE responsive cell line (`KOPN-8`)**. Zero independent B-ALL Panobinostat replication datasets exist in this repository.
   - `Dexamethasone -> CD33` relies on **ONE single publication (`GSE214319`, `PMID: 37217509`)** and **`n = 2` replicates per arm**. `NALM6` and `REH-GCR` are two cell lines inside the **same experiment/batch/publication**, not independent replication (`Phase 29` properly flags this).

2. **Re-processed `GSE214319` Dual-Table Correlation (Mitigated in Scoring, Still Present in `phase29_rna_evidence.csv`):**
   - Both `rnaseq_gpl24676_ncbi_raw_counts_pydeseq2` (`15` rows) and `rnaseq_gpl24676_deseq2_vst` (`15` rows) come from the **exact same `12` GSM RNA-seq libraries (`GSM6604079`–`GSM6604099`)**. Scoring correctly excludes VST via `is_primary_for_dataset == False`, **but** casual readers seeing `30` `GSE214319` rows or `232` total RNA rows should not interpret them as two independent studies.

3. **Immortalized Cell-Line Reuse Over-Concentration (`KOPN-8`, `NALM6`, `REH`, `SEM`):**
   - `KOPN-8` drives `GSE78234` positive hits, `GSE272398` KO evidence, and `PXD016800` baseline surfaceome.
   - `NALM6` drives `E-MTAB-13204`, `GSE176418`, `GSE214319`, `CCLE`, and all `17` CellGemma prompts.
   - **Zero primary patient drug-perturbation datasets** exist in the repository (`GSE153697` is `n = 1` patient, untreated vs post-CAR-T relapse, **not** Panobinostat/Dexamethasone treated).

4. **Downstream Fan-Out From One Upstream Genetic Screen (`E-MTAB-13204`):**
   - The `266` indirect ChEMBL hypotheses (`263` unique ChEMBL IDs) + `86` CellGemma technical emission rows + `17` Phase 28 QC rows **all trace back to one single `NALM6 noNK` CROP-seq file (`syn53165493`)**. None of those counts adds independent cohort replication.

5. **Duplicate ChEMBL Compounds Across Indirect Hypotheses (`2` IDs, `3` Extra Rows) & Shared Drug Bonus:**
   - `CHEMBL3752910` appears twice (`SRSF3 -> CD19`, `ZC3H11A -> CD19`).
   - `CHEMBL5653589` appears three times (`NUDT21 -> CD19`, `SRSF3 -> CD19`, `ZC3H11A -> CD19`).
   - Across the `30` direct hypotheses, each cohort drug's single `best_pchembl` row is **reused 5 times** (once per core antigen).
   - Across the `266` indirect rows, `182` (`68.4%`) collapse onto `CD19` (`165` via hardcoded fallback rather than direct `CD19` targeting).

6. **Cross-Probe Correlation Inside `GSE78234`:**
   - The `4` `CD22` probesets and `4` `MS4A1` probesets hybridize to the **same `32` RNA extracts**; concordant significance across `4/4` probesets guards against single-probe design failure, **NOT** against biological batch effects or cell-line artifacts.

---

## 3. Effective Independent Evidence Summary (De-Duplicated)

| Claim Type | Apparent Row Count | Effective Independent Perturbation Cohorts |
| --- | ---: | ---: |
| Quantitative `Panobinostat` B-ALL drug RNA | `20` rows (`phase29_rna_evidence.csv`) | **`1`** (`GSE78234`; **`1`** responsive line: `KOPN-8`) |
| Quantitative `Dexamethasone` B-ALL drug RNA | `30` rows (`15` DESeq2 + `15` VST) | **`1`** (`GSE214319`; `n=2 vs 2` exploratory) |
| Post-treatment drug surface-protein restoration | `171` protein rows | **`0`** (all baseline/lysate/unprocessed) |
| Functional drug + CAR-T sensitization | `296` hypotheses | **`0`** |
| Multi-patient drug-restoration cohorts | `10` RNA dataset IDs | **`0`** |
