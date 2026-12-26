# Phase 44 — Candidate Investigation & Evidence Demonstration

**Scope:** Verbatim read-only demonstration of the three leading computational hypotheses from `reports/phase29/phase29_candidate_prioritization.csv` (`base_commit = 4037c8a016ad0cb0c7dd8f8d7c57045ccf75bda7`). Zero scores were modified or reinterpreted.

---

## Side-by-Side Comparison

| Field | `DIRECT::PANOBINOSTAT::CD22` | `DIRECT::PANOBINOSTAT::MS4A1` | `DIRECT::DEXAMETHASONE::CD33` |
| --- | --- | --- | --- |
| **Queue `priority_rank`** | `1` | `2` | `3` |
| **Hypothesis path type** | `DIRECT_DRUG_TO_ANTIGEN_RNA` | `DIRECT_DRUG_TO_ANTIGEN_RNA` | `DIRECT_DRUG_TO_ANTIGEN_RNA` |
| **Compound / ChEMBL ID** | `Panobinostat` (`CHEMBL483254`, Phase `4`) | `Panobinostat` (`CHEMBL483254`, Phase `4`) | `Dexamethasone` (`CHEMBL384467`, Phase `4`) |
| **Target antigen** | `CD22` | `MS4A1` (`CD20`) | `CD33` |
| **Confidence tier** | **`MODERATE`** | **`MODERATE`** | **`LOW`** |
| **Conservative score (ceiling `0.70`)** | **`0.355`** | **`0.355`** | **`0.120`** |
| **Score components** | `+0.25` RNA `+ 0.12` ChEMBL `- 0.015` collateral | `+0.25` RNA `+ 0.12` ChEMBL `- 0.015` collateral | `+0.14` RNA `+ 0.12` ChEMBL `- 0.08` same-ds down `- 0.06` small-n |
| **`cellgemma_weight` / `cellgemma_component`** | `0.0` / `0.0` | `0.0` / `0.0` | `0.0` / `0.0` |
| **B-ALL decoder matched** | `False` (`0/13`) | `False` (`0/13`) | `False` (`0/13`) |
| **Post-treatment surface protein** | **`NOT_EXPERIMENTALLY_MEASURED`** | **`NOT_EXPERIMENTALLY_MEASURED`** | **`NOT_EXPERIMENTALLY_MEASURED`** |
| **CAR-T / clinical efficacy claimed** | `False` / `False` | `False` / `False` | `False` / `False` |

---

## 1. `DIRECT::PANOBINOSTAT::CD22` (Rank `1`, `MODERATE`, Score `0.355`)

### Supporting Evidence
- **RNA expression (`GSE78234`, `microarray_gpl570_rma_log2`, `n=4 vs 4`):** `KOPN-8` shows statistically supported upregulation (`delta_rma_log2 = +0.736064`, paired BH `adjusted_p_value = 0.029995`, label `RNA_UP`).
- **ChEMBL drug-target evidence (`reports/phase29/phase29_chembl_drug_target_evidence.csv`):** Resolved small molecule `CHEMBL483254` (InChIKey `FPOHNWQLNRZRFC-ZHACJKMWSA-N`, PubChem CID `6918837`, `max_phase = 4.0`, `ro5_violations = 0.0`), `25` human `pChEMBL` records, `best_pchembl = 10.0` (`Ki = 0.1 nM (pChEMBL=10.00, target=Histone deacetylase 3)`). `mechanisms_of_action = NOT_LISTED_IN_CHEMBL`.
- **CellGemma technical annotation (ZERO biological weight):** `UP=3/17;DN=0/17;from_trunc=3;OOC_0/13_weight=0` — emitted by `KLF16`, `RFXAP`, and `SPN`, all `POTENTIALLY_TRUNCATED_GATE2_512`; `CD22` `Source:` rank is `#3311` (outside official `top_k=1000`).

### Unpooled RNA Table (`GSE78234`, `microarray_gpl570_rma_log2`, `n=4 vs 4`)

| Cell Line | `delta_rma_log2` | Paired BH `adj_p` | Evidence Label | Context Note |
| --- | --- | --- | --- | --- |
| `KOPN-8` | `+0.736064` | `0.029995` | `RNA_UP` | Welch BH FDR = **`0.1760`** (not significant under Welch) |
| `REH` | `-0.031876` | `0.785309` | `RNA_NO_SIGNIFICANT_CHANGE` | B-ALL, no replication |
| `SEM` | `-0.098117` | `0.581996` | `RNA_NO_SIGNIFICANT_CHANGE` | B-ALL, no replication |
| `Jurkat` | `-0.241253` | `0.185355` | `RNA_NO_SIGNIFICANT_CHANGE` | Non-B-ALL T-ALL line (kept separate) |

### Protein Evidence Availability (`14` rows total — strictly tiered)
- **Baseline surface protein (`PXD016800`, `log2_lfq_surfaceome`, `9` rows):** Baseline detectable across tested lines (`KOPN-8 = 28.5102`, `REH = 30.0409`, `SEM = 29.7417`, `Normal_B_cell = 29.2297`; range `27.5884`–`30.0409`). **BASELINE ONLY.**
- **Baseline total lysate (`CCLE_PROTEOMICS_2020`, `3` rows, NOT surface):** `REH = 3.6940`, `NALM6 = 2.3232`, `SEM = 3.3387`. **NOT surface protein.**
- **Unprocessed metadata (`GSE302493`, `1` row):** `AVAILABLE_INCOMPLETE_RAW_ARCHIVE_ONLY`.
- **Post-treatment surface restoration (`1` row):** **`NOT_EXPERIMENTALLY_MEASURED`**.

### Collateral Risks, Safety & Limitations
- **Phase 29 safety context (`CD22`):** `MODERATE_NON_LYMPHOID_EXPRESSION` — GTEx v8 `10/51` non-lymphoid tissues `>= 10` TPM (max `Ovary = 201.146` TPM); HPA `11` non-lymphoid `>= 10` nTPM (`Tissue enhanced`); DepMap 24Q4 B-ALL median abs CN `2.0`, `0` deep deletions.
- **Collateral watch (`-0.015` penalty):** `collateral_risk_class = NOMINAL_DOWNREGULATION_WATCH` (`score = 0.1`); notably, `DIRECT::PANOBINOSTAT::CD33` is on the Quarantined Watchlist (rank `10`, `SEM` `delta_rma_log2 = -0.627325`, `padj = 0.012700`, `RNA_DOWN`).
- **Active uncertainty flags:** `FLAG_CELLGEMMA_OOC_0_OF_13`, `FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN`, `FLAG_PAIRED_ONLY_WELCH_FDR_0_176`, `FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED`, `FLAG_SINGLE_LINE_KOPN8_ONLY`.
- **Key limitations:** Single B-ALL cell line (`KOPN-8`); paired-only significance (`Welch BH = 0.176`); ChEMBL potency reflects HDAC inhibition rather than direct `CD22` binding; zero post-treatment surface-protein or CAR-T measurements; microarray (`GPL570`) rather than RNA-seq.

### Required Experimental Validation
- Execute Phase 36 prospective Panobinostat protocol in `KOPN-8` (primary hypothesis-test line) plus `NALM6`, `REH`, and `SEM` (specificity/generality): confirm **`G1`** (`H3K27ac` PD), **`G2`** (live fraction `>= 70%` and `FSC-A` normalization), **`G3A`** (`RT-qPCR` / integer-count `DESeq2` `q < 0.05`, `log2FC >= +0.585`), **`G3B`** (primary calibrated surface flow `MESF >= 1.5x` or `+20 pp`), **`G4`** (monitor `CD19`, `MS4A1`, `CD33` in `SEM`, `CD276`), **`G5`** (`>= 2` batches / cross-line replication), and conditionally **`G6`** (post-washout CAR-T vs `UTD` / `KO-NEG`).

---

## 2. `DIRECT::PANOBINOSTAT::MS4A1` (Rank `2`, `MODERATE`, Score `0.355`)

### Supporting Evidence
- **RNA expression (`GSE78234`, `microarray_gpl570_rma_log2`, `n=4 vs 4`):** `KOPN-8` shows strong upregulation (`delta_rma_log2 = +2.795820`, paired BH `adjusted_p_value = 0.007323`, Welch BH `0.0247`, label `RNA_UP`) — significant under **both** paired and Welch tests in `KOPN-8`.
- **ChEMBL drug-target evidence:** Same resolved compound `CHEMBL483254` (`max_phase = 4.0`, `best_pchembl = 10.0`, `Ki = 0.1 nM` at `Histone deacetylase 3`; `mechanisms_of_action = NOT_LISTED_IN_CHEMBL`). Not direct `MS4A1`/`CD20` binding.
- **CellGemma technical annotation (ZERO biological weight):** `UP=9/17;DN=0/17;from_trunc=9;OOC_0/13_weight=0` — emitted by `FADD`, `IFNGR2`, `JAK2`, `TMEM131L`, `KLF16`, `PRKCQ`, `SPN`, `SPPL3`, and `ZC3H11A`, all `POTENTIALLY_TRUNCATED_GATE2_512`; `MS4A1` `Source:` rank is `#9807` (outside official `top_k=1000`).

### Unpooled RNA Table (`GSE78234`, `microarray_gpl570_rma_log2`, `n=4 vs 4`)

| Cell Line | `delta_rma_log2` | Paired BH `adj_p` | Evidence Label | Context Note |
| --- | --- | --- | --- | --- |
| `KOPN-8` | `+2.795820` | `0.007323` | `RNA_UP` | Welch BH FDR = **`0.0247`** (consistent across both tests) |
| `REH` | `-0.056120` | `0.785309` | `RNA_NO_SIGNIFICANT_CHANGE` | B-ALL, no replication |
| `SEM` | `-0.078752` | `0.785309` | `RNA_NO_SIGNIFICANT_CHANGE` | B-ALL, no replication |
| `Jurkat` | `-0.152137` | `0.350279` | `RNA_NO_SIGNIFICANT_CHANGE` | Non-B-ALL T-ALL line (kept separate) |

### Protein Evidence Availability (`25` rows total — strictly tiered)
- **Baseline surface protein (`PXD016800`, `log2_lfq_surfaceome`, `9` rows):** Detected in `BEL-1` (`25.2115`), `BV-173` (`25.7605`), `Normal_B_cell` (`26.6675`), and `TOM-1` (`26.7607`), but **not detected (`NaN`)** in `KOPN-8`, `REH`, `RS4;11`, `SEM`, and `SUP-B15`. **BASELINE ONLY.**
- **Baseline surface protein (`MENDELEY_X6KKJP7XYV`, `abseq_mean_clr`, `12` rows):** Primary-sample/healthy-bridge baseline AbSeq measurements (e.g., `BM17492_healthy_bridge` `-0.4451` / `91.04%`, `-0.7720` / `97.31%`; `CHP105` `-1.6126` / `89.81%`; `CHP105R` `-2.0279` / `66.32%`). **BASELINE ONLY.**
- **Baseline total lysate (`CCLE_PROTEOMICS_2020`, `3` rows, NOT surface):** `NaN` in `REH`, `NALM6`, and `SEM`. **NOT surface protein.**
- **Post-treatment surface restoration (`1` row):** **`NOT_EXPERIMENTALLY_MEASURED`**.

### Collateral Risks, Safety & Limitations
- **Phase 29 safety context (`MS4A1`):** `RESTRICTED_NON_LYMPHOID_PROFILE` — GTEx v8 `1/51` non-lymphoid tissues `>= 10` TPM (max `Small_Intestine_Terminal_Ileum = 46.032` TPM); HPA `4` non-lymphoid `>= 10` nTPM (`Tissue enriched`); DepMap 24Q4 B-ALL median abs CN `2.0`, `0` deep deletions.
- **Collateral watch (`-0.015` penalty):** `NOMINAL_DOWNREGULATION_WATCH` (`score = 0.1`); same Panobinostat `SEM` `CD33` `RNA_DOWN` watchlist caution (rank `10`).
- **Active uncertainty flags:** `FLAG_CELLGEMMA_OOC_0_OF_13`, `FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN`, `FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED`, `FLAG_SINGLE_LINE_KOPN8_ONLY`.
- **Key limitations:** Single B-ALL line (`KOPN-8`); non-detection of baseline `MS4A1` in `PXD016800` `KOPN-8/REH/SEM` underscores why RNA upregulation cannot substitute for surface flow cytometry; HDAC inhibition is indirect; zero post-treatment surface-protein or CAR-T measurements.

### Required Experimental Validation
- Identical Phase 36 prospective Panobinostat Gate `G1`–`G6` design, paying special attention to the **`>= +20` percentage-point `% positive`** threshold in `G3B` for baseline antigen-low `MS4A1`, `AB-POS` / `KO-NEG` specificity controls, and `CD33` collateral monitoring in `SEM`.

---

## 3. `DIRECT::DEXAMETHASONE::CD33` (Rank `3`, `LOW`, Score `0.120`)

### Supporting Evidence
- **RNA expression (`GSE214319`, `rnaseq_gpl24676_ncbi_raw_counts_pydeseq2`, `n=2 vs 2`):** Both `NALM6` (`deseq2_log2fc = +1.844019`, `padj = 4.020262e-10`) and `REH-GCR` (`deseq2_log2fc = +2.186749`, `padj = 1.941631e-07`) show `RNA_UP`.
- **ChEMBL drug-target evidence:** Resolved small molecule `CHEMBL384467` (InChIKey `UREBDLICKHMUKA-CXSFZGCWSA-N`, PubChem CID `5743`, `max_phase = 4.0`, `ro5_violations = 0.0`), target `CHEMBL2034`, `mechanisms_of_action = AGONIST: Glucocorticoid receptor agonist`, `25` human `pChEMBL` records, `best_pchembl = 10.0` (`EC50 = 0.1 nM (pChEMBL=10.00, target=Glucocorticoid receptor)`). Not direct `CD33` binding.
- **CellGemma technical annotation (ZERO biological weight):** `0/17_NOT_EMITTED` (`CD33` `Source:` rank `#9321`, outside official `top_k=1000`).

### Unpooled RNA Table (`GSE214319`, `n=2 vs 2` — Raw-Count `PyDESeq2` vs Orthogonal VST)

| Cell Line | Modality | Effect Size | Unit | `adjusted_p_value` | Evidence Label |
| --- | --- | --- | --- | --- | --- |
| `NALM6` | `ncbi_raw_counts_pydeseq2` | `+1.844019` | `deseq2_log2fc` | `4.020262e-10` | `RNA_UP` |
| `REH` | `ncbi_raw_counts_pydeseq2` | `+0.005119` | `deseq2_log2fc` | `NaN` | `INSUFFICIENT_EVIDENCE` |
| `REH-GCR` | `ncbi_raw_counts_pydeseq2` | `+2.186749` | `deseq2_log2fc` | `1.941631e-07` | `RNA_UP` |
| `NALM6` | `deseq2_vst` | `+1.074643` | `delta_deseq2_vst` | `9.162640e-02` | `RNA_NO_SIGNIFICANT_CHANGE` |
| `REH` | `deseq2_vst` | `+0.052064` | `delta_deseq2_vst` | `8.216045e-01` | `RNA_NO_SIGNIFICANT_CHANGE` |
| `REH-GCR` | `deseq2_vst` | `+0.947331` | `delta_deseq2_vst` | `2.352545e-02` | `INSUFFICIENT_EVIDENCE` |

### Protein Evidence Availability (`13` rows total — strictly tiered)
- **Baseline surface protein (`PXD016800`, `log2_lfq_surfaceome`, `9` rows):** Detected in `KOPN-8` (`26.2215`), `TOM-1` (`25.8779`), `REH` (`23.7613`), `SEM` (`23.4878`), `SUP-B15` (`22.6073`), `Normal_B_cell` (`22.2211`); `NaN` in `RS4;11`. **BASELINE ONLY.**
- **Baseline total lysate (`CCLE_PROTEOMICS_2020`, `3` rows, NOT surface):** `SEM = 0.3232`; `REH` and `NALM6` `NaN`. **NOT surface protein.**
- **Post-treatment surface restoration (`1` row):** **`NOT_EXPERIMENTALLY_MEASURED`**.

### Collateral Risks, Safety & Limitations
- **Why downgraded to `LOW` (`0.120`):**
  1. **Small-sample dispersion penalty (`-0.06`):** Only `n=2 vs 2` biological replicates per cell line; `NALM6` and `REH-GCR` are two sublines from one dataset, **not** independent replication. (Phase 39 confirms standard `n >= 3` Phase 38 `PyDESeq2` validation rejects all 3 cell lines.)
  2. **Same-dataset `CD19`/`CD22` downregulation penalty (`-0.08`):** `same_dataset_cd19_or_cd22_down_detail = GSE214319:NALM6:CD22_RNA_DOWN;GSE214319:REH-GCR:CD19_RNA_DOWN;GSE214319:REH-GCR:CD22_RNA_DOWN` (raw-count `DESeq2`: `NALM6 CD22 = -1.257702`, `padj = 6.20e-15`; `REH-GCR CD22 = -2.493966`, `padj = 1.77e-181`; `REH-GCR CD19 = -2.425406`, `padj = 7.83e-125`). Both `DIRECT::DEXAMETHASONE::CD19` (watchlist rank `6`) and `DIRECT::DEXAMETHASONE::CD22` (watchlist rank `11`) are quarantined.
  3. **Phase 29 safety gap:** `antigen_safety_tier = MISSING_FROM_LOCAL_SAFETY_PANEL`; `collateral_risk_class = NOT_IN_PHASE14_RISK_TABLE`.
- **Read-only Phase 35 supplemental safety context for `CD33` (does NOT alter score `0.120`):**
  - **GTEx v8 (`51` non-lymphoid evaluated):** `34/51` tissues `>= 1` TPM; `1/51` `>= 10` TPM (`Lung = 12.390`; `Adipose_Subcutaneous = 6.603`; `Adipose_Visceral_Omentum = 6.422`; `Whole_Blood = 20.319` TPM).
  - **HPA JSON (fetched `2026-12-25`):** `Tissue enhanced`, Blood `Group enriched`, IHC reliability `Enhanced` (`Plasma membrane;Cytosol`); myeloid expression including `myeloid DC = 213.7 nTPM`, `classical monocyte = 166.7 nTPM`, `intermediate monocyte = 122.1 nTPM`, `non-classical monocyte = 58.0 nTPM`, `bone marrow = 30.6 nTPM`, `lymphoid tissue = 22.6 nTPM` (on-target/off-tumor myeloid toxicity consideration; clinical toxicity NOT proven here).
  - **DepMap 24Q4 CN (`33` B-ALL lines):** Median abs CN `2.0` (`min = 2.0`, `max = 3.0`), `0` deep deletions, `0` het losses, `4` gains, `0` damaging mutations.
- **Active uncertainty flags:** `FLAG_CELLGEMMA_OOC_0_OF_13`, `FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN`, `FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED`, `FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN`, `FLAG_SINGLE_DATASET_N2_SUBLINES_NOT_INDEPENDENT`, `FLAG_SMALL_N_DISPERSION_SENSITIVE`, `MISSING_FROM_LOCAL_SAFETY_PANEL`, `NOT_IN_PHASE14_RISK_TABLE`.

### Required Experimental Validation
- **Lower priority than Panobinostat** because of `CD19`/`CD22` collateral downregulation in the same dataset and myeloid `CD33` expression. If pursued separately, require **at least `n >= 3` (`n = 4` recommended) biological replicates** in `NALM6`, `REH-GCR`, and `REH-WT`, raw-count `DESeq2` confirmation, calibrated `CD33` surface flow cytometry paired with simultaneous `CD19` and `CD22` collateral loss quantification (`G4`), viability/apoptosis control (`G2`, critical for glucocorticoids), and explicit myeloid safety framing before any CAR-T follow-up.
