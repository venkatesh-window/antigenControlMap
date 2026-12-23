# Phase 16 Audit: B-ALL Perturbation Dataset `GSE272398` and CellGemma Compatibility

- **Audit Date:** `2026-12-20`
- **Repository:** `antigenControlMap` (`HEAD: 90e655b`)
- **Primary Target Audited:** `GSE272398` (`PRJNA1136576`, `PMID: 40093906`)
- **Comparator Datasets:** `GSE176418`, `GSE196142`, `GSE228298` (`GSE228296` RNA-seq + `GSE228237` ATAC-seq)
- **Model Reference:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`
- **Scope:** Metadata and small processed-table inspection only (`< 3.1 MB` inspected in memory; zero multi-GB raw FASTQ/TAR downloads, zero GPU inference, zero changes to code/registry/gates).

## Executive Verdict

- **Can `GSE272398` train a dataset-specific CellGemma `ExpressionDecoder`?** **NO.** It contains only **1 genetic perturbation target (`ZNF217`)** across 2 sgRNAs (`n = 2` replicates each) plus **1 control group** (`sgScramble`, `n = 2` replicates) in **1 bulk cell line (`KOPN-8`)** — **6 bulk RNA-seq samples total**, far below the multi-perturbation scale required to learn `mean_delta_global.json` and a calibrated `ExpressionDecoder` MLP.
- **Can `GSE272398` serve as a B-ALL biological comparator / perturbation check (non-decoder role)?** **YES, with strict limitations:** it provides clean, processed human B-ALL (`KOPN-8`, `t(11;19)(q23;p13)`) bulk RNA-seq counts and DESeq2 tables with abundant `CD19` expression. However, `ZNF217` knockout is **not** a CAR-T antigen-restoration perturbation (`CD19` RNA is unchanged, while `MS4A1`/`CD20` RNA drops sharply in both sgRNAs).
- **Does any existing CellGemma decoder match B-ALL?** **NO (`0 / 13` decoders).** None of the existing decoders are labeled or treated as B-ALL-compatible.

---

## 1. `GSE272398` Experimental Design & Sample Inventory

- **GEO Title:** *RNA-seq of wild-type and ZNF217-knockout KOPN-8 cells*
- **Publication:** Qin X, Zhou K, Dong L, Yang L, Li W. *CRISPR screening reveals ZNF217 as a vulnerability in high-risk B-cell acute lymphoblastic leukemia.* `Theranostics` (2025), `PMID: 40093906`
- **GEO Status:** Submitted `Jul 16 2024`, Public `Feb 16 2025`, Last updated `Mar 21 2025`
- **Organism / Platform:** *Homo sapiens* (`taxid: 9606`), `GPL24676` (`Illumina NovaSeq 6000`)
- **BioProject:** `PRJNA1136576`
- **Assay Type:** **Bulk poly(A)+ mRNA-seq** (NOT single-cell RNA-seq; paired-end libraries prepared by Novogene)
- **Cell Context:** Single-cloned `KOPN-8` Cas9+ B-cell precursor ALL cell line (`t(11;19)(q23;p13)`, peripheral blood origin)
- **Condition Counts:**
  - **Wild-type control (`sgScramble`):** **2 biological replicates**
  - **ZNF217-knockout (`sgZNF217`):** **4 samples total** (2 independent sgRNAs x 2 biological replicates each)
  - **Total Samples:** **6 bulk RNA-seq samples** (1 unique gene target perturbed; 0 drug perturbations; 0 CAR-T exposures; 0 patient samples)

| GSM Accession | GEO Sample Title | Condition (`treatment`) | BioSample | SRA Experiment | ENA Run | Paired FASTQ Bytes (SI) |
|---|---|---|---|---|---|---:|
| `GSM8399983` | `KOPN-8 Cas9 cells_sgScramble_rep 1` | `wild-type` | `SAMN42537736` | `SRX25347260` | `SRR29849557` | `1,480,039,646 + 1,561,246,393` (`3.04 GB`) |
| `GSM8399984` | `KOPN-8 Cas9 cells_sgScramble_rep 2` | `wild-type` | `SAMN42537735` | `SRX25347261` | `SRR29849555` | `1,384,517,522 + 1,471,018,201` (`2.86 GB`) |
| `GSM8399985` | `KOPN-8 Cas9 cells_sgZNF217 #1_rep 1` | `ZNF217-knockout` | `SAMN42537734` | `SRX25347262` | `SRR29849554` | `1,607,003,603 + 1,707,420,399` (`3.31 GB`) |
| `GSM8399986` | `KOPN-8 Cas9 cells_sgZNF217 #1_rep 2` | `ZNF217-knockout` | `SAMN42537733` | `SRX25347263` | `SRR29849553` | `1,545,383,393 + 1,633,286,773` (`3.18 GB`) |
| `GSM8399987` | `KOPN-8 Cas9 cells_sgZNF217 #2_rep 1` | `ZNF217-knockout` | `SAMN42537732` | `SRX25347264` | `SRR29849556` | `1,538,961,778 + 1,624,883,005` (`3.16 GB`) |
| `GSM8399988` | `KOPN-8 Cas9 cells_sgZNF217 #2_rep 2` | `ZNF217-knockout` | `SAMN42537731` | `SRX25347265` | `SRR29849552` | `1,587,976,565 + 1,612,475,883` (`3.20 GB`) |

*Note on sgRNA numbering:* Processed files label the two sgRNAs `sgZNF217-1164` and `sgZNF217-833` (`rep1`, `rep2` each); the GEO record does not state explicitly whether `sgZNF217 #1` corresponds to `1164` or `833`, so do not assert that mapping without checking the publication supplement.

---

## 2. Available Files, Genome Build & Identifier Format

### Processed Supplementary Files (GEO FTP — Total `3.05 MB` compressed)

| Filename | Compressed Size | Rows | Identifier Format | Contents |
|---|---:|---:|---|---|
| `GSE272398_genes.RSEM.counts.tsv.gz` | `461,285` B (`0.46 MB`) | `60,651` | Versioned Ensembl ID (`ENSG...##`) | Raw RSEM expected counts across 6 columns (`KOPN-8_sgZNF217_1164_rep1/2`, `KOPN-8_sgZNF217_833_rep1/2`, `KOPN-8_sgScramble_rep1/2`) |
| `GSE272398_sgZNF217-1164_vs_sgScramble.DESeq2.txt.gz` | `1,317,122` B (`1.32 MB`) | `18,694` | `uniqId` (versioned Ensembl) + `GeneName` (HGNC symbol) | DESeq2 differential expression (`baseMean`, `log2FoldChange`, `lfcSE`, `pvalue`, `padj`) |
| `GSE272398_sgZNF217-833_vs_sgScramble.DESeq2.txt.gz` | `1,269,909` B (`1.27 MB`) | `18,661` | `uniqId` (versioned Ensembl) + `GeneName` (HGNC symbol) | DESeq2 differential expression (`baseMean`, `log2FoldChange`, `lfcSE`, `pvalue`, `padj`) |

### Raw Sequencing Files (ENA `PRJNA1136576` — NOT Downloaded)

- **Total size:** `18,754,213,161` bytes (**`18.75 GB` SI / `17.47 GiB`**) across 12 paired-end FASTQ files (`6` runs).
- **Download decision:** **Not needed.** Processed RSEM expected counts and DESeq2 tables are complete and directly inspectable; downloading `18.75 GB` of FASTQs is unnecessary for this compatibility audit.

### Alignment & Annotation Pipeline

- **Genome build:** `hg38` (`GRCh38`)
- **Gene annotation:** `GENCODE v37`
- **Aligner / quantifier:** `STAR v2.7.2b` + `RSEM v1.3.3` (expected counts)
- **Important identifier caveat:** `GSE272398_genes.RSEM.counts.tsv.gz` uses **versioned Ensembl IDs only** (no HGNC symbol column), so joining to HGNC symbols (required by CellGemma's gene-symbol vocabulary and `mean_delta_global.json`) requires stripping version suffixes or joining via the DESeq2 `uniqId -> GeneName` table / `GENCODE v37` GTF.

---

## 3. Measurability of `CD19`, Secondary Antigens & Priority Regulators (RNA Only)

Inspecting the processed tables in memory confirmed **`15 / 16` target panel genes** are expressed and reported in both DESeq2 files (`CD276` / `ENSG00000103855.18` has `0.00` counts across all 6 samples in the raw RSEM table and is filtered out of DESeq2).

| Gene | Ensembl ID (GENCODE v37) | RSEM Counts (`1164_r1/r2`, `833_r1/r2`, `Scr_r1/r2`) | `sgZNF217-1164` vs `sgScramble` (`log2FC`, `padj`) | `sgZNF217-833` vs `sgScramble` (`log2FC`, `padj`) |
|---|---|---|---|---|
| **`CD19`** | `ENSG00000177455.15` | `1364, 1548, 1699, 1533, 1406, 1260` | `-0.0587`, `padj=0.889` (`bm=1386.3`) | `+0.0775`, `padj=0.899` (`bm=1462.4`) |
| `CD22` | `ENSG00000012124.17` | `2282, 2658, 2940, 2800, 2591, 2299` | `-0.1682`, `padj=0.0712` (`bm=2448.4`) | `+0.0423`, `padj=0.993` (`bm=2639.1`) |
| **`MS4A1` (`CD20`)** | `ENSG00000156738.18` | `17, 26, 16, 18, 96, 86` | **`-2.1212`, `padj=1.67e-06`** (`bm=58.3`) | **`-2.4552`, `padj=1.06e-07`** (`bm=56.3`) |
| `CD79A` | `ENSG00000105369.10` | `3460, 3706, 4398, 4090, 3544, 3161` | `-0.0904`, `padj=0.454` (`bm=3452.1`) | `+0.1454`, `padj=0.0686` (`bm=3762.6`) |
| `CD72` | `ENSG00000137101.13` | `851, 930, 1060, 1046, 857, 839` | `-0.1048`, `padj=0.722` (`bm=866.5`) | `+0.0988`, `padj=0.849` (`bm=943.4`) |
| `CD276` | `ENSG00000103855.18` | `0, 0, 0, 0, 0, 0` | Not in DESeq2 (zero counts) | Not in DESeq2 (zero counts) |
| **`ZNF217` (target)** | `ENSG00000171940.14` | `2185, 2444, 1963, 1884, 1700, 1526` | `+0.3126`, `padj=1.14e-04` (`bm=1935.0`) | `+0.0595`, `padj=0.958` (`bm=1755.4`) |
| `PAX5` | `ENSG00000196092.14` | `2451, 2721, 2579, 2432, 1941, 1711` | `+0.2956`, `padj=1.56e-04` (`bm=2174.5`) | `+0.2539`, `padj=1.87e-03` (`bm=2139.9`) |
| `EBF1` | `ENSG00000164330.17` | `1435, 1587, 1487, 1284, 1430, 1214` | `+0.0015`, `padj=0.995` (`bm=1405.7`) | `-0.0937`, `padj=0.837` (`bm=1347.8`) |
| `IKZF1` | `ENSG00000185811.19` | `2215, 2612, 2113, 2074, 1589, 1244` | `+0.5584`, `padj=6.62e-10` (`bm=1872.9`) | `+0.3563`, `padj=2.29e-04` (`bm=1728.6`) |
| `PRDX1` | `ENSG00000117450.15` | `7547, 8278, 7145, 6565, 5351, 5139` | `+0.3927`, `padj=9.07e-16` (`bm=6477.6`) | `+0.1908`, `padj=1.13e-03` (`bm=5991.1`) |
| `NUDT21` | `ENSG00000167005.14` | `1814, 1936, 2023, 1876, 1585, 1476` | `+0.0914`, `padj=0.651` (`bm=1688.2`) | `+0.1440`, `padj=0.285` (`bm=1724.0`) |
| `SRSF3` | `ENSG00000112081.17` | `3927, 4248, 3950, 3770, 3338, 3242` | `+0.1132`, `padj=0.249` (`bm=3656.6`) | `+0.0404`, `padj=0.993` (`bm=3553.7`) |
| `SPPL3` | `ENSG00000157837.16` | `205, 248, 232, 255, 242, 251` | `-0.2151`, `padj=0.466` (`bm=236.7`) | `-0.0955`, `padj=0.937` (`bm=245.3`) |
| `ZNF143` | `ENSG00000166478.10` | `145, 158, 145, 138, 153, 114` | `-0.0023`, `padj=0.994` (`bm=141.3`) | `-0.0301`, `padj=0.993` (`bm=136.7`) |
| `BTK` | `ENSG00000010671.16` | `1143, 1275, 1282, 1353, 1196, 1117` | `-0.1148`, `padj=0.575` (`bm=1178.3`) | `+0.0037`, `padj=0.993` (`bm=1231.0`) |

### Key Biological Observations & Caveats (RNA-Only)

- **`CD19` RNA is measurable and essentially unchanged** under `ZNF217` KO (`-0.06` and `+0.08` log2FC; `padj >= 0.889`). No surface-protein or total-protein data exist in `GSE272398`.
- **Potential secondary-antigen caveat:** `MS4A1` (`CD20`) RNA decreases strongly under both sgRNAs (`-2.12` and `-2.46` log2FC, `padj <= 1.67e-06`), albeit from moderate-low baseline counts (`86–96` in scramble vs `16–26` in KO).
- **Knockout transcript persistence:** `ZNF217` mRNA is **not** reduced (`+0.31` in `1164`, `+0.06` in `833`), consistent with possible non-NMD frameshift transcripts; protein-level KO validation from the original paper is required before interpreting transcript effects.
- **Note on existing out-of-context vocabularies:** `ZNF217` is present in local `kg_sentences.json` (`True`), `jurkat` (`True`), and `tahoe` (`True`), but **neither `jurkat` nor `tahoe` is a B-ALL decoder**.

---

## 4. Can `GSE272398` Train a Dataset-Specific CellGemma `ExpressionDecoder`?

**NO.** Per the pinned `google/cellgemma-e4b` model card (`README.md`) and audited decoder artifacts (`decoders/<name>/{config.json, model.safetensors, mean_delta_global.json}`):

1. **Insufficient perturbation diversity:** An `ExpressionDecoder` maps Stage 1 ranked residual DEG tokens (`+GENE`/`-GENE`, `input_dim=12`, `hidden_dims=[32, 32, 32]`) and baseline expression onto continuous post-perturbation expression relative to a **dataset-wide mean-shift baseline** (`mean_delta_global.json`). Estimating a non-degenerate dataset-wide mean shift, training the MLP, and holding out unseen perturbations requires **many distinct perturbations and matched controls** (for reference, Google's shipped decoders were trained on large-scale screens such as Tahoe-100M, SciPlex 3, LINCS L1000, Norman CRISPRa, Nadig/Replogle Perturb-seq, VCC, Parse 10M, Dong PBMC, and TISCH2 — not a single-gene `n=6` study).
2. **Zero generalization split possible:** With **1 perturbed gene** (`ZNF217`, 2 sgRNAs) and **2 control replicates**, there is no unseen-perturbation test set and no way to separate perturbation-specific residual effects from a "dataset-wide mean shift" (they are identical when `n_perturbations = 1`).
3. **Assay mismatch with CellGemma's primary training distribution:** `GSE272398` is bulk poly(A)+ RNA-seq (`RSEM` expected counts), whereas CellGemma's primary pre-training and CRISPR decoders (`jurkat`, `k562`, `hepg2`, `rpe1`, `norman`, `vcc`) are pseudobulked single-cell RNA-seq normalized to 10k + `log1p`. (Only `l1000` is bulk, and `l1000` is a small-molecule panel missing `CD276`, `EBF1`, and `SPPL3`.)
4. **No Stage 1 fine-tuning coverage for B-ALL:** Even training a custom Stage 2 MLP does **not** grant Stage 1 (`Gemma4ForCausalLM`) B-ALL-specific perturbation response priors without fine-tuning Stage 1 on B-ALL perturbation data as well.

---

## 5. Comparison Against `GSE176418`, `GSE196142`, and `GSE228298`

| Dataset | PMID / Year | Organism & Cell Model | Assay & Scale | Perturbation / Design | Key Processed Files & Size | Suitability for B-ALL CellGemma Decoder Training | Best Scientific Role in `antigenControlMap` |
|---|---|---|---|---|---|---|---|
| **`GSE272398`** | `40093906` (2025) | Human B-ALL (`KOPN-8`, `t(11;19)`) | **Bulk RNA-seq**, `6` samples (`2` WT, `2 x 2` KO) | Single-gene CRISPR KO (`ZNF217`, 2 sgRNAs vs `sgScramble`) | RSEM counts `0.46 MB` + 2 DESeq2 files (`2.59 MB`); raw FASTQs `18.75 GB` | **Unsuitable** (`1` perturbation, `n=6` bulk) | Independent single-gene B-ALL KO RNA comparator (`CD19` unchanged; `MS4A1` drops; `PAX5`/`IKZF1` rise slightly) |
| **`GSE176418`** | `35759797` (2022) | Human B-ALL (`NALM-6`) | **scRNA-seq + scATAC-seq**, `973` GEO GSMs (`495` CAR-T / `233` ctrl cells in repo Phase 14 analysis) | CD19 CAR-T exposure vs uninfected T-cells (`1` exp/arm, `0` patients) | scRNA `8.39 MB`, scATAC `6.31 MB` | **Unsuitable** (only 1 treatment vs 1 control arm; no multi-gene perturbation panel) | Already integrated in Phase 14 for human B-ALL CAR-T-induced transcriptional/chromatin escape (`CD19`-low vs high within CAR-T cells) |
| **`GSE196142`** | `38052854` (2023) | **Mouse** (`Mus musculus`, C57BL/6) B-ALL | **scRNA-seq**, `12` samples (`3` reps x BM/spleen x mCD19-CAR vs EGFRvIII-CAR) | Companion scRNA-seq of *in vivo* CAR-T challenge (SubSeries of `GSE196143`) | `GSE196142_RAW.tar` `1.14 GB` (not downloaded) | **Unsuitable** (mouse genome/orthologs, only 2 CAR-T arms, no multi-gene single-cell perturbation labels here) | Cross-species *in vivo* CAR-T escape comparator only (never human B-ALL decoder training) |
| **`GSE228298`** (`GSE228296` + `GSE228237`) | `37917159` (2024) | Human CRISPR-engineered `KMT2A-AFF1` BCP-ALL, UCB HSPCs, cell lines (`SEM`, `MV4-11`), patient samples | **Bulk unstranded RNA-seq (`27` GSMs) + ATAC-seq (`27` GSMs)** (`54` total) | Chromosomal translocation `t(4;11)` developmental/leukemogenesis atlas (NOT an antigen-loss perturbation screen) | `GSE228296_RNA_all.GeneMat.csv.gz` `1.08 MB` (`26,475` gene rows, HGNC symbols) | **Unsuitable** (lineage/translocation profiling, not multi-perturbation response pairs) | Human BCP-ALL baseline/developmental transcriptional & chromatin accessibility reference |

**Key takeaway across all four datasets:** **None** of `GSE272398`, `GSE176418`, `GSE196142`, or `GSE228298` contains the hundreds of distinct single-cell (or bulk) perturbation-control pairs required to train a genuinely B-ALL-compatible CellGemma `ExpressionDecoder`.

---

## 6. Exact Requirements to Add a Genuinely B-ALL-Compatible Decoder to `decoder_registry.py`

Inspecting `src/cellgemma/decoder_registry.py` and `data/raw/reference/cellgemma/decoders/{jurkat,tahoe}/config.json` shows the exact technical and scientific prerequisites before any new entry could be marked `is_b_all_matched=True`:

1. **Authoritative B-ALL Perturbation Dataset (scientific prerequisite — currently missing):**
   - Human (`Homo sapiens`, taxid `9606`) B-ALL / BCP-ALL primary blasts or validated B-ALL cell lines (`NALM-6`, `SEM`, `KOPN-8`, `REH`, `RS4;11`, etc.) profiled with matched controls.
   - **Many distinct perturbations** (dozens to hundreds+ of CRISPRi/KO/CRISPRa guides or small molecules) to fit a meaningful `mean_delta_global.json`, train the Stage 2 MLP without overfitting, and reserve an **unseen-perturbation held-out split** (plus unseen-cell-line split where feasible).
   - Compatible normalization matching the chosen assay (10k library-size + `log1p` for scRNA pseudobulk, with consistent HGNC protein-coding gene symbols matching CellGemma's tokenizer).
2. **Required Model Artifacts (`decoders/<name>/`):**
   - `config.json`: e.g. `{"input_dim": 12, "hidden_dims": [32, 32, 32]}` (or validated architecture matching `ExpressionDecoder`).
   - `model.safetensors`: trained Stage 2 `ExpressionDecoder` weights predicting residual delta from `max(0, control + mean_delta_global)`.
   - `mean_delta_global.json`: gene-symbol-keyed dict of dataset-wide mean deltas covering priority CAR-T antigens (`CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD276`) and regulators (`PAX5`, `EBF1`, `ZNF143`, `NUDT21`, `SRSF3`, `SPPL3`, `CD81`).
   - Note: `google/cellgemma-e4b` Stage 1 (`Gemma4ForCausalLM`) itself should ideally be fine-tuned or benchmarked against held-out B-ALL perturbation splits; otherwise a custom Stage 2 MLP paired with an un-adapted Stage 1 model still suffers domain shift in emitted DEG tokens.
3. **Registry, Loader & Gate Integration (code prerequisite — not performed yet):**
   - Add a `DecoderSpec` entry to `VERIFIED_DECODERS` in `src/cellgemma/decoder_registry.py` with exact `n_genes`, `assay_type`, `training_context`, `missing_priority_genes`, and `is_b_all_matched=True` **only after** held-out B-ALL validation benchmarks pass.
   - Extend `load_expression_decoder()` if a locally trained decoder (outside Hugging Face `google/cellgemma-e4b`) needs local-only loading with SHA-256 verification and revision provenance.
   - Keep `evaluate_phase9_ball_prediction_eligibility_gate()` fail-closed so only genuinely validated B-ALL-context `genuine_stage1_residual_prediction` rows can pass `ELIGIBLE_FOR_BALL_CONTEXT_REVIEW` — and keep `experimental_validation_proven=False` and `antigen_restoration_proven=False` until wet-lab surface-protein assays confirm it.

---

## 7. Limitations & Recommended Next Step

### Limitations of This Audit
- Only processed GEO tables (`GSE272398` RSEM/DESeq2) and metadata were inspected; raw FASTQs (`18.75 GB` for `PRJNA1136576`, `1.14 GB` for `GSE196142_RAW.tar`) were intentionally not downloaded.
- `GSE272398` is RNA-only (`0` total-protein or surface-protein measurements) and `sgZNF217 #1/#2` vs `1164/833` label mapping is not explicitly stated in GEO text.
- No live GPU inference or decoder training was executed.

### Recommended Next Step
1. **Do NOT attempt to train a CellGemma `ExpressionDecoder` on `GSE272398`, `GSE176418`, `GSE196142`, or `GSE228298`.** None meets the multi-perturbation requirement.
2. **Keep `GSE272398` as a lightweight (`< 3.1 MB`) independent bulk B-ALL RNA-seq comparator** (optional Phase 16 ingestion into `data/registry/` and baseline comparison), noting its exact findings: `CD19` RNA unchanged, `MS4A1`/`CD20` RNA reduced `-2.12` to `-2.46` log2FC (`padj <= 1.67e-06`), `PAX5`/`IKZF1` modestly elevated, and `ZNF217` transcript persistent.
3. **Search specifically for large-scale human B-ALL single-cell Perturb-seq or high-throughput drug-response scRNA-seq/bulk screens** (e.g., dozens-to-hundreds of perturbations in `NALM-6`/`SEM`/`REH`/`KOPN-8` or primary B-ALL) — or pursue the already-prepared Kaggle Free `GPU T4 x2` run of `notebooks/phase15_kaggle_cellgemma_pilot.ipynb` (commit `90e655b`) to collect honest **out-of-context technical execution** telemetry while keeping the B-ALL eligibility gate strictly `NOT_ELIGIBLE_FOR_BALL_PREDICTION`.
