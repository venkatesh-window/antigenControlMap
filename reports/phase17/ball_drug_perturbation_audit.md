# Phase 17 Audit: B-ALL Drug & Genetic Perturbation Datasets (`GSE214319`, `GSE78234`, `GSE272398`)

- **Audit Date:** `2026-12-20`
- **Repository:** `antigenControlMap` (`HEAD: 90e655b`)
- **Datasets Audited:** `GSE214319` (`PMID: 37217509`), `GSE78234` (`PMID: 28690313`), `GSE272398` (`PMID: 40093906`)
- **Target Antigen Panel Audited:** `CD19`, `CD22`, `MS4A1` (`CD20`), `CD33`, `CD276` (`B7-H3`)
- **Scope:** Metadata and processed-file inspection only (`GSE78234` read from local cache; `GSE214319` and `GSE272398` small processed tables inspected in memory; zero large raw FASTQ/TAR downloads, zero GPU inference, zero modifications to `decoder_registry.py`, `inference_engine.py`, eligibility gates, or prior reports).

---

## Executive Verdict: Two Distinct Uses

| Dataset | Modality & Scale | Use A: External B-ALL Evidence / Reference Layer | Use B: Training a CellGemma `ExpressionDecoder` |
|---|---|---|---|
| **`GSE214319`** (dexamethasone vs vehicle, 48 h) | **Bulk RNA-seq** (DESeq2 **VST** only; `21` GSMs: `12` cell-line + `9` healthy donor B-cell) | **YES (exploratory, low-power `n=2` vs `2`):** reproducible VST direction checks for glucocorticoid-sensitive vs resistant BCP-ALL; no raw integer counts provided | **NO:** only `1` drug (`dexamethasone`), `n=2` per cell line, VST-only processed tables (no 10k-log1p or raw counts) |
| **`GSE78234`** (panobinostat 5 nM vs control, 24 h) | **Affymetrix `GPL570` Microarray** (RMA `log2`; `32` samples: `4` lines x `4` paired reps; **3 B-ALL + 1 T-ALL**) | **YES (strongest replicate power `n=4` paired):** already cached locally; strongest B-ALL drug-response reference here (`KOPN8`: `MS4A1` and `CD22` increase, `CD19` unchanged) — **microarray only, never merge with RNA-seq** | **NO:** only `1` drug (`panobinostat`), microarray intensities (not scRNA pseudobulk or count-based RNA-seq), `Jurkat` is T-ALL |
| **`GSE272398`** (`ZNF217` KO vs `sgScramble`) | **Bulk RNA-seq** (`RSEM` expected counts + `DESeq2`; `6` samples, `KOPN-8`) | **YES (single-gene KO comparator):** reproducible `DESeq2` counts/LFCs; `CD19` unchanged, `MS4A1` sharply reduced under both sgRNAs | **NO:** only `1` genetic target (`ZNF217`), `6` bulk samples, no unseen-perturbation split |

**Bottom line:** Together these datasets form a **valuable, modality-separated external validation layer** (RNA only, **zero** protein or surface-antigen confirmation). **None** of the three datasets — individually or combined (and they must **not** be pooled across microarray RMA, DESeq2 VST, and RSEM counts) — has the perturbation diversity, controls, sample size, or assay homogeneity required to train a CellGemma-compatible `ExpressionDecoder`.

---

## Cross-Modality Warning (Do Not Pool)

| Dataset | Platform | Processed Scale | Unit Meaning & Compatibility Caveat |
|---|---|---|---|
| `GSE214319` | Illumina RNA-seq (`GPL24676` cell lines, `GPL20301` healthy B cells) | DESeq2 **VST** | Variance-stabilized scale (floor ~`6.27` observed in `A1CF`); approximates `log2` only at **high** expression, NOT at low counts (`MS4A1`, `CD33`, `CD276`). **Not directly interchangeable with `log2FC` or RMA `log2`.** |
| `GSE78234` | Affymetrix HG-U133 Plus 2.0 Microarray (`GPL570`) | **RMA `log2`** | Probe-hybridization intensity with fixed background floor (~`2.1–4.5`), compression at extremes, and multiple probesets per gene (`CD22`: 4, `MS4A1`: 4, `CD276`: 3). **Never merge directly with RNA-seq counts or VST.** |
| `GSE272398` | Illumina NovaSeq 6000 RNA-seq (`GPL24676`) | **RSEM expected counts** + **DESeq2 `log2FoldChange`** | Count-based gene expression (`hg38`, `GENCODE v37`) with formal negative-binomial dispersion estimates and BH `padj`. Cannot be concatenated directly with microarray RMA or VST tables. |

---

## 1. `GSE214319` — Dexamethasone vs Vehicle in BCP-ALL Cell Lines

### Study & Design
- **GEO Title:** *Dasatinib Overcomes Glucocorticoid Resistance in B-cell Acute Lymphoblastic Leukemia*
- **Publication:** `Nat Commun` (2023 May 22), `PMID: 37217509` | **BioProject:** `PRJNA884735`
- **Status:** Submitted `Sep 27 2022`, Public `Apr 02 2023`, Updated `Jul 03 2023`
- **Assay / Genome Build:** **Bulk RNA-seq**, `GRCh38` (`GPL24676` for the 12 cell-line samples; `GPL20301` for the 9 healthy donor B-cell samples — **note two different platforms within the series**).
- **Cell-Line Subtypes & Context:**
  - `NALM6`: human BCP-ALL (`IGH-DUX4`, glucocorticoid-sensitive)
  - `REH-WT`: human BCP-ALL (`ETV6-RUNX1` / `t(12;21)`, glucocorticoid-resistant baseline)
  - `REH-GCR`: human `REH` engineered to **overexpress `NR3C1`** (glucocorticoid-sensitized model)
  - Healthy donors (`n=3`): bone marrow sorted `Pre-pro-B`, `Pro-B`, `Pre-B` (`9` GSMs, **no drug treatment** — baseline developmental reference only)

### Complete GSM Sample Inventory (`21` GEO Accessions)

| GSM Range | Platform | Group / Cell Line | Condition (`48 hrs`) | Biological Replicates |
|---|---|---|---|---:|
| `GSM6604079`, `GSM6604081` | `GPL24676` | `NALM6` | `dexamethasone` | `2` (`rep1`, `rep2`) |
| `GSM6604080`, `GSM6604082` | `GPL24676` | `NALM6` | `vehicle (ethanol)` | `2` (`rep1`, `rep2`) |
| `GSM6604092`, `GSM6604094` | `GPL24676` | `REH GCR` (`NR3C1` OE) | `dexamethasone` | `2` (`rep1`, `rep2`) |
| `GSM6604093`, `GSM6604095` | `GPL24676` | `REH GCR` (`NR3C1` OE) | `vehicle (ethanol)` | `2` (`rep1`, `rep2`) |
| `GSM6604096`, `GSM6604098` | `GPL24676` | `REH wt` | `dexamethasone` | `2` (`rep1`, `rep2`) |
| `GSM6604097`, `GSM6604099` | `GPL24676` | `REH wt` | `vehicle (ethanol)` | `2` (`rep1`, `rep2`) |
| `GSM6604083`–`GSM6604085` | `GPL20301` | Healthy BM `Pre-B` | untreated | `3` donors |
| `GSM6604086`–`GSM6604088` | `GPL20301` | Healthy BM `Pre-pro-B` | untreated | `3` donors |
| `GSM6604089`–`GSM6604091` | `GPL20301` | Healthy BM `Pro-B` | untreated | `3` donors |

### Processed & Raw Data Availability
- `GSE214319_VST_data_cell_lines.xlsx`: **`6,269,427` B (`6.27 MB`)**, `18,802` gene rows, identifiers: unversioned Ensembl ID (`gene.name`, e.g. `ENSG00000177455`) + HGNC symbol (`Gene_symbol`). Two sheets:
  - `VST_data_annotated_prism` (`19` cols): includes **4 extra undocumented columns** (`Gres1_veh`, `Gres2_veh`, `Gres1_dex`, `Gres2_dex`) **absent from the 21 GEO GSM records** and an empty `log2FoldChange` column (`0` non-NaN entries!).
  - `VST_data_log2foldchange` (`14` cols): contains the `12` documented cell-line samples in VST units (despite the sheet name, values are VST, not fold-changes).
- `GSE214319_VST_data_healthy_pops.xlsx`: **`2,585,292` B (`2.59 MB`)** (not downloaded/modeled in drug comparisons).
- **Raw FASTQs (`PRJNA884735`):** `21` runs, **`106,217,999,607` B (`106.22 GB` SI / `98.92 GiB`)** — **NOT downloaded**.
- **No raw integer count matrix** is provided on GEO.

### Target Panel Expression & Treatment-vs-Vehicle Statistics (VST Units, `n=2` vs `n=2`)

| Gene | Ensembl ID | Cell Line | Mean `veh` VST | Mean `dex` VST | `Delta VST` (`dex - veh`) | Student `p` (`df=2`) | Welch `p` | Paired `p` (`df=1`) | Panel BH-FDR (`15` tests, Student / Welch / Paired) | Genome-Wide BH-FDR (`18,802`, Student `df=2`) |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| **`CD19`** | `ENSG00000177455` | `NALM6` | `12.8709` | `13.2573` | `+0.3864` | `0.190` | `0.206` | `0.084` | `0.322` / `0.386` / `0.197` | `0.392` |
| **`CD19`** | `ENSG00000177455` | `REH-WT` | `11.7115` | `11.5821` | `-0.1294` | `0.101` | `0.110` | `0.042` | `0.217` / `0.235` / `0.156` | `0.507` |
| **`CD19`** | `ENSG00000177455` | **`REH-GCR`** | `11.8469` | `9.6608` | **`-2.1861`** | `0.00177` | `0.0262` | `0.0252` | **`0.0132`** / `0.0984` / `0.1259` | **`0.0159`** |
| `CD22` | `ENSG00000012124` | **`NALM6`** | `11.8049` | `10.6345` | **`-1.1704`** | `0.00722` | `0.0137` | `0.0179` | **`0.0271`** / `0.0685` / `0.1259` | `0.0981` |
| `CD22` | `ENSG00000012124` | `REH-WT` | `13.6267` | `13.6889` | `+0.0622` | `0.193` | `0.264` | `0.372` | `0.322` / `0.440` / `0.558` | `0.593` |
| `CD22` | `ENSG00000012124` | **`REH-GCR`** | `13.4501` | `10.9710` | **`-2.4791`** | `0.000175` | `0.000997` | `0.0114` | **`0.00263`** / **`0.0149`** / `0.1259` | **`0.00948`** |
| `MS4A1` | `ENSG00000156738` | `NALM6` | `6.5675` | `7.3026` | `+0.7351` | `0.0204` | `0.0917` | `0.0918` | `0.0612` / `0.229` / `0.197` | `0.134` |
| `MS4A1` | `ENSG00000156738` | `REH-WT` | `7.1242` | `6.8785` | `-0.2457` | `0.271` | `0.346` | `0.439` | `0.407` / `0.519` / `0.599` | `0.666` |
| `MS4A1` | `ENSG00000156738` | `REH-GCR` | `6.8648` | `6.6321` | `-0.2327` | `0.362` | `0.420` | `0.526` | `0.494` / `0.573` / `0.607` | `0.457` |
| `CD33` | `ENSG00000105383` | `NALM6` | `7.5972` | `8.6719` | `+1.0746` | `0.0367` | `0.0768` | `0.161` | `0.0916` / `0.229` / `0.302` | `0.171` |
| `CD33` | `ENSG00000105383` | `REH-WT` | `7.0947` | `7.1468` | `+0.0521` | `0.767` | `0.790` | `0.755` | `0.822` / `0.846` / `0.755` | `0.918` |
| `CD33` | `ENSG00000105383` | **`REH-GCR`** | `7.0551` | `8.0024` | **`+0.9473`** | `0.00471` | `0.00581` | `0.0614` | **`0.0235`** / **`0.0436`** / `0.1841` | **`0.0233`** |
| `CD276` | `ENSG00000103855` | `NALM6` | `7.3373` | `7.3045` | `-0.0329` | `0.873` | `0.874` | `0.223` | `0.873` / `0.874` / `0.372` | `0.931` |
| `CD276` | `ENSG00000103855` | `REH-WT` | `7.2403` | `7.1550` | `-0.0853` | `0.426` | `0.502` | `0.513` | `0.532` / `0.628` / `0.607` | `0.737` |
| `CD276` | `ENSG00000103855` | `REH-GCR` | `7.2218` | `7.2788` | `+0.0570` | `0.529` | `0.586` | `0.611` | `0.610` / `0.677` / `0.655` | `0.604` |

### Reproducibility & Limitations (`GSE214319`)
- **Can treatment/control comparisons be reproduced?** **Partially.** VST differences reproduce cleanly, and dexamethasone-sensitized `REH-GCR` shows large concordant drops in `CD19` (`-2.19` ΔVST) and `CD22` (`-2.48` ΔVST) alongside `PAX5` (`14.44 -> 13.31`) and `EBF1` (`13.46 -> 12.57`), while `REH-WT` is essentially flat and `NALM6` shows `CD22` drop (`-1.17`) without `CD19` loss (`+0.39`). However, **exact count-based DESeq2 `log2FoldChange` cannot be reproduced** without downloading `106.22 GB` of FASTQs because no integer count matrix is supplied.
- **Statistical fragility at `n=2` vs `2`:** As shown above, equal-variance `t`-tests (`df=2`), Welch `t`-tests, and paired `t`-tests (`df=1`) yield markedly different `p`/`FDR` values (e.g., `REH-GCR` `CD19` shifts from `gw_FDR=0.0159` under equal-var Student to `FDR_15=0.0984` Welch / `0.1259` paired!). Treat `n=2` results as **suggestive/exploratory**, never definitive.
- **Unmatched sheet metadata:** Sheet 1 contains `Gres1/2_{veh,dex}` (`CD19` ~`12.00 -> 11.77`) absent from the 21 GEO GSM records, and its `log2FoldChange` column is entirely `NaN`.
- **Two platforms & RNA-only:** Healthy donor samples (`GPL20301`) differ from cell lines (`GPL24676`); zero total- or surface-protein measurements.
- **Relevance to antigen restoration:** Dexamethasone **reduces** `CD19` and `CD22` RNA in steroid-sensitive `REH-GCR` (and `CD22` in `NALM6`) — a **caution/trade-off signal**, not a CD19-restoration hit.

---

## 2. `GSE78234` — Panobinostat (`LBH589`, 5 nM, 24 h) vs Untreated ALL Cell Lines

### Study & Design
- **GEO Title:** *The HDAC inhibitor Panobinostat (LBH589) exerts in vivo anti-leukaemic activity against in MLL-rearranged Acute Lymphoblastic Leukaemia and involves the RNF20/RNF40/WAC - H2B ubiquitination axis*
- **Publication:** `Leukemia` (2018 Feb), `PMID: 28690313` | **BioProject:** `PRJNA312966`
- **Status:** Submitted `Feb 23 2016`, Public `Jul 12 2017`, Updated `Mar 25 2019`
- **Assay / Platform:** **Affymetrix HG-U133 Plus 2.0 Microarray** (`GPL570`, `54,675` probesets, **RMA `log2`** normalized in R/Bioconductor). **NOT RNA-seq.**
- **Cell-Line Subtypes & Context (`32` samples = `4` lines x `2` conditions x `4` independent biological replicates):**
  - `SEM` (`t(4;11)`, MLL-rearranged BCP-ALL): `n=4` Control vs `n=4` LBH589 (`PT_1/2`, `PT_9/10`, `PT_17/18`, `PT_25/26`)
  - `KOPN8` (`t(11;19)`, MLL-rearranged BCP-ALL): `n=4` Control vs `n=4` LBH589 (`PT_3/4`, `PT_11/12`, `PT_19/20`, `PT_27/28`)
  - `REH` (`t(12;21)`, `ETV6-RUNX1` BCP-ALL): `n=4` Control vs `n=4` LBH589 (`PT_5/6`, `PT_13/14`, `PT_21/22`, `PT_29/30`)
  - **`Jurkat` (T-ALL — non-B-ALL comparator, kept separate!):** `n=4` Control vs `n=4` LBH589 (`PT_7/8`, `PT_15/16`, `PT_23/24`, `PT_31/32`)

### Sample ID Mapping (`GSM2069990`–`GSM2070021`)

| Cell Line | Replicate 1 (`Ctrl` / `LBH589`) | Replicate 2 (`Ctrl` / `LBH589`) | Replicate 3 (`Ctrl` / `LBH589`) | Replicate 4 (`Ctrl` / `LBH589`) |
|---|---|---|---|---|
| `SEM` `t(4;11)` | `GSM2069990` / `GSM2069991` | `GSM2069998` / `GSM2069999` | `GSM2070006` / `GSM2070007` | `GSM2070014` / `GSM2070015` |
| `KOPN8` `t(11;19)` | `GSM2069992` / `GSM2069993` | `GSM2070000` / `GSM2070001` | `GSM2070008` / `GSM2070009` | `GSM2070016` / `GSM2070017` |
| `REH` `t(12;21)` | `GSM2069994` / `GSM2069995` | `GSM2070002` / `GSM2070003` | `GSM2070010` / `GSM2070011` | `GSM2070018` / `GSM2070019` |
| `Jurkat` (T-ALL) | `GSM2069996` / `GSM2069997` | `GSM2070004` / `GSM2070005` | `GSM2070012` / `GSM2070013` | `GSM2070020` / `GSM2070021` |

### Processed & Raw Data Availability
- **Local cached processed matrix:** `data/raw/geo/phase5/GSE78234_series_matrix.txt.gz` (**`9,795,254` B / `9.80 MB`**; `54,675` Affymetrix probesets x `32` samples) + `GPL570.annot.gz` annotation.
- **Local Phase 5 subset parquet:** `data/processed/validation_phase5/gse78234_panobinostat_target_panel_log2.parquet` (`20` genes x `32` samples; note `CD33` is **not** in that 20-gene subset, so `CD33` was analyzed directly from the cached Series Matrix + `GPL570.annot.gz` here).
- **Raw CEL archive (`GSE78234_RAW.tar`):** **`152,186,880` B (`152.19 MB`)** — **NOT downloaded**.

### Target Panel Expression & Paired Statistics (`LBH589 - Control`, `n=4` pairs, Median Across `GPL570` Probesets, RMA `log2`)

| Gene | `GPL570` Probesets (`n`) | Cell Line | Mean `Ctrl` | Mean `LBH589` | `Delta log2` | `SD(delta)` | Paired `t` `p` | BH-FDR (`20` tests) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| **`CD19`** | `206398_s_at` (`1`) | `KOPN8` | `11.6316` | `11.6645` | `+0.0330` | `0.0957` | `0.540` | `0.720` |
| **`CD19`** | `206398_s_at` (`1`) | `REH` | `9.7975` | `9.6290` | `-0.1685` | `0.1082` | `0.0527` | `0.185` |
| **`CD19`** | `206398_s_at` (`1`) | `SEM` | `11.5816` | `11.4262` | `-0.1554` | `0.1290` | `0.0950` | `0.185` |
| `CD19` | `206398_s_at` (`1`) | `Jurkat` (T-ALL) | `4.4711` | `4.3300` | `-0.1411` | `0.3873` | `0.519` | `0.720` |
| **`CD22`** | `204581_at, 217422_s_at, 220674_at, 38521_at` (`4`) | **`KOPN8`** | `8.3799` | `9.1159` | **`+0.7361`** | `0.1904` | `0.00450` | **`0.0300`** |
| `CD22` | (4 probes) | `REH` | `7.8302` | `7.7984` | `-0.0319` | `0.1540` | `0.707` | `0.785` |
| `CD22` | (4 probes) | `SEM` | `7.5897` | `7.4916` | `-0.0981` | `0.1903` | `0.378` | `0.582` |
| `CD22` | (4 probes) | `Jurkat` (T-ALL) | `4.3182` | `4.0769` | `-0.2413` | `0.1984` | `0.0931` | `0.185` |
| **`MS4A1`** | `210356_x_at, 217418_x_at, 228592_at, 228599_at` (`4`) | **`KOPN8`** | `7.2024` | `9.9982` | **`+2.7958`** | `0.3085` | `0.000366` | **`0.00732`** |
| `MS4A1` | (4 probes) | `REH` | `3.5155` | `3.4593` | `-0.0561` | `0.2548` | `0.689` | `0.785` |
| `MS4A1` | (4 probes) | `SEM` | `6.1089` | `6.0301` | `-0.0788` | `0.3334` | `0.669` | `0.785` |
| `MS4A1` | (4 probes) | `Jurkat` (T-ALL) | `3.3979` | `3.2457` | `-0.1521` | `0.1914` | `0.210` | `0.350` |
| **`CD33`** | `206120_at` (`1`) | `KOPN8` | `7.5768` | `7.4067` | `-0.1701` | `0.1287` | `0.0774` | `0.185` |
| `CD33` | `206120_at` (`1`) | `REH` | `5.2120` | `5.1792` | `-0.0328` | `0.3552` | `0.865` | `0.865` |
| **`CD33`** | `206120_at` (`1`) | **`SEM`** | `6.9176` | `6.2903` | **`-0.6273`** | `0.1053` | `0.00127` | **`0.0127`** |
| `CD33` | `206120_at` (`1`) | `Jurkat` (T-ALL) | `4.8092` | `4.4139` | `-0.3953` | `0.1651` | `0.0173` | `0.0866` |
| `CD276` | `1552914_a_at, 1559583_at, 224859_at` (`3`) | `KOPN8` | `4.4789` | `4.1945` | `-0.2844` | `0.2010` | `0.0662` | `0.185` |
| `CD276` | (3 probes) | `REH` | `4.3276` | `4.0155` | `-0.3121` | `0.2394` | `0.0799` | `0.185` |
| `CD276` | (3 probes) | `SEM` | `4.3409` | `4.1355` | `-0.2055` | `0.1762` | `0.102` | `0.185` |
| `CD276` | (3 probes) | `Jurkat` (T-ALL) | `4.1274` | `4.1435` | `+0.0161` | `0.1220` | `0.808` | `0.851` |

### Probe-Selection Sensitivity Cross-Check vs Existing Phase 5 Parquet (`KOPN8`)
- `CD19` (1 probe): Series Matrix `+0.0330` (`p=0.5401`) == Phase 5 parquet `+0.0330` (`p=0.5401`).
- `CD22` (4 probes): median `+0.7361` (`p=0.00450`) vs Phase 5 parquet (`max-mean`/selected probe) `+0.8316` (`p=2.89e-04`) — concordant.
- `MS4A1` (4 probes): median `+2.7958` (`p=3.66e-04`) vs Phase 5 parquet `+2.7414` (`p=8.93e-05`) — strongly concordant.
- `CD276` (3 probes, low signal near background): median `-0.2844` (`p=0.0662`) vs Phase 5 parquet `-0.2033` (`p=0.0378`) — illustrates borderline probe sensitivity near background intensity (`1559583_at` mean `2.76` vs `224859_at` mean `5.96`).

### Reproducibility & Limitations (`GSE78234`)
- **Fully reproducible** from the locally cached `9.80 MB` RMA Series Matrix + `GPL570.annot.gz`.
- **Does NOT show `CD19` restoration:** Panobinostat produces **no significant `CD19` mRNA increase** in `KOPN8`, `REH`, or `SEM` (`FDR >= 0.185`), though it **strongly elevates `MS4A1` (`CD20`)** and moderately elevates **`CD22`** in `KOPN8` (`t(11;19)` MLL-r) specifically — not across `REH` or `SEM`!
- **Lineage & platform limits:** Microarray intensities (no splicing/intron retention, no counts), 24 h single dose (`5 nM`), zero protein/surface data, and `Jurkat` (`T-ALL`) must remain separated from B-ALL analyses.

---

## 3. `GSE272398` — `ZNF217` Knockout in `KOPN-8` (Phase 16 Carryover + `CD33` Addition)

### Design, Files & Identifiers (Verified in Phase 16 + `CD33` Check Today)
- **Publication:** `Theranostics` (2025), `PMID: 40093906` | **BioProject:** `PRJNA1136576`
- **Assay / Build:** **Bulk poly(A)+ RNA-seq** (`GPL24676`, `Illumina NovaSeq 6000`), `hg38` / `GENCODE v37` (`STAR v2.7.2b` + `RSEM v1.3.3`).
- **Context & Samples (`6` total):** human `KOPN-8` B-ALL (`t(11;19)(q23;p13)`): `2` WT `sgScramble` (`GSM8399983`, `GSM8399984`) and `4` `sgZNF217` KO (`2` sgRNAs x `2` biological replicates: `GSM8399985`–`GSM8399988`; processed labels `1164` and `833`, exact `#1/#2` mapping unstated in GEO text).
- **Files:** `GSE272398_genes.RSEM.counts.tsv.gz` (`0.46 MB`, `60,651` rows, versioned Ensembl IDs only), two DESeq2 tables (`1.32 MB` and `1.27 MB`, include `GeneName` HGNC symbols), raw FASTQs `18.75 GB` SI (`17.47 GiB`, **NOT downloaded**).

### Complete 5-Antigen Table (Including Newly Verified `CD33`)

| Gene | Ensembl ID (`GENCODE v37`) | RSEM Counts (`1164_r1/r2`, `833_r1/r2`, `Scr_r1/r2`) | `sgZNF217-1164` vs `sgScramble` (`log2FC`, `padj`) | `sgZNF217-833` vs `sgScramble` (`log2FC`, `padj`) |
|---|---|---|---|---|
| **`CD19`** | `ENSG00000177455.15` | `1364, 1548, 1699, 1533, 1406, 1260` | `-0.0587`, `padj=0.889` (`bm=1386.3`) | `+0.0775`, `padj=0.899` (`bm=1462.4`) |
| `CD22` | `ENSG00000012124.17` | `2282, 2658, 2940, 2800, 2591, 2299` | `-0.1682`, `padj=0.0712` (`bm=2448.4`) | `+0.0423`, `padj=0.993` (`bm=2639.1`) |
| **`MS4A1` (`CD20`)** | `ENSG00000156738.18` | `17, 26, 16, 18, 96, 86` | **`-2.1212`, `padj=1.67e-06`** (`bm=58.3`) | **`-2.4552`, `padj=1.06e-07`** (`bm=56.3`) |
| **`CD33`** | `ENSG00000105383.15` | `489, 527, 648, 570, 525, 511` | `-0.1777`, `padj=0.445` (`bm=512.6`) | `+0.0307`, `padj=0.993` (`bm=559.9`) |
| `CD276` | `ENSG00000103855.18` | `0, 0, 0, 0, 0, 0` | Filtered (zero counts) | Filtered (zero counts) |

- **Reproducibility:** Fully reproducible from processed `RSEM` + `DESeq2` files (`3.05 MB` total).
- **Limitations:** `1` perturbation gene only (`ZNF217`), RNA-only (no protein/surface measurements), `ZNF217` mRNA itself persists (`+0.31` / `+0.06` log2FC), and `CD276` is completely absent (`0` counts).

---

## 4. Synthesis & Recommended Next Step

1. **External Validation / Reference Layer (Use A):**
   - **Strongest drug-response contrast in hand:** `GSE78234` (`n=4` paired reps, locally cached) shows context-specific **non-CD19** modulation in `KOPN8` (`MS4A1` `+2.80`, `CD22` `+0.74` log2 RMA) and `CD33` reduction in `SEM` (`-0.63`), with **zero** `CD19` RNA restoration across all 3 B-ALL lines.
   - **Second drug-response comparator:** `GSE214319` (`n=2` vs `2` VST-only) cautions that **dexamethasone decreases `CD19` and `CD22` RNA in steroid-sensitive `REH-GCR`** (and `CD22` in `NALM6`), though small `n=2` power and missing raw counts require caution.
   - **Single-gene KO comparator:** `GSE272398` (`KOPN-8`, `n=2` per sgRNA) shows `ZNF217` KO leaves `CD19` and `CD33` unchanged while sharply reducing `MS4A1` (`CD20`) RNA.
   - **Keep all three strictly separated by modality** (Affymetrix RMA vs DESeq2 VST vs RSEM/DESeq2 counts) — do not pool or compare raw magnitudes across platforms.
2. **CellGemma `ExpressionDecoder` Training (Use B):**
   - **Strictly unsupported** for all three datasets (1 drug or 1 KO gene each; mixed modalities; bulk/microarray rather than large-scale multi-perturbation single-cell screens).
   - **Zero existing decoders (`0 / 13`) are B-ALL-compatible**; keep `evaluate_phase9_ball_prediction_eligibility_gate()` fail-closed.
3. **Recommended Next Step:**
   - Do **not** alter `decoder_registry.py`, `inference_engine.py`, or eligibility gates based on these three datasets.
   - Optionally register `GSE214319` (VST-only caveated) and `GSE272398` (RSEM/DESeq2) into `data/registry/` strictly as **modality-separated external RNA comparators** — while continuing to search for a genuinely large-scale multi-perturbation human B-ALL Perturb-seq or high-throughput drug screen (dozens–hundreds of perturbations) if decoder training is pursued later.
