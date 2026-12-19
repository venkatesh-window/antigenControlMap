# Dataset Integration Report — Phase 14

**Project:** CellGemma Antigen Control Map  
**Registry Files:** `data/dataset_registry.yaml`, `data/registry/phase14_dataset_registry.csv`, `data/registry/phase14_dataset_registry.json`  
**Total Datasets Cataloged:** 27 (`22 ANALYSED`, `4 BLOCKED`, `1 ACCESS_VERIFIED`)  
**Total Budget:** INR 0 (open-access public data only)

## 1. Executive Summary

Phase 14 audited and harmonized 27 public dataset records spanning Phases 0–14 under strict separation of `sample_count`, `patient_count`, and `cell_count`, plus explicit `dataset_role` tagging so secondary CAR-T T-cell immune-product datasets (`GSE235760`, `GSE197215`) are never mixed with leukemic tumor antigen expression.

- **ANALYSED (22):** Newly integrated or expanded in Phase 14 (`GSE153697`, `GSE176418`, `MENDELEY_X6KKJP7XYV`, `GSE225755`, `GSE225752`, `GSE225754`, `GSE235760`, `GTEX_V8`, `CHEMBL_REST_V35`) plus all 13 previously analysed Phase 2–13 datasets (`GSE191007`, `GSE153670`, `GSE302493`, `DEPMAP_24Q4_PUBLIC`, `CCLE_PROTEOMICS_2020`, `PXD016800`, `HPA_ANTIGEN_PANEL`, `GSE212591`, `GSE221273`, `GSE78234`, `GSE34880`, `GSE283984`, `TAHOE_100M`).
- **ACCESS_VERIFIED (1):** `GSE197215` (CAR-T infusion product CITE-seq metadata verified via `GSE197215_family.soft.txt`; 4 Seurat `.rds.gz` objects ~1.01 GB each skipped cleanly to avoid ~4 GB unnecessary R-binary downloads).
- **BLOCKED (4):** `CYTOBANK_121064`, `CYTOBANK_121078`, `CYTOBANK_121091` (HTTP 302 redirect to `https://community.cytobank.org/cytobank/login`), and `DRUGBANK_PUBLIC` (academic registration required for bulk XML). Zero blocked datasets were fabricated or scraped past login gates.

## 2. Priority Phase 14 Datasets — Verified Structure & Counts

| Accession | Dataset Role | Assay Type | Sample Count | Patient Count | Cell Count | Status | Key Caveat |
| --- | --- | --- | ---: | ---: | ---: | --- | --- |
| `GSE153697` | `primary_cart_tumor` | 10x scRNA-seq + HTO demux | 2 | 1 | 2,919 | `ANALYSED` | Single patient (`n=1`); gene-count matrix lacks intron/junction reads |
| `GSE176418` | `primary_cart_tumor` | SMART-seq2 scRNA + scATAC | 973 | 0 | 973 | `ANALYSED` | NALM-6 cell line (`728` RNA + `245` ATAC cells; 0 patients; 0 ctrl ATAC cells) |
| `MENDELEY_X6KKJP7XYV` | `primary_cart_tumor` | BD Rhapsody WTA + AbSeq (pAbO) | 10 | 7 | 35,716 (32,973 singlets) | `ANALYSED` | 3 paired pre/relapse patients; NO `CD22` AbSeq epitope |
| `GSE225755` | `primary_cart_tumor` | SuperSeries (`GSE225754` + `GSE225752`) | 24 | 0 | N/A (bulk) | `ANALYSED` | 3 B-ALL lines (`NALM6`, `REH`, `SUP-B15`); 4.95 GB bigWigs skipped |
| `GSE225752` | `primary_cart_tumor` | Bulk ATAC-seq (`narrowPeak.gz`) | 12 | 0 | N/A (bulk) | `ANALYSED` | 12/12 `narrowPeak.gz` files (~51 MB total); accessibility != direct TF binding |
| `GSE225754` | `primary_cart_tumor` | Bulk RNA-seq (`log2` expression) | 12 | 0 | N/A (bulk) | `ANALYSED` | `shIKZF1` vs WT (`n=3` lines; 2 reps each); RNA only |
| `GSE235760` | `secondary_cart_product_immune` | 10x scRNA-seq + scTCR-seq | 40 | 5 | 52,499 (20 RNA MTX libs) | `ANALYSED` | CAR-T T cells ONLY; strictly isolated from tumor expression |
| `GSE197215` | `secondary_cart_product_immune` | scRNA-seq + CITE-seq (Seurat RDS) | 120 | N/A | N/A | `ACCESS_VERIFIED` | Metadata only; 4x ~1 GB RDS skipped |
| `GTEX_V8` | `supporting_reference` | Bulk RNA-seq median TPM (API v2) | 54 tissues | N/A | N/A | `ANALYSED` | Healthy post-mortem tissues (22/22 genes, 1,188 rows); RNA only |
| `CHEMBL_REST_V35` | `supporting_reference` | Curated MoA / phase / SMILES | 16 drugs | N/A | N/A | `ANALYSED` | 24 target-action rows; MoA binding != CD19 restoration |

## 3. Dataset-Specific Integration Findings

### 3.1 `GSE153697` — Longitudinal Pre/Post-CAR-T Single-Patient Relapse
- Source: Rabilloud T et al., *Nat Commun* 2021 (`PMID:33558546`). Normalized matrix (`GSE153697_filtered_normalized_expression_matrix.tsv.gz`, 56.16 MB) integrated alongside cached raw counts and cell metadata (`17,516` genes × `2,919` cells).
- Four FACS/hash-sorted populations recovered: `T1-CD19pos` (`1,189` cells), `T1-CD19neg` (`524` pre-existing), `T2-CD19pos` (`442`), `T2-CD19neg` (`764` relapse).
- **Intron-retention audit:** `intron_retention_features_in_matrix = 0`. Gene-level count matrices do not contain intron or splice-junction features; quantifying CD19 intron retention requires raw FASTQ/BAM reprocessing from SRA (`PRJNA643723`).
- All cell-level Mann-Whitney p-values and Cliff's delta values are strictly labeled `SINGLE_PATIENT_DESCRIPTIVE_ONLY (n=1 patient; cells are NOT independent patients)`.

### 3.2 `GSE176418` — NALM-6 CAR-T Co-Culture scRNA + scATAC
- Source: Knoechel Lab (`PMID:35759797`). `973` GSMs correspond to individual cells, **not** patients (`patient_count = 0`).
- RNA: `728` SMART-seq2 cells (`495` CAR-T co-culture, `233` uninfected T-cell control; `32,257` genes).
- ATAC: `63,045` peak coordinates × `245` cells (`GSE176418_052721_countmatrix_scATACseq.csv.gz`, 6.31 MB). **All `245/245` cells in the processed scATAC matrix are CAR-T co-culture (`n_ctrl_cells_detected = 0`)**, so ATAC fold-changes (`log2fc_atac_cart_vs_ctrl`) remain `NaN` rather than fabricated.
- Cell-level p-values are suppressed to prevent pseudoreplication (`1` co-culture dish per arm).

### 3.3 `MENDELEY_X6KKJP7XYV` — Domizi et al. (2025) Primary B-ALL CITE-seq
- Source: Mendeley Data DOI `10.17632/x6kkjp7xyv.1` (companion to *Nat Commun* 2025, `doi:10.1038/s41467-025-58868-2`).
- Note on API quirk: `api/datasets/x6kkjp7xyv?version=1` returned empty files; querying `https://data.mendeley.com/public-api/datasets/x6kkjp7xyv` exposed all 6 files (`3` sample-tag CSVs + `3` RSEC molecules-per-cell CSVs totaling ~1.93 GB), all downloaded and SHA-256 verified.
- Singlets retained after excluding Multiplet/Undetermined droplets: **`32,973` singlet cells** across 3 cartridges.
- Exact AbSeq (`pAbO`) surface epitopes verified from RSEC headers (**8 epitopes**): `CD127|IL7R|AHS0028|pAbO`, `CD19|CD19|AHS0161|pAbO`, `CD20|MS4A1|AHS0008|pAbO`, `CD24|CD24|AHS0042|pAbO`, `CD34|CD34|AHS0061|pAbO`, `CD38|CD38|AHS0022|pAbO`, `CD45|PTPRC|AHS0040|pAbO`, `IgM|IGHM|AHS0198|pAbO`. **No `CD22` AbSeq epitope exists** in this panel.
- Paired longitudinal primary patients: `CHP105`/`CHP105R`, `CHP136`/`CHP136R`, `UP29B`/`UP29BR` (plus unpaired `CHP147`, `CHP160`, `CHP6008` and healthy bone-marrow bridge `BM17492` replicated in all 3 cartridges).

### 3.4 `GSE225755` (`GSE225752` ATAC + `GSE225754` RNA) — IKAROS 2025 SuperSeries
- Source: Domizi P et al., *Nat Commun* 2025 (`PMID:40268897`).
- Downloaded 12/12 `GSE225752` `narrowPeak.gz` files (`4.0–4.6 MB` each; `NALM6`, `REH`, `SUP-B15`, WT vs `shIKZF1`, 2 reps each) and intentionally skipped the 4.95 GB raw bigWig tar archive.
- Peak signals intersected against GRCh38/hg38 TSS coordinates retrieved from GTEx v2 (`±2 kb` promoter and `±25 kb` cis window) across 22 panel genes (`66` cell-line records) and joined with `GSE225754` bulk RNA-seq.

### 3.5 `GSE235760` — Secondary CAR-T Product Immune Context
- Source: Guerrero Murillo M et al., `PMID:39471818`. `GSE235760_RAW.tar` (191.66 MB) unpacked to 20 scRNA MTX libraries across 5 patients (`infusion` vs `peak`; `CARTpos` vs `CARTneg`; `52,499` T cells).
- `CD19` mean log1p CP10k across all 20 libraries is `0.0000–0.0008` and `PAX5` is `0.0000–0.0004`, confirming T-cell identity and zero tumor blast contamination. Stored exclusively in `reports/phase14/gse235760_cart_product_immune_context.csv`.

### 3.6 `GTEx v8` & `ChEMBL` Open REST APIs
- **GTEx v8 (`gtex_v8`, GENCODE v26):** Live resolution of `22/22` gene symbols via `/api/v2/reference/gene?geneId={sym}&gencodeVersion=v26` yielding `1,188` median-TPM rows across `54` normal human tissues (3 lymphoid/EBV excluded when counting `51` non-lymphoid tissues).
- **ChEMBL REST API:** `16/16` priority drugs resolved to canonical SMILES, `max_phase`, ChEMBL IDs, and `24` target-action rows (`reports/phase14/chembl_phase14_moa.csv`). Notably, `PANOBINOSTAT`, `TUCIDINOSTAT`, `TAZEMETOSTAT`, and `INGENOL MEBUTATE` had blank curated `mechanism_of_action` entries in the ChEMBL `/mechanism` query (`Unknown` or empty), preserved verbatim without manual invention.

## 4. Blocked & Quarantined Resources

| Identifier | Status | Exact Verified Reason |
| --- | --- | --- |
| `CYTOBANK_121064` | `BLOCKED` | HTTP 302 redirect to `https://community.cytobank.org/cytobank/login` |
| `CYTOBANK_121078` | `BLOCKED` | HTTP 302 redirect to `https://community.cytobank.org/cytobank/login` |
| `CYTOBANK_121091` | `BLOCKED` | HTTP 302 redirect to `https://community.cytobank.org/cytobank/login` |
| `DRUGBANK_PUBLIC` | `BLOCKED` | Academic registration required for full XML download |
| `GSE169152` | Excluded (Phase 6/14 leakage audit) | 98.8% corrupted decimals in processed matrix |
