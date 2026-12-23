# Phase 24: Actual `NALM6` CROP-seq RDS Integrity Validation (`cropseq_nalm6.rds`)

> [!IMPORTANT]
> **FINAL VERDICT: `USABLE_FOR_LIMITED_STAGE2_POC`** (strictly limited Stage 2 proof-of-concept **only** — NOT a generalizable B-ALL CellGemma decoder, NOT `is_b_all_matched=True`, zero training or GPU inference executed in Phase 24).

- **Generated UTC:** `2026-12-20T05:40:29Z`
- **Source File:** `data/raw/cropseq_nalm6.rds` (read-only; never modified or overwritten)
- **Exact File Size:** `909,186,356` bytes (`867.07` MiB / `909.19` MB)
- **SHA-256:** `c9cedcba1a47bd0e967e9b8c127f854af8b47c7ea8189fc7e56754dbcc135ad2`
- **MD5:** `dd22c17eadfe2132648fbaab12794d7c` *(Synapse server-side MD5 check: skipped — local silent auth unavailable)*
- **Parser:** Pure-Python streaming R RDS v3 XDR reader (`src/validation/phase24_nalm6_rds_audit.py`), `32.92s`, uncompressed bytes read `3,638,330,117` (`eof_clean=False`)

---

## 1. Executive Summary (Direct Answers)

1. **Is the RDS readable?** **YES.** Valid gzip R RDS v3 XDR (`Seurat` S4 object written by R `4.3.2`, min R `3.5.0`, `UTF-8`). Note trailing slot status: `Parsed core @assays and @meta.data completely; stopped in trailing slot: ValueError: Unhandled R SEXPTYPE=5 flags=0x5 at offset 3638330117 path=$@attr.commands[1]@attr.params[5]`.
2. **Actual cell & gene counts:** **`29,307` cells × `21,501` genes** (`RNA@counts`, `dgCMatrix`, `131,515,447` non-zero entries; `0` NaN, `0` Inf, `0` negative, **`is_raw_integer_counts=True`**).
3. **Are `noNK` monoculture data intact?** **YES** — **`13,881` `CROPseq_NALM6_noNK` cells** are present inside the compiled Synapse `.rds` (recovering the missing/corrupted ArrayExpress `E-MTAB-13204` `noNK` upload!), with **`0` missing sgRNA labels** and **`CROPseq_NALM6_noNK_` underscore-separated prefixes intact (`True`)**.
4. **Are sgRNA assignments reliable?** All **`17 / 17` expected target genes** and **`57` distinct sgRNA labels** (including all `6` `sgCtrl.1–6` non-targeting controls) are present with **`0` duplicate matrix barcodes**, **`0` duplicate metadata row names**, and **`exact_mat_vs_meta_rnames=True`**. (See Section 4 for target-gene self-knockdown RNA QC inside `noNK`!)
5. **Lineage authenticity (no `MM1S` swap in `noNK`):** In `CROPseq_NALM6_noNK`, all 5 B-ALL markers are strongly expressed (`CD19` `72.71%`, `PAX5` `84.81%`, `CD79A` `76.05%`, `VPREB1` `99.96%`, `DNTT` `87.04%`; `SingleR HPCA: Pro-B_cell_CD34+` = `13,881 / 13,881`) while canonical myeloma markers `SDC1` (`2.92%`) and `PRDM1` (`0.81%`) are near zero. Although `XBP1` (`98.29%`) and `MZB1` (`97.67%`) are high, **DepMap `24Q4` confirms both are natively high in `NALM-6` (`XBP1=8.330`, `MZB1=7.629` vs `MM1-S` `9.352`, `10.032` `log2(TPM+1)`), whereas `CD19=0.000`, `PAX5=0.189`, `DNTT=0.000`, `SDC1=8.088`, and `PRDM1=6.636` in `MM1-S`!** That rules out an `MM1S` swap.
6. **Limited Stage 2 PoC eligibility:** **`True`** — strictly caveated to `1` pooled 10x lane per condition (no biological replicate lanes; `3` sgRNAs per gene are NOT independent biological replicates), `17` NK-evasion target genes only (omits `PAX5`/`EBF1`/`ZNF143`/`NUDT21`/`SRSF3`/`ZNF217` perturbations; includes `SPPL3`), and Stage 1 remains un-adapted to B-ALL.

---

## 2. Object Structure & Assay Integrity

- **Top-level Seurat slots observed:** `['assays', 'meta.data', 'active.assay', 'active.ident', 'graphs', 'neighbors', 'reductions', 'images', 'project.name', 'misc', 'version', 'commands']`
- **`assays$RNA` slots:** `{"counts": {"type": "S4", "class": ["dgCMatrix"]}, "data": {"type": "S4", "class": ["dgCMatrix"]}, "scale.data": "{'length': 55800528, 'n_nan': 0, 'n_inf': 0, 'n_negative': 34750617, 'n_exact_in", "key": {"type": "list", "len": 1, "sample": ["rna_"]}, "assay.orig": "\u0001NULL\u0001", "var.features": {"type": "STR_SKIPPED", "summary": "(1904, ['HIST1H4C', 'CENPF', 'UBE2C', 'CCNB1', 'TOP2A'])"}, "meta.features": {"type": "list", "len": 5, "sample": ["('REAL_SKIPPED', 21501)", "('REAL_SKIPPED', 21501)", "('REAL_SKIPPED', 21501)"]}, "misc": {"type": "list", "len": 0, "sample": []}, "class": {"type": "list", "len": 1, "sample": ["Assay"]}}`
- **`meta.data` columns (`43`):** `['orig.ident', 'nCount_RNA', 'nFeature_RNA', 'percent.mt', 'percent.ribo', 'percent.cycle', 'barcode', 'singler_hpca_pred', 'singler_blueprint_pred', 'cxds_doublet_score', 'bcds_doublet_score', 'hybrid_doublet_score', 'cxds_doublet_score_norm', 'bcds_doublet_score_norm', 'RNA_snn_res.0.1', 'RNA_snn_res.0.2', 'RNA_snn_res.0.3', 'RNA_snn_res.0.4', 'RNA_snn_res.0.5', 'RNA_snn_res.0.6', 'RNA_snn_res.0.7', 'RNA_snn_res.0.8', 'RNA_snn_res.0.9', 'RNA_snn_res.1', 'RNA_snn_res.1.2', 'RNA_snn_res.1.4', 'RNA_snn_res.1.6', 'RNA_snn_res.1.8', 'RNA_snn_res.2', 'RNA_snn_res.2.5', 'RNA_snn_res.3', 'seurat_clusters', 'cluster', 'status', 'gene', 'sgrna_name', 'gene2', 'sgrna_name2', 'cell_doublet', 'S.Score', 'G2M.Score', 'Phase', 'old.ident']`
- **`RNA@counts` raw integer check:** `nnz=131,515,447`, `n_nan=0`, `n_inf=0`, `n_negative=0`, `n_non_integer=0`, `min=1.0`, `max=2097.0`, **`is_raw_integer_counts=True`**
- **`RNA@data` summary:** `{"class": ["dgCMatrix"], "dim": [21501, 29307], "x_summary": {"length": 131515447, "n_nan": 0, "n_inf": 0, "n_negative": 0, "n_exact_integers": 0, "min_finite": 0.080972, "max_finite": 6.373085, "sample_first_5": [0.560302, 0.917252, 1.387496, 1.559409, 0.917252]}, "nnz": 131515447, "has_dimnames": true}`
- **`RNA@scale.data` summary:** `{"dim": [1904, 29307], "values_summary": {"length": 55800528, "n_nan": 0, "n_inf": 0, "n_negative": 34750617, "n_exact_integers": 1879, "min_finite": -19.778672, "max_finite": 10.0, "sample_first_5": [-0.69901, -0.609022, -0.49503, -0.009368, -0.321605]}}`
- **Barcode alignment:** `mat_vs_meta_row_names_exact=True`, `mat_vs_meta_barcode_col_exact=True`, `prefix_matches_orig_ident=True`, `nonk_has_underscore_prefix=True`, `dup_mat_barcodes=0`, `dup_meta_row_names=0`
- **`status` value counts:** `{'single': 29307}`
- **`cell_doublet` value counts:** `{'singlet': 29307}`
- **Priority gene coverage (`17/17` check):** `17/17` present (`missing=[]`)

---

## 3. Cell Counts & Condition Labels (Strictly Separated)

| condition | n_cells | pct_of_total_cells | prefix_underscore_valid | n_missing_gene_label | n_missing_sgrna_label | n_status_single | n_control_nt_cells | n_perturbed_cells | n_unique_target_genes_excl_ctrl | n_unique_sgrnas | median_umi_per_cell | median_features_per_cell | median_percent_mt | singler_hpca_top3 | singler_blueprint_top3 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CROPseq_NALM6_noNK | 13881 | 47.36 | 13881 | 0 | 0 | 13881 | 1706 | 12175 | 17 | 57 | 18789.0 | 4056.0 | 7.096 | Pro-B_cell_CD34+:13881 | MEP:8264; GMP:2923; Erythrocytes:2452 |
| CROPseq_NALM6_NK1_1_16 | 10561 | 36.04 | 10561 | 0 | 0 | 10561 | 1308 | 9253 | 17 | 57 | 23463.0 | 4528.0 | 7.885 | Pro-B_cell_CD34+:10560; NK_cell:IL2:1 | MEP:6985; GMP:1844; Erythrocytes:1657 |
| CROPseq_NALM6_NK1_1_4 | 4865 | 16.6 | 4865 | 0 | 0 | 4865 | 524 | 4341 | 17 | 57 | 35853.0 | 5501.0 | 8.202 | Pro-B_cell_CD34+:4865 | MEP:2998; Erythrocytes:1077; GMP:761 |

*Comparison against ArrayExpress `E-MTAB-13204`:* ArrayExpress pre-QC `NK1_1_16` had `16,516` barcodes and `NK1_1_4` had `16,149` barcodes (`33,538` unfiltered genes). After author QC/clustering/singlet filtering (`makeobject_nalm6.R`: `min.cells=3`, `min.features=200`, clusters `0,1,2,4,5`, `cell_doublet=='singlet' & status=='single'`), this compiled `.rds` retains `29,307` cells × `21,501` genes — **and restores the `noNK` monoculture lane that was corrupted on ArrayExpress FTP.**

---

## 4. Target Perturbations (`17` Genes), `6` Non-Targeting Controls & `noNK` Self-Knockdown Check

- **Expected library target genes present (`17 / 17`):** missing=`[]`, unexpected=`[]`
- **Expected library genes present in `RNA@counts` matrix (`16 / 17`):** missing=`['KIAA0922']` (verified HGNC alias `KIAA0922` -> `TMEM131L` [`ENSG00000121210`] present in matrix: **`True`**!)

### Per-Gene Counts Inside `CROPseq_NALM6_noNK` (Monoculture Only)

| gene | n_cells | n_distinct_sgrnas | is_non_targeting_control | per_sgrna_breakdown |
| --- | --- | --- | --- | --- |
| CASP8 | 683 | 3 | False | sgCASP8.1:249; sgCASP8.2:236; sgCASP8.3:198 |
| CHD7 | 330 | 3 | False | sgCHD7.1:161; sgCHD7.2:118; sgCHD7.3:51 |
| CMIP | 480 | 3 | False | sgCMIP.1:166; sgCMIP.2:144; sgCMIP.3:170 |
| Control | 1706 | 6 | True | sgCtrl.1:288; sgCtrl.2:293; sgCtrl.3:245; sgCtrl.4:298; sgCtrl.5:251; sgCtrl.6:331 |
| FADD | 654 | 3 | False | sgFADD.4:241; sgFADD.5:167; sgFADD.6:246 |
| HMG20A | 883 | 3 | False | sgHMG20A.1:287; sgHMG20A.2:243; sgHMG20A.3:353 |
| IFNGR2 | 904 | 3 | False | sgIFNGR2.1:273; sgIFNGR2.2:308; sgIFNGR2.3:323 |
| JAK1 | 785 | 3 | False | sgJAK1.1:292; sgJAK1.2:317; sgJAK1.3:176 |
| JAK2 | 665 | 3 | False | sgJAK2.1:204; sgJAK2.2:247; sgJAK2.3:214 |
| KIAA0922 | 868 | 3 | False | sgKIAA0922.1:234; sgKIAA0922.2:320; sgKIAA0922.3:314 |
| KLF16 | 906 | 3 | False | sgKLF16.1:275; sgKLF16.2:352; sgKLF16.3:279 |
| PRKCQ | 731 | 3 | False | sgPRKCQ.1:208; sgPRKCQ.2:237; sgPRKCQ.3:286 |
| RAPGEF6 | 813 | 3 | False | sgRAPGEF6.1:242; sgRAPGEF6.2:236; sgRAPGEF6.3:335 |
| RFXAP | 680 | 3 | False | sgRFXAP.1:218; sgRFXAP.2:256; sgRFXAP.3:206 |
| SPN | 731 | 3 | False | sgSPN.1:233; sgSPN.2:259; sgSPN.3:239 |
| SPPL3 | 597 | 3 | False | sgSPPL3.1:159; sgSPPL3.2:175; sgSPPL3.4:263 |
| STAT1 | 608 | 3 | False | sgSTAT1.1:196; sgSTAT1.2:224; sgSTAT1.3:188 |
| ZC3H11A | 857 | 3 | False | sgZC3H11A.1:303; sgZC3H11A.2:244; sgZC3H11A.3:310 |

### All `6` Non-Targeting Control sgRNAs Across Conditions

| sgrna_name | condition | n_cells |
| --- | --- | --- |
| sgCtrl.1 | CROPseq_NALM6_noNK | 288 |
| sgCtrl.1 | CROPseq_NALM6_NK1_1_16 | 228 |
| sgCtrl.1 | CROPseq_NALM6_NK1_1_4 | 102 |
| sgCtrl.2 | CROPseq_NALM6_noNK | 293 |
| sgCtrl.2 | CROPseq_NALM6_NK1_1_16 | 218 |
| sgCtrl.2 | CROPseq_NALM6_NK1_1_4 | 88 |
| sgCtrl.3 | CROPseq_NALM6_noNK | 245 |
| sgCtrl.3 | CROPseq_NALM6_NK1_1_16 | 201 |
| sgCtrl.3 | CROPseq_NALM6_NK1_1_4 | 81 |
| sgCtrl.4 | CROPseq_NALM6_noNK | 298 |
| sgCtrl.4 | CROPseq_NALM6_NK1_1_16 | 224 |
| sgCtrl.4 | CROPseq_NALM6_NK1_1_4 | 80 |
| sgCtrl.5 | CROPseq_NALM6_noNK | 251 |
| sgCtrl.5 | CROPseq_NALM6_NK1_1_16 | 185 |
| sgCtrl.5 | CROPseq_NALM6_NK1_1_4 | 78 |
| sgCtrl.6 | CROPseq_NALM6_noNK | 331 |
| sgCtrl.6 | CROPseq_NALM6_NK1_1_16 | 252 |
| sgCtrl.6 | CROPseq_NALM6_NK1_1_4 | 95 |

### Target-Gene Own-mRNA Check in `noNK` (KO vs `Control` NT, `10k + log1p`)

| gene | n_ctrl_noNK | n_ko_noNK | ctrl_mean_10k_log1p | ko_mean_10k_log1p | delta_10k_log1p |
| --- | --- | --- | --- | --- | --- |
| CASP8 | 1706 | 683 | 0.2112 | 0.1926 | -0.0186 |
| CHD7 | 1706 | 330 | 0.5312 | 0.3865 | -0.1447 |
| CMIP | 1706 | 480 | 0.2805 | 0.1948 | -0.0857 |
| FADD | 1706 | 654 | 0.1262 | 0.1182 | -0.0079 |
| HMG20A | 1706 | 883 | 0.1086 | 0.0915 | -0.0172 |
| IFNGR2 | 1706 | 904 | 0.0 | 0.0 | 0.0 |
| JAK1 | 1706 | 785 | 0.5245 | 0.3829 | -0.1417 |
| JAK2 | 1706 | 665 | 0.0391 | 0.0255 | -0.0136 |
| KLF16 | 1706 | 906 | 0.1715 | 0.2491 | 0.0777 |
| PRKCQ | 1706 | 731 | 0.0168 | 0.0112 | -0.0055 |
| RAPGEF6 | 1706 | 813 | 0.0782 | 0.0624 | -0.0158 |
| RFXAP | 1706 | 680 | 0.223 | 0.1399 | -0.0831 |
| SPN | 1706 | 731 | 0.6324 | 0.5256 | -0.1068 |
| SPPL3 | 1706 | 597 | 0.1704 | 0.1897 | 0.0194 |
| STAT1 | 1706 | 608 | 0.1804 | 0.1429 | -0.0375 |
| ZC3H11A | 1706 | 857 | 0.0074 | 0.0035 | -0.0039 |

*Note:* CRISPR-Cas9 indels do not always trigger complete nonsense-mediated decay (NMD) of target mRNA, so modest or flat own-mRNA changes do not by themselves disprove protein KO — while clear negative `delta_10k_log1p` supports functional guide editing.

---

## 5. B-ALL Lineage vs Possible `MM1S` Myeloma Contamination (Per Condition)

| marker_group | gene_symbol | condition | present_in_matrix | n_cells | n_cells_nonzero | pct_cells_nonzero | mean_raw_umi | mean_10k_log1p |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| B_ALL_LINEAGE | CD19 | CROPseq_NALM6_noNK | True | 13881 | 10093 | 72.71 | 1.4715 | 0.4885 |
| B_ALL_LINEAGE | CD19 | CROPseq_NALM6_NK1_1_16 | True | 10561 | 8677 | 82.16 | 2.0274 | 0.539 |
| B_ALL_LINEAGE | CD19 | CROPseq_NALM6_NK1_1_4 | True | 4865 | 4489 | 92.27 | 3.2551 | 0.5796 |
| B_ALL_LINEAGE | PAX5 | CROPseq_NALM6_noNK | True | 13881 | 11773 | 84.81 | 2.3991 | 0.7076 |
| B_ALL_LINEAGE | PAX5 | CROPseq_NALM6_NK1_1_16 | True | 10561 | 9457 | 89.55 | 3.1879 | 0.7502 |
| B_ALL_LINEAGE | PAX5 | CROPseq_NALM6_NK1_1_4 | True | 4865 | 4639 | 95.35 | 4.8664 | 0.7677 |
| B_ALL_LINEAGE | CD79A | CROPseq_NALM6_noNK | True | 13881 | 10556 | 76.05 | 2.1262 | 0.6243 |
| B_ALL_LINEAGE | CD79A | CROPseq_NALM6_NK1_1_16 | True | 10561 | 9239 | 87.48 | 3.4028 | 0.7659 |
| B_ALL_LINEAGE | CD79A | CROPseq_NALM6_NK1_1_4 | True | 4865 | 4619 | 94.94 | 6.12 | 0.8788 |
| B_ALL_LINEAGE | VPREB1 | CROPseq_NALM6_noNK | True | 13881 | 13875 | 99.96 | 28.1557 | 2.6787 |
| B_ALL_LINEAGE | VPREB1 | CROPseq_NALM6_NK1_1_16 | True | 10561 | 10560 | 99.99 | 33.798 | 2.6442 |
| B_ALL_LINEAGE | VPREB1 | CROPseq_NALM6_NK1_1_4 | True | 4865 | 4865 | 100.0 | 49.3024 | 2.6014 |
| B_ALL_LINEAGE | DNTT | CROPseq_NALM6_noNK | True | 13881 | 12082 | 87.04 | 6.0192 | 1.1491 |
| B_ALL_LINEAGE | DNTT | CROPseq_NALM6_NK1_1_16 | True | 10561 | 8746 | 82.81 | 5.7204 | 0.9578 |
| B_ALL_LINEAGE | DNTT | CROPseq_NALM6_NK1_1_4 | True | 4865 | 4007 | 82.36 | 6.4134 | 0.7824 |
| MYELOMA_MM1S_CHECK | SDC1 | CROPseq_NALM6_noNK | True | 13881 | 405 | 2.92 | 0.0302 | 0.0124 |
| MYELOMA_MM1S_CHECK | SDC1 | CROPseq_NALM6_NK1_1_16 | True | 10561 | 351 | 3.32 | 0.035 | 0.012 |
| MYELOMA_MM1S_CHECK | SDC1 | CROPseq_NALM6_NK1_1_4 | True | 4865 | 149 | 3.06 | 0.0331 | 0.008 |
| MYELOMA_MM1S_CHECK | XBP1 | CROPseq_NALM6_noNK | True | 13881 | 13644 | 98.29 | 7.3621 | 1.4556 |
| MYELOMA_MM1S_CHECK | XBP1 | CROPseq_NALM6_NK1_1_16 | True | 10561 | 10496 | 99.38 | 9.6155 | 1.5074 |
| MYELOMA_MM1S_CHECK | XBP1 | CROPseq_NALM6_NK1_1_4 | True | 4865 | 4850 | 99.69 | 15.5936 | 1.5653 |
| MYELOMA_MM1S_CHECK | MZB1 | CROPseq_NALM6_noNK | True | 13881 | 13558 | 97.67 | 5.9874 | 1.3058 |
| MYELOMA_MM1S_CHECK | MZB1 | CROPseq_NALM6_NK1_1_16 | True | 10561 | 10431 | 98.77 | 7.7689 | 1.3481 |
| MYELOMA_MM1S_CHECK | MZB1 | CROPseq_NALM6_NK1_1_4 | True | 4865 | 4843 | 99.55 | 11.8631 | 1.3593 |
| MYELOMA_MM1S_CHECK | PRDM1 | CROPseq_NALM6_noNK | True | 13881 | 112 | 0.81 | 0.0084 | 0.0035 |
| MYELOMA_MM1S_CHECK | PRDM1 | CROPseq_NALM6_NK1_1_16 | True | 10561 | 119 | 1.13 | 0.0118 | 0.004 |
| MYELOMA_MM1S_CHECK | PRDM1 | CROPseq_NALM6_NK1_1_4 | True | 4865 | 133 | 2.73 | 0.0292 | 0.0068 |

---

## 6. Failed, Skipped, or Inconclusive Checks (Recorded Honestly)

- **Synapse server-side MD5 comparison:** Skipped honestly (`SynapseNoCredentialsError` on silent local login); local MD5 (`dd22c17eadfe2132648fbaab12794d7c`) and SHA-256 (`c9cedcba1a47bd0e967e9b8c127f854af8b47c7ea8189fc7e56754dbcc135ad2`) are recorded for manual verification against Synapse web UI (`syn53165493`).
- **Trailing `@commands` slot parsing:** `eof_clean=False` (Parsed core @assays and @meta.data completely; stopped in trailing slot: ValueError: Unhandled R SEXPTYPE=5 flags=0x5 at offset 3638330117 path=$@attr.commands[1]@attr.params[5]). All `@assays$RNA` (`counts`, `data`, `scale.data`) and `@meta.data` slots were parsed completely before `@commands`.
- **No independent biological replicate lanes:** Only `1` pooled 10x lane per condition (`noNK`, `NK1_1_16`, `NK1_1_4`). Multiple sgRNAs (`3`/gene) are guide-level technical/reagent replicates, **NOT** biological replicates.
- **No R/Seurat native runtime locally:** Parsed read-only via pure-Python streaming XDR reader (verified against Seurat class slots & `dgCMatrix` exact counts).
- **Out-of-scope scientific boundaries preserved:** No `CellGemma` training, no GPU inference, no `decoder_registry.py` / `inference_engine.py` / eligibility-gate modifications, and no NK + monoculture pooling.
