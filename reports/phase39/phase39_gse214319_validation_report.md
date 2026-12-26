# Phase 39 — `GSE214319` Public Raw RNA-seq Exploratory Validation Report

**Validation Mode:** **`EXPLORATORY_PUBLIC_DATASET_N2_LIMITATION`**  
**Dataset:** `GSE214319` (`GPL24676`, `dexamethasone` vs ethanol `vehicle`, `48 h`, `n=2` vs `n=2` biological replicates per cell line)  
**Standard Phase 38 Validation Relaxed:** **`False`** (`min_bio_reps_per_group = 3` explicitly rejected `NALM6`, `REH-WT`, and `REH-GCR`)  
**Prospective `Panobinostat` Validation:** **`False`** (completely separate drug/dataset; NOT written to `reports/phase38/runtime_real_run/`)  
**Source Immutability Verified:** **`True`** (all 6 repository input CSV/Parquet SHA-256 digests identical before and after execution)

---

## 1. Per-Cell-Line PyDESeq2 Execution Summary

| Cell Line | Design Formula | Input Genes | Tested (`>=10` counts) | Filtered Out | Sig (`padj<0.05`) | Fit Type | Bio Reps (`dex / veh`) | SHA-256 Verified | Run Manifest |
| --- | --- | ---: | ---: | ---: | ---: | --- | --- | :---: | :---: |
| **`NALM6`** | `~condition` | `39,376` | `19,784` | `19,592` | `7,517` | `parametric` | `2 / 2` | `True` | `15/15 OK` |
| **`REH-WT`** | `~condition` | `39,376` | `21,278` | `18,098` | `967` | `parametric` | `2 / 2` | `True` | `15/15 OK` |
| **`REH-GCR`** | `~condition` | `39,376` | `22,035` | `17,341` | `13,648` | `parametric` | `2 / 2` | `True` | `15/15 OK` |

*(Full per-line output directories reside locally under gitignored `data/processed/phase39_gse214319_exploratory/runs/<line>/`; compact comparison CSV/JSON and 6 PNG figures are archived in `reports/phase39/`.)*

**Expected `n=2` dispersion warning emitted by PyDESeq2 0.7.0:**  
> `UserWarning: As the residual degrees of freedom is less than 3, the distribution of log dispersions is especially asymmetric and likely to be poorly estimated by the MAD.`

This confirms mathematically why standard Phase 38 refuses `n=2` by default and why `GSE214319` remains strictly **exploratory**.

---

## 2. Exact Concordance vs Historical Phase 27 Stage B (`15/15` Rows)

Source CSV: [gse214319_phase38_vs_phase27_comparison.csv](gse214319_phase38_vs_phase27_comparison.csv)  
**Summary:** `all_evidence_labels_match_phase27 = True`, **`max_abs_diff_log2fc = 0.0`**, **`max_abs_diff_padj = 0.0`**.

| Cell Line | Target Antigen | Phase 38 `log2FC` | Phase 27 `log2FC` | `|Diff|` | Evidence Label | Exact Match | Surface Protein Status |
| --- | --- | ---: | ---: | ---: | --- | :---: | --- |
| `NALM6` | `CD19` | `+0.481804` | `+0.481804` | `0.0` | `RNA_UP` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `NALM6` | `CD22` | `-1.257702` | `-1.257702` | `0.0` | `RNA_DOWN` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `NALM6` | `MS4A1` | `+3.648231` | `+3.648231` | `0.0` | `RNA_UP` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `NALM6` | `CD33` | `+1.844019` | `+1.844019` | `0.0` | `RNA_UP` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `NALM6` | `CD276` | `NaN` | `NaN` | `—` | `LOW_COUNT_FILTERED` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `REH-WT` | `CD19` | `-0.106049` | `-0.106049` | `0.0` | `RNA_NO_SIGNIFICANT_CHANGE` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `REH-WT` | `CD22` | `+0.082461` | `+0.082461` | `0.0` | `RNA_NO_SIGNIFICANT_CHANGE` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `REH-WT` | `MS4A1` | `-0.750388` | `-0.750388` | `0.0` | `INSUFFICIENT_EVIDENCE` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `REH-WT` | `CD33` | `+0.005119` | `+0.005119` | `0.0` | `INSUFFICIENT_EVIDENCE` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `REH-WT` | `CD276` | `NaN` | `NaN` | `—` | `LOW_COUNT_FILTERED` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `REH-GCR` | `CD19` | `-2.425406` | `-2.425406` | `0.0` | `RNA_DOWN` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `REH-GCR` | `CD22` | `-2.493966` | `-2.493966` | `0.0` | `RNA_DOWN` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `REH-GCR` | `MS4A1` | `-0.916234` | `-0.916234` | `0.0` | `RNA_NO_SIGNIFICANT_CHANGE` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `REH-GCR` | `CD33` | `+2.186749` | `+2.186749` | `0.0` | `RNA_UP` | `True` | `NOT_MEASURED_BY_RNASEQ` |
| `REH-GCR` | `CD276` | `NaN` | `NaN` | `—` | `LOW_COUNT_FILTERED` | `True` | `NOT_MEASURED_BY_RNASEQ` |

---

## 3. Comparison With Frozen Phase 29 Evidence (Unchanged)

- `DIRECT::DEXAMETHASONE::CD33`: `queue`, **`0.120` (`LOW`)** — matches `NALM6` & `REH-GCR` `CD33` RNA UP tempered by `n=2` sublines + same-dataset `CD19`/`CD22` drop + missing safety panel flag.
- `DIRECT::DEXAMETHASONE::CD19` & `DIRECT::DEXAMETHASONE::CD22`: `watchlist`, **`0.0` (`LOW`)** — consistent with `REH-GCR` `CD19` (`-2.425`) and `CD22` (`-2.494`) RNA downregulation.
- `DIRECT::PANOBINOSTAT::CD22`: `queue`, **`0.355` (`MODERATE`)** — untouched; **not** validated by `GSE214319`.
- `DIRECT::PANOBINOSTAT::MS4A1`: `queue`, **`0.355` (`MODERATE`)** — untouched; **not** validated by `GSE214319`.
- Zero biological restoration or clinical efficacy is claimed from RNA-seq counts.
- Note on figure gene labels: `GSE214319` uses numeric Entrez IDs (`930`, `933`, etc.), so the Phase 38 volcano plot omits HGNC symbol overlays on Entrez-indexed matrices while `gse214319_phase38_vs_phase27_comparison.csv` maps every core-5 target cleanly via `gse214319_gene_mapping.csv`.
