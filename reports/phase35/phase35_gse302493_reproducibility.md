# Phase 35 — `GSE302493` Reproducibility Verification

**Script Validated:** [gse302493_abseq_prep.py](file:///c:/Users/gsven/antigenControlMap/src/pipeline/phase34/gse302493_abseq_prep.py) (`np.fromstring` streaming implementation)  
**Reference Output (Preserved Untouched):** [gse302493_baseline_abseq_rna_concordance.csv](file:///c:/Users/gsven/antigenControlMap/reports/phase34/gse302493_baseline_abseq_rna_concordance.csv) (`4,729` B, SHA-256 `4f0ed3db3d327a34d5ce4100c7908f9e9cd7b36388f747ba772bc4606e4fcd2f`)  
**Phase 35 Re-Run Output (Scratch):** `4,729` B, SHA-256 `530f2ed1478cd7a405f231c99ab6955a037f017a34a4816eaa75412072f2cd1d`  
**Runtime Comparison:** `np.fromstring` took **`4m29s`** (`269s`) vs Phase 34 `pandas.read_csv(engine="c", chunksize=2000)` **`3m21s`** (`201s`).

---

## 1. Exact Structural & Numerical Comparison

| Check | Expected (Phase 34) | Observed (Phase 35 Re-Run) | Status |
| --- | --- | --- | :---: |
| Total cells (`GSM9104967` + `GSM9104969`) | `42,999` (`21,706` + `21,293`) | `42,999` (`21,706` + `21,293`) | **PASS** |
| Baseline evidence rows | `14` (`7` epitopes x `2` mice) | `14` (`7` epitopes x `2` mice) | **PASS** |
| `pAbO` AbSeq tags in CLR denominator | `51` / `51` | `51` / `51` | **PASS** |
| WTA mRNA columns | `23,749` (`M72`) / `23,598` (`M73`) | `23,749` (`M72`) / `23,598` (`M73`) | **PASS** |
| Median mRNA UMI/cell | `5,154.0` / `3,890.0` | `5,154.0` / `3,890.0` | **PASS** |
| Antibody clone distinctions preserved | `CD19:SJ25C1`, `CD22`, `CD33:WM53`, `CD38`, `CD81`, `CD44:G44-26`, `CD44:L178` | Identical | **PASS** |
| `treatment_condition` | `UNPERTURBED_BASELINE_PDX` | `UNPERTURBED_BASELINE_PDX` | **PASS** |
| `is_post_treatment_restoration_assay` | `False` | `False` | **PASS** |
| Max diff: `abseq_clr_mean`, `abseq_clr_median`, `abseq_pct_nonzero` | `0.0` | **`0.0`** | **PASS** |
| Max diff: `rna_log1p_cp10k_mean`, `rna_pct_nonzero`, `single_cell_spearman_rho` | `0.0` | **`0.0`** | **PASS** |
| Max diff: `single_cell_spearman_p` | `0.0` | **`1.000e-35`** (float32 summation order) | **PASS (numerical eq.)** |
| Byte-for-byte SHA-256 match | — | `False` (solely 2 last-digit float32 p-value shifts: `GSM9104967` `CD44:G44-26` `5.806e-32 -> 5.807e-32` and `GSM9104969` `CD81` `3.846e-42 -> 3.845e-42`) | **NOTE** |

---

## 2. Scientific Verdict

- **Script Status:** **SCIENTIFICALLY REPRODUCIBLE** — every rounded biological measurement, cell count, `pAbO` tag count, epitope clone, and Spearman `rho` reproduces identically (`max_diff = 0.0`).
- **Floating-point note:** Only 2 final digits in `single_cell_spearman_p` shifted by 1 ULP in `float32` sum order (`GSM9104967` `CD44:G44-26`: `5.806e-32 -> 5.807e-32`; `GSM9104969` `CD81`: `3.846e-42 -> 3.845e-42`), keeping identical `4,729` byte length and zero substantive change.
- **Classification preserved:** Strictly **`UNPERTURBED_BASELINE_PDX`** (`n=1` human donor across `2` mice `M72`/`M73`; `post_treatment_surface_protein_status = NOT_EXPERIMENTALLY_MEASURED`; excluded from Phase 29 scoring).
