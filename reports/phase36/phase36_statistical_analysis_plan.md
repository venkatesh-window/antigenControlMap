# Phase 36 — Statistical Analysis Plan (Pre-Registered — NOT PERFORMED)

**Status:** **`PROPOSED — NOT PERFORMED`** (`execution_status = NOT_YET_PERFORMED`)  
**Rule:** Keep all assays (`RT-qPCR`, bulk `RNA-seq`, total lysate protein, calibrated flow-cytometry surface protein, viability, and `CAR-T` cytotoxicity) and all cell lines (`KOPN-8`, `NALM6`, `REH`, `SEM`) in **strictly separate statistical models**.

---

## 1. Unit of Analysis & Sample Size

- **Independent biological replicate (`n`):** One distinct thawed/passaged flask treated with an independently prepared drug working dilution paired against a same-day matched `VEH-DMSO` control flask (`pairing_id`).
- **Pseudoreplication ban:** Technical qPCR wells, duplicate flow wells from the same flask, and individual flow-cytometry events (`>= 10,000` live singlets) MUST be collapsed to **one summary value per `(bio_rep_id, condition, target)`** before hypothesis testing.
- **Replicate targets:**
  - **Stage 1 (viability/dose-finding pilot):** `n = 3` independent biological replicates per `(cell_line, dose, timepoint)`.
  - **Stage 2 (confirmatory primary tests):** Minimum `n >= 3` independent biological replicates per condition (Phase 36 floor); **`n >= 4` paired biological replicates strongly recommended** (Phase 20 planning prior). Replace planning priors with empirical Stage 1 `SD(diff)` on `log2(MESF)` before locking final Stage 2 `n`.
  - **Stage 3 (functional CAR-T co-culture, conditional):** `n >= 3` independent target passages × `>= 2` healthy human T-cell donors.

---

## 2. Primary Statistical Models by Endpoint

| Endpoint Tier | Scale / Transform | Primary Test (Per Cell Line Separately) | Sensitivity / Check Test | Notes |
| --- | --- | --- | --- | --- |
| **Stage 1 Dose-Response (Viability & Screen)** | `% viable` and `log2(MESF_bgsub)` | 4-parameter log-logistic (`4PL`) curve (`IC50`, `IC30` = 70% viable, `EC50`, `Emax`); **Dunnett's many-to-one test** vs matched `VEH-DMSO` | Non-parametric Kruskal-Wallis / Dunn where heteroscedastic | Controls family-wise error within each `cell_line × timepoint` |
| **Tier A: RNA (`RT-qPCR`)** | `DeltaDeltaCq` (`-DeltaDeltaCq` = `log2FC`, normalized to `>= 2` verified stable refs) | **Two-sided paired `t`-test** (`Panobinostat` vs matched `VEH-DMSO`) | Unpaired Welch `t`-test + exact Wilcoxon signed-rank (`n=4` min `p = 0.125`; report alongside `t`-test) | Prevents paired-vs-Welch ambiguity (mirrors `Panobinostat -> CD22` `0.0300` vs `0.1760` check!) |
| **Tier A: RNA (`bulk RNA-seq`)** | Raw gene-level integer counts (`GRCh38` / `GENCODE`) | **`DESeq2` paired Wald test** (`~ replicate + condition`), `apeglm` LFC shrinkage, `independentFiltering=True` | Panel BH-FDR vs genome-wide BH-FDR both reported | Never fit on VST-only matrices |
| **Tier B: Surface Protein (PRIMARY)** | `log2(MESF_bgsub)` (and `Delta % positive` for low-baseline `MS4A1`) | **Two-sided paired `t`-test** (`Panobinostat` vs matched `VEH-DMSO`) + **`FSC-A`-normalized density index** check | Unpaired Welch `t`-test + exact Wilcoxon signed-rank | Report absolute `Delta MESF` (molecules/cell) and `% positive` shift alongside `log2FC` |
| **Tier C: Cell Health** | `% live`, `% apoptotic`, `log2(live cells/mL)` | Paired `t`-test / Dunnett's test vs `VEH-DMSO` | Descriptive per-replicate plots | Gating criterion (`>= 70%` live), not an efficacy endpoint |
| **Tier D: Functional CAR-T (Conditional)** | `% specific lysis` across E:T ratios (`0.25:1` to `2:1`) | Linear mixed-effects model: `lysis ~ pretreatment * effector_type * et_ratio + (1 | donor_id) + (1 | passage_id)` (tested via **difference-in-differences** `pretreatment × (CAR-T vs UTD)` interaction) | Area-under-curve (`AUC`) of E:T killing curve paired within donor × passage; verify `KO-NEG` abolishes excess lysis | Prevents mistaking drug sensitization of `UTD`/alloreactivity for antigen-specific CAR-T killing |

**Multi-timepoint washout / kinetics:** `outcome ~ condition * factor(timepoint) + (1 | bio_rep_id)` per cell line, with FDR-adjusted pairwise contrasts vs matched `VEH-DMSO` at each timepoint.

---

## 3. Multiple-Testing Correction Families (Pre-Specified)

1. **Primary confirmatory panel family (within each `cell_line × perturbation × modality`):** **Benjamini-Hochberg (BH) FDR `q < 0.05`** across the core antigens (`CD19`, `CD22`, `MS4A1`, `CD33`, plus `CD276`/`CD79A`/`CD72` when measured — declare exact family size `m` before unblinding!).
2. **Co-primary hypotheses (`Panobinostat -> CD22`, `Panobinostat -> MS4A1`):** Report **Holm-Bonferroni** adjusted `p` alongside panel BH-FDR `q` for `CD22` and `MS4A1`.
3. **Bulk RNA-seq discovery family:** Full genome-wide BH-FDR (`padj < 0.05`) across all tested genes — **never substitute panel FDR for genome-wide discovery claims**, and always report both.
4. **Cross-cell-line synthesis:** Descriptive forest plot showing per-line effect sizes and 95% CIs side by side (`KOPN-8`, `NALM6`, `REH`, `SEM`). **Never pool distinct cell lines into one omnibus `p`-value.**

---

## 4. Mandatory Effect-Size & Uncertainty Reporting

Every contrast table must report:
- `n` independent biological replicates (excluding technical repeats)
- Matched control and treated mean ± SD (and individual replicate values/dot plots)
- Absolute difference (`Delta MESF`, `Delta % positive`, `Delta Cq`, `Delta % lysis`)
- Relative effect (`log2FC` and linear `FC`) with **95% confidence interval**
- Standardized paired effect size (**Hedges' `g_z`** with small-sample correction)
- Nominal `p`-value, BH-FDR `q`-value, Holm `p` (where applicable), and Welch/non-parametric sensitivity `p`-value
- Exact missing / `<LLOQ` / undetermined count (`k/n` detected)

---

## 5. Missing Data, Outliers & Negative-Result Rules

- **Missing / `<LLOQ` / undetermined `Cq`:** Preserve explicitly as `NaN` / `ND` with detection fraction `k/n`. Never impute `0` in `log2` transforms, `MESF`, or `Cq` statistics.
- **No silent outlier deletion:** Flag technical failures only via pre-specified QC criteria (mycoplasma, failed staining with absent `AB-POS` signal, `< 10,000` live flow singlets, `SD(Cq) > 0.3` pipetting failure, contaminated well). Log all exclusions before unblinding and run sensitivity analyses **with and without** any flagged replicate.
- **Full negative-result reporting:** Record and report null, discordant (`RNA UP / Surface Flat`), toxicity-confounded, and adverse (`CD33` drop in `SEM`, `CD19`/`CD22` collateral drop) outcomes with identical prominence to positive findings.
- **Reproducibility of `Panobinostat -> CD22` Welch sensitivity:** Explicitly compare paired BH-FDR against unpaired Welch BH-FDR because the upstream `GSE78234` `KOPN-8 CD22` signal was paired-significant (`0.0300`) yet Welch-non-significant (`0.1760`).
