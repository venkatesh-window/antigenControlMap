# Phase 20 Statistical Analysis Plan (Pre-Registered Design — NOT YET PERFORMED)

- **Document Status:** Pre-specified analytical plan for future wet-lab validation (`execution_status = NOT_YET_PERFORMED`).
- **Clinical Scope:** Research validation only. Zero clinical efficacy claims or therapeutic recommendations.
- **Data Rule:** Keep RNA-seq counts, RT-qPCR `DeltaDeltaCq`, microarray RMA `log2`, total-cell Western ratios, and live-gated flow cytometry `gMFI`/`MESF`/`% positive` strictly separated. Never pool incompatible modalities or distinct cell lines into one omnibus effect size.

---

## 1. Unit of Analysis & Replicate Requirements

- **Independent biological replicate (`n`):** One distinct cell passage / thawing / independent drug-preparation plate or independent viral transduction performed on a separate day or flask split.
- **Pseudoreplication ban:** Technical pipetting triplicates (qPCR wells, duplicate flow wells from the same treated flask) and individual flow-cytometry cells (`10,000–50,000` events/tube) MUST be averaged/summarized (geometric median / `% positive`) to **one value per biological replicate** before hypothesis testing.
- **Minimum replicate counts:**
  - **Stage 1 dose/time-course pilot optimization:** `n = 3` independent biological replicates per dose × timepoint.
  - **Stage 2 powered primary hypothesis testing:** **`n >= 4` independent paired biological replicates** per `(cell_line, perturbation, timepoint)` (matching `GSE78234`'s paired design; `n >= 5`–`6` recommended where pilot variance is larger or when checking smaller `0.3–0.5 log2` effects!).
  - **Stage 3 functional CAR-T co-culture (conditional):** `n >= 3` independent target passages × `>= 2` healthy human T-cell donors (modeled with donor as blocking/random effect).

### Exploratory *In Silico* Planning Power Estimates (NOT Experimental Results)

Calculated via two-sided paired `t`-test (`power = 0.80`) using audited `GSE78234` `SD(delta)` values (microarray RMA `log2`, `n = 4` pairs) strictly as variance anchors for planning:

| Cell Line | Scenario | Delta (`log2`) | `SD(delta)` | Standardized `d_z` | Min `n` Pairs (`alpha=0.05`) | Min `n` Pairs (`alpha=0.01`, 5-ag Bonf.) | Source Note |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| `KOPN8` | `MS4A1` | `+2.7958` | `0.3085` | `9.06` | `3` | `3` | Observed GSE78234 delta (+2.7958 RMA log2) |
| `KOPN8` | `CD22` | `+0.7361` | `0.1904` | `3.87` | `3` | `4` | Observed GSE78234 delta (+0.7361 RMA log2) |
| `KOPN8` | `CD22_hypothetical_0.5_log2` | `+0.5000` | `0.1904` | `2.63` | `4` | `6` | Planning target: 0.50 log2 (~1.41x) using GSE78234 KOPN8 CD22 SD |
| `KOPN8` | `CD19_hypothetical_0.5_log2` | `+0.5000` | `0.0957` | `5.22` | `3` | `4` | Planning target: 0.50 log2 (~1.41x) using GSE78234 KOPN8 CD19 SD |
| `KOPN8` | `CD19_hypothetical_0.585_log2_1.5x` | `+0.5850` | `0.0957` | `6.11` | `3` | `4` | Planning target: 1.5x (0.585 log2) using GSE78234 KOPN8 CD19 SD |
| `SEM` | `CD33` | `-0.6273` | `0.1053` | `5.96` | `3` | `4` | Observed GSE78234 SEM CD33 drop (-0.6273 RMA log2) |
| `REH` | `CD19_hypothetical_0.5_log2` | `+0.5000` | `0.1082` | `4.62` | `3` | `4` | Planning target: 0.50 log2 (~1.41x) using GSE78234 REH CD19 SD |
| `SEM` | `CD19_hypothetical_0.5_log2` | `+0.5000` | `0.1290` | `3.88` | `3` | `4` | Planning target: 0.50 log2 (~1.41x) using GSE78234 SEM CD19 SD |

Generic flow-cytometry / qPCR standardized paired effect-size planning table (two-sided paired `t`-test, `power = 0.80`):

| Standardized Effect `d_z = |mean diff| / SD(diff)` | Min `n` Pairs (`alpha=0.05`) | Min `n` Pairs (`alpha=0.01`) |
| --- | ---: | ---: |
| `0.8` | `15` | `22` |
| `1.0` | `10` | `16` |
| `1.5` | `6` | `9` |
| `2.0` | `5` | `7` |
| `2.5` | `4` | `6` |

*Note:* `n = 2` (as in `GSE214319`) is strictly **underpowered** for confirmatory inference and must never be used for new validation experiments. `n = 4` detects large consistent shifts (`d_z >= 2.0`), whereas `d_z ~ 1.0–1.5` requires `n = 6–10` biological pairs. Pilot Stage 1 flow-cytometry `SD(diff)` on `log2(MESF)` must replace these planning priors before locking Stage 2 sample size.

---

## 2. Assay-Specific Normalization Protocols

| Modality | Raw Input | Normalization Steps | Unacceptable Shortcuts |
| --- | --- | --- | --- |
| **A1. RT-qPCR** | Technical triplicate `Cq` | Collapse technical reps (arithmetic mean; flag `SD > 0.3` cycles). Normalize via `DeltaDeltaCq` against geometric mean of **`>= 2` reference genes verified drug/KO-stable** (e.g., evaluate stability across vehicle vs Panobinostat/DNMTi before selecting; compute geNorm/NormFinder M-value). Keep `NaN`/undetermined cycles explicit (never impute `0`). | Using a single unverified housekeeping gene (`GAPDH`/`ACTB` can shift under epigenetic/cytotoxic drugs). |
| **A2. Bulk RNA-seq** | Paired-end FASTQ → gene-level integer counts (`GRCh38` / `GENCODE`) | Retain raw integer counts for `DESeq2` median-of-ratios size factors and dispersion estimation (separate fit per cell line; include batch/replicate pairing `~ replicate + condition`). Preserve `log2FoldChange`, `lfcSE`, shrunk LFC (`apeglm`), `pvalue`, and `padj`. | Depositing VST-only tables without integer counts (the `GSE214319` limitation!). |
| **B. Total Protein (Western)** | Background-subtracted band intensities | Normalize target band to total-protein lane stain (preferred under HDACi/DNMTi) or empirically stable loading control; record apparent kDa to flag N-glycosylation/cleavage shifts (`SPPL3`). Report `log2(treated/control)` per replicate. | Comparing bands across non-linear saturated exposures or assuming total lysate = cell surface. |
| **C. Surface Protein (Flow)** | Live-singlet compensated `.fcs` (`>=10,000` live events) | Gate: `FSC-A/SSC-A` → singlets (`FSC-H` vs `FSC-A`) → **live dye negative (`7-AAD-` / `FVD-`)** → target. Apply single-stain compensation. Convert fluorescence to **MESF / molecules-per-cell** using same-day Quantibrite PE calibration curve (subtract matched isotype/FMO background). Compute `% positive` using FMO gate (99th percentile). Also compute **`FSC-A`-normalized density index** (`MESF / median FSC-A^2` sensitivity check) to control for drug-induced cell swelling. | Uncompensated overlap, dead-cell inclusion, raw uncalibrated MFI pooled across experiment days, or treating non-detection as negative without positive antibody control. |
| **D. Viability & Apoptosis** | Luminescence & Annexin V/7-AAD quads | Subtract media blank; express viability as `% of matched vehicle/NT` per plate. Gate primary antigen analysis on **`>= 70%` live fraction**. | Reporting surface MFI jumps from cultures with `<70%` viability (autofluorescence confounder). |

---

## 3. Primary & Secondary Statistical Tests

1. **Paired single-dose / single-construct comparisons (Stage 2 primary):**
   - Primary test: **Two-sided paired `t`-test** on `log2`-transformed values (`log2(MESF_bgsub)`, `DeltaDeltaCq`, `log2(lysate_ratio)`) pairing each treated flask to its matched same-day vehicle/NT flask across `n >= 4` biological passages.
   - Non-parametric / distributional sensitivity check: **Exact Wilcoxon signed-rank test** (note: at `n = 4`, minimum achievable two-sided exact Wilcoxon `p = 0.125`, so report alongside paired `t` rather than expecting `p < 0.05` from Wilcoxon alone at `n = 4` — another reason `n >= 6` is stronger if non-normality is suspected!).
   - Also check equal-variance vs Welch unpaired sensitivity if batch pairing fails (`ICC ~ 0`), ensuring conclusions are **not** test-sensitive (avoiding `GSE214319`'s Student-vs-Welch divergence!).
2. **Dose-response titrations (Stage 1 drug optimization):**
   - Fit 4-parameter log-logistic (`4PL`) curve for viability (`IC50`, `IC30` = 70% viability boundary) and antigen induction (`EC50`, `Emax`).
   - Compare each dose vs matched vehicle with **Dunnett's many-to-one test** (family-wise error control within each cell line × timepoint).
3. **Multi-timepoint kinetics:**
   - Linear mixed-effects model (`outcome ~ condition * factor(timepoint) + (1 | passage_id)`) within each cell line, with FDR-adjusted pairwise contrasts vs matched control at each timepoint.
4. **RNA-seq differential expression (Stage 2 confirm):**
   - `DESeq2` paired Wald test (`~ replicate + condition`), `independentFiltering=True`, `alpha=0.05`, reporting **both** `5`-antigen panel BH-FDR and full genome-wide BH-FDR.
5. **Conditional Stage 3 CAR-T co-culture:**
   - Linear mixed-effects model on `% specific lysis` across E:T ratios (`~ pretreatment * et_ratio + (1 | donor_id) + (1 | passage_id)`), comparing drug-washed-out target vs vehicle target in **CAR-T** minus any shift in **untransduced T-cells (UTD)** (difference-in-differences interaction term prevents mistaking residual drug cytotoxicity for CAR-T sensitization!).
6. **Separate cell-line & lineage rule:**
   - Analyze `KOPN-8`, `NALM-6`, `REH`, `SEM` (and optional `Jurkat` T-ALL) **individually first**. Cross-line synthesis uses descriptive directional/effect-size forest plots — never pooling `KOPN-8` with `SEM` or `Jurkat` into a single `p`-value.

---

## 4. Multiple-Testing Correction Families

Define families *a priori* before data collection (no post-hoc cherry-picking):
- **Primary confirmatory panel family (per cell line × perturbation × modality):** **Benjamini-Hochberg (BH) FDR `q < 0.05`** across the `5` core antigens (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`), plus `CD79A`/`CD72` when included (`7`-gene family).
- **Secondary RNA-seq discovery family:** Full genome-wide BH-FDR `padj < 0.05` across all tested genes (kept strictly separate from the 5-gene panel BH-FDR).
- **Sensitivity reporting:** Report Holm-Bonferroni adjusted `p` for the primary antigen alongside BH-FDR.

---

## 5. Mandatory Effect-Size & Uncertainty Reporting

Every contrast table must report (never `p`-values alone!):
- Sample size (`n` independent biological replicates; zero technical-rep inflation)
- Control mean/SD and treated mean/SD (plus individual replicate points plotted!)
- Absolute change (`Delta MESF` molecules/cell, `Delta % positive`, `Delta Cq`)
- Relative fold-change (`FC` and `log2FC`) with **95% confidence interval**
- Standardized paired effect size (Hedges' `g_z` with small-sample correction)
- Nominal `p`-value, BH-FDR `q`-value, and sensitivity test `p`-value
- Exact missing/below-LLOQ count (`NaN` preserved, never replaced with `0`)

---

## 6. Predefined Multi-Gate Criteria for a Successful Antigen-Restoration Result

A candidate `(perturbation, cell_line, antigen)` qualifies as a **positive antigen-restoration hit** ONLY if **ALL** applicable gates below pass simultaneously:

| Gate | Requirement | Quantitative Threshold (Pre-Specified) | Failure Outcome |
| --- | --- | --- | --- |
| **G1. Target Engagement / KO Proof** | Drug PD (e.g., H3K27ac, DNMT1/5-mC) or genetic protein KO/KD confirmed by Western/amplicon | Statistically supported PD shift / `>=50%` KD (partial) or `>=80%` protein loss (KO); NOT RNA-only | `INVALID_TARGET_ENGAGEMENT` (repeat/troubleshoot) |
| **G2. Cell Health & Size Control** | No cytotoxic autofluorescence artifact | Live fraction `>= 70%` relative to matched vehicle/NT (`Annexin V-/7-AAD-`); effect persists after `FSC-A` size normalization | `TOXICITY_CONFOUNDED` (titrate lower or shorten inducible window) |
| **G3. Live-Gated Surface Protein Gain (PRIMARY)** | True CAR-accessible cell-surface increase (flow cytometry) | **BH-FDR `q < 0.05`** AND **`>= 1.5x` background-subtracted `MESF` (`log2FC >= +0.585`)** (or `>= +20` percentage-point gain in `% positive` if starting from an antigen-low population) vs matched vehicle/NT | If RNA UP but G3 fails → **`RNA_ONLY_EFFECT_NOT_RESTORED`**; else `NULL_OR_NO_RESTORATION` |
| **G4. Secondary Antigen Escape Safety** | No unacceptable collateral antigen loss or checkpoint surge | No `>= 25%` surface loss (`q < 0.05`) on `CD19`, `CD22`, `MS4A1`, `CD79A`, or `CD72` (relative to baseline if expressed); no `>= 2.0x` (`q < 0.05`) surface surge of `CD276` checkpoint | `ANTIGEN_TRADEOFF_OR_ESCAPE_RISK` (report explicitly; do not label clean restoration) |
| **G5. Reproducibility** | Consistent direction & effect across replicates and independent context | Reproducible in independent batch (`n >= 4` pairs) AND directionally replicated in **`>= 2` B-ALL models** (cell lines or primary blasts) to move beyond single-line specificity (e.g., `KOPN-8`-only) | `SUBTYPE_SPECIFIC_CANDIDATE_ONLY` (requires subtype biomarker follow-up) |
| **G6. Functional Extension (Optional Stage 3)** | Translates to increased CAR-T killing after drug washout | Significant positive `(pretreatment × CAR-T vs UTD)` interaction (`q < 0.05`) at `>= 1` E:T ratio across `>= 2` healthy T-cell donors; antigen persists post-washout | `SURFACE_GAIN_NO_FUNCTIONAL_PROOF` |

### Strict Label Taxonomy (Preventing Overclaiming)
- `CONFIRMED_SURFACE_PROTEIN_RESTORATION_IN_VITRO` — only if G1–G5 pass (still **not** clinical proof!).
- `FUNCTIONALLY_VALIDATED_CART_SENSITIZATION_IN_VITRO` — only if G1–G6 pass (still **not** clinical proof!).
- `SUBTYPE_SPECIFIC_SURFACE_GAIN` — G1–G4 pass in 1 B-ALL line only (e.g., `KOPN-8`).
- `RNA_ONLY_EFFECT_NOT_SURFACE_RESTORED` — RNA rises `q < 0.05` but G3 fails.
- `ADVERSE_ANTIGEN_LOSS` — e.g., `ZNF217` KO → `MS4A1` drop or `MALT1-MI2` collateral loss confirmed.
- `INCONCLUSIVE_TOXICITY_CONFOUNDED` — viability `< 70%` or pan-essential collapse prevents clean readout.

---

## 7. Missing Data, Outliers & Stopping Rules

- **Non-detection / below LLOQ:** Record as `NaN` / `<LLOQ` with detection rate (`k/n`); never impute `0` in `log2` transforms or Western ratios.
- **Outliers:** Pre-specify **no silent outlier deletion**. Flag points failing technical QC (e.g., failed transduction, `<10,000` live flow events, contaminated flask) in raw logs, and report sensitivity analyses with/without any flagged run.
- **Pan-essential stopping rule (`NUDT21`, `SRSF3`, `ZNF143`):** Abort dose/duration escalation immediately when live viability drops below `70%` at `48 h`; switch to shorter/weaker inducible knockdown window (`12–24–48 h`) or conclude `INCONCLUSIVE_TOXICITY_CONFOUNDED`.
- **Negative-result reporting:** Publish/log all null, discordant, and adverse results equally (including if `Panobinostat -> CD22/MS4A1` fails to reach surface in `KOPN-8` or if `ZNF217` KO leaves `CD19` flat).
