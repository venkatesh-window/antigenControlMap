# Phase 45 — Independent Candidate Challenge

**Audit Mode:** Critical, adversarial scientific challenge of the three leading `antigenControlMap` hypotheses.  
**Base Commit:** `baffa257f6f74e2d38f0663c7d495f76ce4dc240` (`baffa25`)  
**Modification Policy:** Zero Phase 29 scores, tiers, or rankings modified.

---

## Summary of Tier Defensibility Challenge

| Hypothesis (Queue Rank) | Existing Tier / Score | Challenge Verdict on Existing Tier | Primary Scientific Weakness |
| --- | --- | --- | --- |
| **`Panobinostat -> CD22`** (`#1`) | `MODERATE` / `0.355` | **CONTESTED — BORDERLINE / OVER-RANKED AT `#1`** | Passes paired BH (`0.0300`) but **fails unpaired Welch BH (`0.1760`)** and fails genome-wide Welch on `3/4` probesets; sits at `91.3%` `|delta|` percentile inside a `17.8%`-DE pan-HDAC storm; single cell line (`KOPN-8`); `NOT_LISTED_IN_CHEMBL` MoA; alphabetically placed **above** the stronger `MS4A1` hit. |
| **`Panobinostat -> MS4A1`** (`#2`) | `MODERATE` / `0.355` | **CONDITIONALLY DEFENSIBLE AS `MODERATE` (RNA-ONLY, SINGLE-LINE)** | Strongest quantitative RNA hit in the entire repository (`+2.796`, `99.8%` `|delta|` percentile; all `4/4` probesets pass genome-wide paired `q <= 0.0173` and Welch `q <= 0.0240`); **still critically constrained** by single-line (`KOPN-8`) restriction, zero `REH`/`SEM` replication, baseline `PXD016800` non-detection in `KOPN-8/REH/SEM`, `SEM CD33` RNA down watch, and zero post-treatment surface-protein data. |
| **`Dexamethasone -> CD33`** (`#3`) | `LOW` / `0.120` | **DEFENSIBLE AS `LOW` — ARGUABLY SHOULD BE QUARANTINED / DEPRIORITIZED** | Built on `n=2 vs 2` RNA-seq with low-to-moderate baseline counts (`REH-GCR veh = 16.2`, `NALM6 veh = 68.8`); **fails orthogonal VST significance** in all `3` lines under paired BH (`0.184`–`0.755`) and in `NALM6` under Student/Welch (`0.092`/`0.229`); emerges inside a **`61.9%`-DE apoptosis/lineage-collapse storm** in `REH-GCR` (`CD19 -2.425`, `CD22 -2.494`, `BCL2L11 +1.740`); receives **`0.0` safety penalty** despite high myeloid `CD33` expression (Phase 35). |

---

## 1. Challenge: `DIRECT::PANOBINOSTAT::CD22` (Rank `#1`, `MODERATE`, `0.355`)

### 1.1 Source Dataset Reliability & Replicate Structure (`GSE78234`, `PMID: 28690313`)
- **Platform:** Affymetrix HG-U133 Plus 2.0 microarray (`GPL570`, `54,675` probesets, RMA `log2`), **not** RNA-seq; fixed hybridization floor and probe compression prevent splice-isoform resolution or absolute transcript quantification.
- **Replicate pairing empirically verified:** Direct inspection of `GSE78234_series_matrix.txt.gz` confirms `replicate: 1..4` metadata (`PT_1/2` ... `PT_31/32`) with substantial same-replicate control-vs-treated residual correlations across all `4` lines:
  - `KOPN-8`: `r = [0.492, 0.501, 0.452, 0.570]` (paired diff SD `0.2049` vs unpaired `0.2833`)
  - `SEM`: `[0.589, 0.523, 0.573, 0.561]`; `REH`: `[0.467, 0.511, 0.554, 0.640]`; `Jurkat`: `[0.568, 0.580, 0.522, 0.674]`
- **Caveat on pairing:** While residual correlation supports a real replicate/batch effect (justifying reporting the paired test), `n = 4` pairs leaves only `df = 3`, making variance estimates noisy and conclusions sensitive to test choice.
- **Single dose, single time point:** Only `5 nM` Panobinostat (`LBH589`) at `24 h` — no dose-response, no washout durability, no cytotoxicity/viability readout in the expression matrix.

### 1.2 Statistical Significance, Paired vs Unpaired, & Genome-Wide Background
Re-analyzing all `54,675` probesets in `GSE78234` reveals a severe **background remodeling caveat**:
- In **`KOPN-8`**, **`9,717 / 54,675` (`17.8%`)** probesets are significant under paired `q < 0.05` (`4,716` up; `5,229` with `|delta| >= 0.585`) and **`7,580 / 54,675` (`13.9%`)** under Welch `q < 0.05`.
- **`CD22` median delta (`+0.736`) sits at the `91.3%` `|delta|` percentile** — unremarkable against `17.8%` global DE shift.
- **Per-probeset breakdown in `KOPN-8` (`54,675` tests):**

| Probeset | Mean `Ctrl` | Mean `LBH589` | `Delta log2` | Paired `p` | GW Paired `q` | Welch `p` | GW Welch `q` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `204581_at` | `8.93` | `9.62` | `+0.691` | `0.00493` | `0.0365` | `0.00594` | `0.0454` |
| `217422_s_at` | `7.83` | `8.61` | `+0.781` | `0.00621` | `0.0410` | `0.0714` | **`0.2245`** |
| `220674_at` | `5.32` | `6.61` | `+1.292` | `0.000428` | `0.0162` | `0.0259` | **`0.1174`** |
| `38521_at` | `9.51` | `10.08` | `+0.562` | `0.00337` | `0.0306` | `0.0434` | **`0.1647`** |
| **Median summary** | `8.38` | `9.12` | **`+0.736`** | `0.00450` | *(panel `0.0300`)* | `0.0264` | *(panel **`0.1760`**)* |

  - Notice `3 / 4` probesets **fail genome-wide Welch FDR**, `38521_at` (the highest-expressed probeset at `9.51`) falls **below** the Phase 36 `0.585` (`1.5x`) threshold (`+0.562`), and the largest fold-change (`+1.292`) comes from the **lowest-intensity** probeset (`220674_at`, baseline `5.32`).
- **Zero cross-line replication:** `REH` (`-0.032`, `padj = 0.785`), `SEM` (`-0.098`, `padj = 0.582`), and non-B-ALL `Jurkat` (`-0.241`, `padj = 0.185`) show no increase. Notably, `Jurkat` has only `24 / 54,675` (`0.04%`) DE probesets at `5 nM 24 h`, making it largely insensitive rather than a stringent negative control.

### 1.3 Drug-Target Mechanism, Protein, Safety & Missing Evidence
- **Drug-target mechanism gap:** `CHEMBL483254` earns the maximum **`0.12`** bioactivity bonus (`33.8%` of `0.355`) from `Ki = 0.1 nM` (`pChEMBL = 10.0`) at `HDAC3`, yet `mechanisms_of_action = NOT_LISTED_IN_CHEMBL` and **HDAC inhibition has zero direct binding relationship to `CD22`**.
- **Protein gap:** `PXD016800` baseline surfaceome (`KOPN-8 = 28.5102`, `REH = 30.0409`, `SEM = 29.7417`) and `CCLE` total lysate (`REH`/`NALM6`/`SEM`) are **baseline-only**; post-treatment surface `CD22` is **`NOT_EXPERIMENTALLY_MEASURED`**.
- **Collateral & safety:** `CD22` carries `MODERATE_NON_LYMPHOID_EXPRESSION` (`10/51` GTEx non-lymphoid `>= 10` TPM; `Ovary = 201.146` TPM). In `SEM`, Panobinostat downregulates `CD33` (`-0.6273`, panel paired `q = 0.0127`, gw paired `q = 0.0238`, though **gw Welch `q = 0.1141`**) — yet `Panobinostat -> CD22` suffers only a `-0.015` watch penalty.
- **Tier challenge verdict:** Calling `CD22` `MODERATE` and ranking it **`#1`** over `MS4A1` stretches the evidence. In an independent peer review, a **single-line, paired-only, `+0.736` microarray hit inside a `17.8%`-DE pan-HDAC response** is more conservatively interpreted as **`LOW–MODERATE (BORDERLINE)`** — *behind* `MS4A1`.

---

## 2. Challenge: `DIRECT::PANOBINOSTAT::MS4A1` (Rank `#2`, `MODERATE`, `0.355`)

### 2.1 Why `MS4A1` Is Substantially Stronger Than `CD22` — Yet Still Fragile
- **Genuine outlier magnitude:** In `KOPN-8`, `MS4A1` median delta is **`+2.796` RMA `log2`** (~`6.9x` linear intensity jump if uncompressed), sitting at the **`99.8%` `|delta|` percentile** across `54,675` probesets.
- **All `4 / 4` probesets concordant across BOTH tests genome-wide:**

| Probeset | Mean `Ctrl` | Mean `LBH589` | `Delta log2` | Paired `p` | GW Paired `q` | Welch `p` | GW Welch `q` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `210356_x_at` | `7.42` | `10.07` | `+2.658` | `0.000595` | `0.0173` | `0.00200` | `0.0240` |
| `217418_x_at` | `6.99` | `9.92` | `+2.933` | `0.000319` | `0.0153` | `0.000882` | `0.0153` |
| `228592_at` | `8.04` | `10.63` | `+2.589` | `0.000422` | `0.0161` | `0.000996` | `0.0163` |
| `228599_at` | `4.59` | `7.37` | `+2.785` | `0.000134` | `0.0137` | `0.000316` | `0.00895` |
| **Median summary** | `7.20` | `10.00` | **`+2.796`** | `0.000366` | *(panel `0.00732`)* | `0.00124` | *(panel **`0.0247`**)* |

  - Note: two probesets (`210356_x_at`, `217418_x_at`) are `_x_at` cross-hybridization-risk designs, **but** both non-`_x_at` probesets (`228592_at`, `228599_at`) show nearly identical `+2.589` / `+2.785` shifts, mitigating a pure cross-hybridization artifact.

### 2.2 Remaining Major Weaknesses
- **Zero replication outside `KOPN-8`:** `REH` (`-0.056`, `padj = 0.785`), `SEM` (`-0.079`, `padj = 0.785`), and `Jurkat` (`-0.152`, `padj = 0.350`) are completely flat despite `SEM` having `14.8%` global DE probesets (so `SEM` *did* respond globally to `5 nM` Panobinostat — it just did **not** upregulate `MS4A1`!).
- **Discordance across perturbations in `KOPN-8`:** In `GSE272398`, `ZNF217` KO in `KOPN-8` drives `MS4A1` **sharply downward** (`-2.121` and `-2.455` `log2FC`, `padj <= 1.67e-06`), demonstrating extreme sensitivity of `MS4A1` transcription in `KOPN-8` to distinct epigenetic regulators (not proof of Panobinostat failure, but proof of regulatory lability).
- **Protein non-detection warning:** `PXD016800` baseline surfaceome records **`NaN` (not detected)** for `MS4A1` in `KOPN-8`, `REH`, `RS4;11`, `SEM`, and `SUP-B15` (and `CCLE` total lysate is `NaN` in `REH`/`NALM6`/`SEM`). Starting from undetectable/low baseline protein raises the stakes for testing whether RNA induction crosses the surface-density threshold required for CAR-T lysis.
- **Same mechanism, safety, and collateral caveats:** `pChEMBL = 10.0` at `HDAC3` (`0.12` pts, `NOT_LISTED_IN_CHEMBL` MoA) is not direct `MS4A1` binding; `MS4A1` safety profile is `RESTRICTED_NON_LYMPHOID_PROFILE` (`1/51` GTEx `>= 10` TPM, `Terminal_Ileum = 46.032` TPM); `SEM CD33` RNA down watch applies; zero post-treatment surface-protein or CAR-T data.
- **Tier challenge verdict:** `MODERATE` (strictly *RNA-only*, *single-cell-line `KOPN-8`*) is **conditionally defensible** — and it is **clearly the single strongest computational hypothesis** in the repository, yet still nowhere near proven surface restoration.

---

## 3. Challenge: `DIRECT::DEXAMETHASONE::CD33` (Rank `#3`, `LOW`, `0.120`)

### 3.1 Replicate Structure, Count Regime & Statistical Fragility (`GSE214319`, `PMID: 37217509`)
- **`n = 2 vs 2` biological replicates only:** Standard `n >= 3` Phase 38 `PyDESeq2` validation **rejects all three cell lines** (`NALM6`, `REH-WT`, `REH-GCR`).
- **Two lines from one experiment are NOT independent replication:** `REH-GCR` is an **artificial `NR3C1`-overexpressing derivative** of `REH-WT` (which itself is completely unresponsive: only `8 / 13,440` [`0.06%`] genes pass `padj < 0.05 & |LFC| >= 1`).
- **Low-to-moderate counts & asymptotic Wald inflation:**
  - `NALM6 CD33`: `raw_total_count = 663` (`baseMean = 157.6`; `veh = 68.8`, `dex = 246.5`), Wald `padj = 4.02e-10` — **shifts `14,000x` to `5.61e-06` under `disp_fit_mean`**; orthogonal VST `n=2` tests are **all non-significant** (Student `0.0916`, Welch `0.2292`, Paired `0.3017`).
  - `REH-GCR CD33`: `raw_total_count = 154` (`baseMean = 44.9`; **`veh = 16.2`**, `dex = 73.6`), Wald `padj = 1.94e-07`; orthogonal VST Paired BH is **non-significant (`0.1841`)**!
- **Catastrophic genome-wide disruption in `REH-GCR` & `NALM6`:**
  - **`REH-GCR`:** **`13,648 / 22,035` (`61.9%`!)** genes pass `padj < 0.05` (`7,578` / **`34.4%`** with `|LFC| >= 1`), accompanied by classic steroid apoptosis/lineage collapse (`BCL2L11` `+1.740`, `DDIT4` `-2.306`, `PAX5` `-1.114`, `EBF1` `-1.056`, `IKZF1` `-1.201`, **`CD19` `-2.425`**, **`CD22` `-2.494`**).
  - **`NALM6`:** **`7,517 / 19,401` (`38.7%`)** genes pass `padj < 0.05` (`3,407` / **`17.6%`** with `|LFC| >= 1`), with massive GR stress/apoptosis activation (`TSC22D3` `+4.461`, `BCL2L11` `+1.571`, `DDIT4` `+0.996`, **`CD22` `-1.258`**).
  - *(Note also: `NALM6 CD19` `RNA_UP` `+0.482` fails both `t(df=2)` CI `[-0.191, +1.154]` and `disp_fit_mean` `padj = 0.3143`!)*

### 3.2 Collateral Loss, Myeloid Safety Risk & Tier Verdict
- **Adverse B-cell antigen loss outweighs myeloid-antigen gain:** Dexamethasone actively **collapses `CD19` and `CD22` RNA** in steroid-sensitive `REH-GCR` and **`CD22`** in `NALM6`. Even if `CD33` protein were elevated, inducing `CD33` while erasing `CD19`/`CD22` is a severe **lineage-shift / myeloid-targeting risk**, not benign B-ALL restoration.
- **Unpenalized myeloid toxicity risk:** `CD33` received `safety_penalty = 0.0` in Phase 29 only because it was missing from the local safety panel; Phase 35 HPA shows high normal myeloid expression (`myeloid DC = 213.7 nTPM`, `classical monocyte = 166.7 nTPM`, `intermediate monocyte = 122.1 nTPM`, `bone marrow = 30.6 nTPM`, GTEx `Whole_Blood = 20.319 TPM`, `Lung = 12.390 TPM`).
- **Mechanism & protein gaps:** `CHEMBL384467` `EC50 = 0.1 nM` at `Glucocorticoid receptor` (`0.12` pts) is not direct `CD33` binding; post-treatment surface `CD33` is `NOT_EXPERIMENTALLY_MEASURED`.
- **Tier challenge verdict:** The Phase 29 downgrade from `MODERATE` to **`LOW` (`0.120`)** is **defensible as a minimum**, and **placing `Dexamethasone -> CD33` at queue rank `#3` overstates its practical research priority** relative to its severe `CD19`/`CD22` collateral loss, `n=2` fragility, and myeloid normal-tissue liability.

---

## 4. Note on `DIRECT::DEXAMETHASONE::MS4A1` (Rank `#4`, `LOW`, `0.120`)
Although not one of the three focus candidates, Phase 45 flags it as an instructive warning: its `NALM6` `MS4A1` `RNA_UP` call (`+3.648`, `padj = 5.93e-05`) rests on just **`raw_total_count = 89` (`baseMean = 21.1`, `veh = 3.26` reads!)**, fails all three VST `n=2` tests (`0.061`–`0.229`), and is negative (NS/`INSUFFICIENT_EVIDENCE`) in `REH-WT` (`-0.750`) and `REH-GCR` (`-0.916`).
