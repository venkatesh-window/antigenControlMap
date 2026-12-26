# Phase 45 — Experimental Evidence Gaps vs Phase 36–38 Requirements

**Objective:** Audit every gap between current computational evidence (`Phases 0–44`) and the minimum prospective experimental evidence required by `reports/phase36/phase36_success_failure_criteria.md` and the Phase 37/38 automated ingestion pipelines.

---

## 1. Six Mandatory Evidence Domains — Current State vs Minimum Experiment

| # | Required Experimental Domain | Current Repository Evidence | Phase 36 Gate | Minimum Experiment Required | Ingestion Ready? |
| --- | --- | --- | --- | --- | --- |
| **1** | **Increased target-antigen RNA (`Tier A`)** | Microarray `n=4` (`GSE78234`, `KOPN-8` only; `CD22` paired-only) and RNA-seq `n=2` (`GSE214319`, exploratory; fails `n>=3` validator). **Zero** RT-qPCR or `n>=3` Panobinostat RNA-seq. | **`G3A`** (`q < 0.05` and `\|log2FC\| >= +0.585`) + **`G1`** (`H3K27ac` PD) | Panobinostat dose-response vs matched `VEH-DMSO` (`n >= 3` min, `n = 4` paired recommended) with `>= 2` stable reference genes (RT-qPCR) **or** raw integer-count bulk RNA-seq (`PyDESeq2` `n >= 3`), plus `H3K27ac`/acetyl-H3 PD check (`G1`). *Note: add spike-ins if global DE exceeds ~25%.* | **Yes** (Phase 37 `rna_rtqpcr_results.csv`; Phase 38 raw counts) |
| **2** | **Increased cell-surface antigen protein (`Tier B` — Primary)** | **`0` post-treatment assays** (`NOT_EXPERIMENTALLY_MEASURED`). Baseline-only `PXD016800` (`MS4A1` = ND in `KOPN-8/REH/SEM`), `MENDELEY` AbSeq, and non-surface `CCLE` lysate. | **`G3B`** (`q < 0.05` + `>= 1.5x MESF` OR `>= +20 pp %+`) | Live-singlet calibrated flow cytometry (`MESF`, `gMFI`, `%+`, `FSC-A`-normalized) for `CD22` and `MS4A1` (with `AB-POS` and `KO-NEG` specificity controls in same run), checked under **both** paired and Welch tests. | **Yes** (Phase 37 `surface_flow_results.csv`) |
| **3** | **Acceptable cell viability & size control** | **`0` viability assays** for `GSE78234` or `GSE214319`. Proxy mRNA stress markers show `MYC`/`MKI67` down in `KOPN-8` and massive `BCL2L11` apoptosis signaling in `GSE214319` (`NALM6`/`REH-GCR`). | **`G2`** (live fraction **`>= 70%`** vs `VEH-DMSO` + `FSC-A` normalization) | Annexin V-/7-AAD- or FVD- flow gating + ATP viability concordance note + `FSC-A` cell-size normalization at each dose/timepoint (mandatory to exclude dead-cell autofluorescence and swelling artifacts). | **Yes** (Phase 37 cell-health table) |
| **4** | **Absence of unacceptable collateral antigen loss / checkpoint surge** | `GSE78234`: `SEM CD33` `RNA_DOWN` (`-0.627`, paired `0.0127`, gw Welch `0.1141`). `GSE214319`: **`CD19`/`CD22` collapse** under Dexamethasone. Zero surface collateral measurements; `CD33` missing in Phase 29 safety panel. | **`G4`** (no `>= 25%` loss `q < 0.05` on `CD19`/`CD22`/`MS4A1`; monitor `CD33` in `SEM`; no `>= 2.0x` `CD276` surge) | Multiplex `Tier B` surface flow panel measuring `CD19`, `CD22`, `MS4A1`, `CD33`, and `CD276` **simultaneously in every treated well** (plus `CD79A`/`CD72` when assayed). | **Yes** (Phase 37 multiplex panel schema) |
| **5** | **Improved antigen-specific CAR-T cytotoxicity (`Tier D`)** | **`0` CAR-T co-culture assays** (`car_t_efficacy_claimed = False` across `296/296` rows). | **`G6`** (positive `(pretreatment x CAR-T vs UTD)` interaction `q < 0.05`, washout persistence, `KO-NEG` ablation) | Drug washout followed immediately by pre-coculture surface verification, then E:T co-culture comparing pretreated vs `VEH-DMSO` targets with **CAR-T vs `UTD`** and **`KO-NEG` antigen-knockout control**, plus `IFN-gamma`/`IL-2` readout. | **Yes** (Phase 37 CAR-T co-culture schema) |
| **6** | **Reproducibility across independent donors & cell models** | **`1` responsive cell line** (`KOPN-8`) in **`1` study** (`GSE78234`) for Panobinostat; **`0` primary patient drug-treated cohorts**; **`0` T-cell donors**; **`0` CAR-T-escape isogenic models**. | **`G5`** (`>= 2` independent batches/line; `>= 2` B-ALL models) + **`G6`** (`>= 2` healthy T-cell donors) | Replicate in `>= 2` independent experiment batches across `KOPN-8`, `NALM6`, `REH`, `SEM` **plus** an antigen-low/CAR-T-escape model and primary patient relapsed B-ALL blasts (IRB-approved), with `>= 2` healthy T-cell donors for `G6`. | **Yes** (Phase 37 batch/donor/line tracking) |

---

## 2. Specific Gap Assessment for `Dexamethasone -> CD33`
- Standard Phase 38 `PyDESeq2` validation **currently rejects `GSE214319`** (`n = 2 < 3` in all `3` cell lines).
- Even if a researcher proposed testing `Dexamethasone -> CD33`, it faces **four compounding gaps beyond Panobinostat**:
  1. Replicate expansion from `n = 2` to `n >= 3`–`4` without artificial `NR3C1` overexpression.
  2. Spike-in RNA normalization to resolve `61.9%` global DE distortion.
  3. Simultaneous proof that `CD19` and `CD22` do **not** drop on the cell surface (`G4`) despite massive `DESeq2` RNA collapse (`-2.425` and `-2.494`).
  4. Quantitative myeloid on-target/off-tumor safety framing (`CD33` HPA `myeloid DC = 213.7 nTPM`, `classical monocyte = 166.7 nTPM`).

---

## 3. Current Pipeline Readiness Status
- **Phase 37 dashboard tab:** `AWAITING_REAL_EXPERIMENTAL_DATA` (`0` real records ingested).
- **Phase 38 dashboard tab:** `AWAITING_REAL_BULK_RNASEQ_DATA` (`0` real raw-count runs ingested).
- **Critical reminder:** Even passing all `6` gates *in vitro* establishes `FUNCTIONALLY_VALIDATED_CART_SENSITIZATION_IN_VITRO` — **not** *in vivo* efficacy, PK/PD tolerability, or clinical patient benefit.
