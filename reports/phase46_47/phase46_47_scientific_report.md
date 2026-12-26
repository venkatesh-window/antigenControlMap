# Master Phase 46–47 — Scientific Correction, Independent Biological Validation & Research Prototype Report

**Project:** *CellGemma-Powered Antigen Control Map* (`antigenControlMap`)  
**Branch:** `main` | **Base Commit:** `c2bd77e7315466fe034acdd26858bd5601b4e00e` (`c2bd77e`)  
**Scope:** Real computational corrections, independent public dataset discovery & statistical integration (`51.56 MB`, 10 SHA-256-verified GEO files), patient-level B-ALL cohorts, antigen-loss mechanism atlas, CellGemma quantitative context audit, real dose-response & combination RNA interaction analysis, 16-rule automated QC gate, and integrated v2 Streamlit explorer (`app.py`).  
**Preservation Guarantee:** All frozen Phase 29 tables, Phase 0–45 artifacts, and Phase 30 locked root docs remain **100% unmodified** (`18/18` historical manifests, `292/292 OK`, `0` bad, `0` missing).

---

## 1. Can We Identify Drugs That Restore CAR-T Target-Antigen Surface Expression?

**Honest scientific answer:** **Not yet proven experimentally.** This computational phase strengthens discovery and falsifies weak claims, yielding:
- **Zero** candidates at `L3`–`L7` (post-treatment surface protein, multi-model surface restoration, CAR-T killing, preclinical, or clinical validation).
- **One** leading computational restoration hypothesis (`L2`, **`MODERATE`**, **`CONDITIONAL_GO`**): **`Panobinostat -> MS4A1` (`CD20`)** (`v2_score = 0.2250`, Rank `#1`).
- **One** newly discovered **drug-class hypothesis** from independent public RNA-seq (`GSE297397`, `n=3 vs 3`, `PMID: 42328790`): **`Entinostat` (`500 nM`, `24 h`, selective HDAC1/2 inhibitor)** strongly upregulates **`CD22` in `NALM6`** (`849.53 -> 2,355.13`, `+1.4641` log2, `q_pair = 0.04193`, `q_welch = 0.00535`, dual-test `RNA_UP`) alongside **`ARID5B` KO** (`+2.5998` log2, `q_welch = 0.00003`) — a fresh hypothesis worth prospective testing because `GSE78234` did not assay Panobinostat in `NALM6`! *(Not yet promoted into frozen Phase 29; surfaced in `phase46_47_public_drug_rna_validation.csv` and Tab 4.)*
- **One** real **primary-patient *in vivo*** `MS4A1`/`CD20` induction finding (`GSE73578`, glucocorticoid monotherapy in childhood B-ALL): **`MS4A1`** rises at `6 h` (`n=31` pairs: `+0.7154` log2, `padj = 0.00083`) and `24 h` (`n=32` pairs: `+0.9263` log2, `padj = 0.00253`) — echoed *in vivo* in `PDX_HBALL10` (`GSE309451`, `MS4A1 +3.1940` log2, `padj = 0.0195`, `CD22 +1.0690`, `padj = 0.0103`), though accompanied by **`BCL2L11` (BIM) apoptosis signaling** and **`NALM6` `CD22` collapse** in `GSE215385`.

---

## 2. All Phase 45 Methodology Flaws Corrected in `v2` (`scoring_v2.py`)

| Phase 45 Flaw | Corrected Phase 46–47 `v2` Behavior | Verified Result |
| --- | --- | --- |
| Fail-open missing safety (`CD33` = `0.0`) | 4 explicit states (`RISK_IDENTIFIED`, `NO_RISK_IDENTIFIED_WITH_EVIDENCE`, `RISK_DATA_MISSING`, `INSUFFICIENT_EVIDENCE`); Phase 35 integrated read-only; `-0.06` safety-missing / `-0.04` collateral-missing penalty | `CD33` -> `RISK_IDENTIFIED` (`-0.08`); `unpenalized_missing_safety = 0` |
| Hardcoded `CD19` default routing (`165` non-Core-5 indirect genes) | Rerouted cleanly to `UNMAPPED_INDIRECT_PATHWAY` review bucket with full audit log | `unsupported_cd19_routes = 0`; `165` rows logged |
| Duplicate ChEMBL triplets | Deduplicated by `(molecule_chembl_id, linked_intermediate_target, routed_target_antigen)` | `duplicate_indirect_triplets = 0` |
| Primary-target potency inflation (`+0.12` on all 5 antigens) | `potency_restoration_weight = 0.00` (context displayed only); `MOA_MISSING_NOT_LISTED` stays missing | `potency_nonzero = 0`; `Panobinostat` `MoA` remains missing |
| Paired-only fragility & alphabetical `#1` break | Dual-test (`0.28`/`0.20`) > paired-only (`0.14`) > `n=2` (`0.10`); biological tie-break + `is_tied_rank` flag | **`MS4A1` `#1` (`0.2250`, `CONDITIONAL_GO`)**; **`CD22` `#2` (`0.0550`, `HOLD`)** |
| Global DE storm / symmetric collateral blind spot | `-0.04` DE-storm penalty (`>= 25%` DE); symmetric `CD33` collateral watch (`-0.04`) | `Dexamethasone -> CD33` dropped `#3 -> #58` (`0.0000`, **`NO_GO`**) |
| Zeroed-row arithmetic mismatch (`12/296`) & `LOW` inversion | Effective zeroed components + monotonic within-tier sorting | `max_abs_arithmetic_diff = 0.0`; `within_tier_score_inversions = 0` |
| Unvalidated `CellGemma` weight | Strictly `0.00`; quantitative Fisher check vs `GSE130819` added | `OR = 0.0, p = 1.0` (positive escape `LFC >= +1.5`, `0/1` overlap) |

*Note on Rank `#3` tied biologic rows (`v2_score = 0.0500`, `INSUFFICIENT_EVIDENCE` Go/No-Go):* Direct Core-5 target-binding antibodies (`RITUXIMAB`, `BLINATUMOMAB`, `OFATUMUMAB`, etc.) receive `eff_target_bio_rel = +0.05` solely because their curated ChEMBL mechanism directly binds `CD19`/`MS4A1`. **They are antigen-targeting therapeutics, NOT antigen-upregulating restoration drugs**, and their Go/No-Go decision explicitly remains `INSUFFICIENT_EVIDENCE`.

---

## 3. Independent Public Datasets Newly Integrated (`51.56 MB`, Gitignored Raw Files)

All downloaded files are checksummed in `data/raw/geo/phase46_47/download_manifest_phase46_47.json` (`10/10` verified).

| Dataset | Context / Design | Key Target-Antigen Results (Unpooled) |
| --- | --- | --- |
| **`GSE26790`** (`PMID: 22307227`, `GPL6244`) | Independent `Panobinostat` (`LBH589`, `6 h`, `n=3 vs 3`): `TOM-1` (B-ALL), `MOLT-4` (T-ALL separated) | `TOM-1` (`0.01%` global DE at early `6 h`): `CD22 +0.573` (NS), `MS4A1 +0.332` (NS), `CD19 +0.074` (NS), `CD33 -0.202` (NS). `MOLT-4` T-ALL: **`CD33 -0.741` (`q_pair=0.0271`, `q_welch=0.0055`, `RNA_DOWN`)**. |
| **`GSE297397`** (`PMID: 42328790`, `GPL24676`) | `NALM6` (`n=3 vs 3`): `Entinostat 500 nM 24 h` (`14.7%` DE) & `ARID5B` KO (`20.1%` DE) | `Entinostat`: **`CD22 +1.464` (`q_welch=0.00535`, `RNA_UP`)**, `MS4A1 +1.752` (borderline `0.053`, low count), `CD33 +1.188` (`q_pair=0.042`), `CD19 +0.008` (flat). `ARID5B KO`: **`CD22 +2.600` (`q_welch=3e-5`, `RNA_UP`)**, `CD19 +0.430` (`q_welch=0.018`). |
| **`GSE215385`** (`GPL20301`) | `NALM6` (`n=3/arm`, `18` samples): `Dex 5/50 nM`, `Idelalisib 250 nM`, & combo | **Fails to replicate `GSE214319` `NALM6 MS4A1` (`0.47 -> 0.20 -> 0.35 CPM`) or `CD33` (`1.94 -> 2.08 -> 3.07 CPM`).** Replicates **`CD22` loss**: `Dex 5 nM -1.094`, `Dex 50 nM -2.219`, `Idela -1.167`, **`COMBO -2.921` (`q_welch=0.0044`)** + `CD19 -0.625` (`q_welch=0.0115`). |
| **`GSE309451`** (`PDX_HBALL10`) | *In vivo* bone marrow (`n=3` mice/arm): `CHEMO` vs `Vehicle` (expected counts) | **`MS4A1 +3.194` (`padj=0.0195`, `RNA_UP`)**, **`CD22 +1.069` (`padj=0.0103`, `RNA_UP`)**, `CD19 +0.755` (NS), `BCL2L11 +1.951` (`padj=0.0193`, apoptosis marker). |
| **`GSE222685`** (`PMID: 39198446`) | **`12` paired pediatric B-ALL patients** (Diagnosis vs Relapse, raw counts) | No cohort-wide FDR-significant mean shift (`CD19 -0.537`, `CD22 -0.873`, `MS4A1 -0.539`, `CD33 +0.641`, all `padj >= 0.39`), reflecting heterogeneous relapse biology. |
| **`GSE73578`** (`GPL570`) | **`37` primary childhood B-ALL patients** paired GC `6 h` (`n=31`) & `24 h` (`n=32`) | **`MS4A1 +0.715` (`padj=0.00083`) at `6 h` -> `+0.926` (`padj=0.00253`) at `24 h` (`RNA_UP`)**; `CD19` `-0.189` (`6 h`) -> `-0.029` (`24 h`); `CD22` flat; `CD33 +0.371` (`24 h`, `padj=0.00215`); `BCL2L11 +0.495`. |
| **`GSE153670`** (local parquet) | **`27` pre-tisagenlecleucel B-ALL patients** (`19 CR` vs `8 NR`, baseline marrow) | Lower `PAX5` (`-1.508`, `padj=0.0029`), `EBF1` (`-1.223`), and `CD19` (`-0.959`) in `CR` vs `NR` — likely confounded by marrow blast purity (NOT a drug effect). |
| **`GSE309375`** (local parquet) | **`7` post-CAR-T relapsed pseudobulks** (`4 CART22 PB` vs `3 CART19 BM`) | Descriptive only (`p = NaN`) — tissue compartment confounds cohort. |

---

## 4. Sensitivity, Benchmark, CellGemma Audit & 16-Rule QC

- **Sensitivity (`phase46_47_sensitivity_analysis.csv`):**
  - `±25%` weight perturbation (`100` deterministic draws): **`median_rho = 0.9950`** (`min_rho = 0.9800`), **`Panobinostat -> MS4A1` stays Rank `#1` in `100 / 100` draws**.
  - **Leave-one-dataset-out & cell-line exclusion:** Dropping **`GSE78234`** or **`KOPN-8`** collapses `MS4A1` (`0.225 -> 0.000`, Rank `111`) and `CD22` (`0.055 -> 0.000`, Rank `112`) — transparently confirming dependence on a single `KOPN-8` cohort!
- **Methodological benchmark (`phase46_47_benchmark_comparison.csv`, NO ground-truth restoration labels):**
  - `v2` vs `Phase 29`: Spearman `rho = 0.8182`; `v2` is the **only** evaluated strategy that both penalizes missing safety data and eliminates primary-target potency inflation. `CellGemma` unvalidated vector is constant `0.0` (all tied, uninformative).
- **CellGemma Fisher overlap (`GSE130819` CART19 CRISPR long-term):**
  - Positive escape (`LFC >= +1.5`, `1` gene): `0` overlap (`OR = 0.0, p = 1.0`).
  - `|LFC| >= 1.5` (confounded by `80%` global depletion): `879 / 1,307` overlap (`OR = 0.4867, p = 1.0`).
  - `cellgemma_weight` remains strictly **`0.00`**.
- **Automated 16-rule QC (`qc_controls.py`):** **`16 / 16` passed (`all_critical_passed = True`)**, including `18/18` historical manifests (`292/292 OK`, `0` bad, `0` missing).

---

## 5. Required Prospective Experiments & Remaining Limitations

1. **Zero post-treatment surface-protein restoration or CAR-T cytotoxicity data exist** (`L3`–`L7` empty; Phase 37/38 remain `AWAITING_REAL_EXPERIMENTAL_DATA` / `AWAITING_REAL_BULK_RNASEQ_DATA`).
2. **Minimum falsifiable wet-lab milestone:** Run Phase 36 Gates `G1`–`G4` (`H3K27ac` PD, live fraction `>= 70%` + `FSC-A`, `RT-qPCR`, calibrated `MESF`/`%+` surface flow + `AB-POS`/`KO-NEG`, multiplexed `CD19`/`CD22`/`MS4A1`/`CD33`/`CD276`) testing **`Panobinostat` in `KOPN-8` (plus `REH`/`SEM`/`NALM6`)** — and consider adding **`Entinostat`** (`GSE297397` `CD22` `+1.464` in `NALM6`) as a parallel selective-HDAC1/2 arm once protocol-reviewed by qualified laboratory personnel.
3. **Headless browser disclosure:** Dashboard verification used Streamlit `AppTest` only (not live visual browser screenshots).
4. **No clinical toxicity, clinical safety, or clinical efficacy claims** are supported.
