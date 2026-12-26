# Phase 48 — Comprehensive Validation, Five-HDACi Comparison, Single-Cell Escape & Experimental Readiness Report

**Project:** *CellGemma-Powered Antigen Control Map* (`antigenControlMap`)  
**Branch:** `main` | **Base Commit:** `5f22b4041fcae26e92ca9ef5ffbeed3c4b3d9b6a` (`5f22b40`)  
**Experimental Status:** **`AWAITING_REAL_EXPERIMENTAL_DATA`** (`0` wet-lab surface-protein or CAR-T assays performed)  
**Preservation Guarantee:** Frozen Phase 29 and Phase 46–47 outputs remain completely unmodified (`19/19` historical manifests, `311/311 OK`, `0` bad, `0` missing).

---

## 1. Headline Discoveries From Newly Integrated Real Public Datasets

Phase 48 expanded validation with **`25.25 MB`** of newly downloaded, SHA-256-verified public GEO data (`GSE234091`, `GSE77270` in gitignored `data/raw/geo/phase48/`) plus existing local cohorts (`GSE34880`, `GSE304223`, `GSE153697`, `MENDELEY_X6KKJP7XYV`, `GSE255306`), yielding **five independent HDAC-inhibitor studies** in B-ALL:

| HDACi / Drug | Study & Model | Key Core-5 & Lineage Findings (Strictly Unpooled) | Implication |
| --- | --- | --- | --- |
| **Panobinostat** *(pan-HDAC)* | `GSE78234` (`KOPN-8`/`REH`/`SEM`, `24 h`, `n=4`) + `GSE26790` (`TOM-1`, `6 h`, `n=3`) | `KOPN-8`: `MS4A1 +2.796` (dual), `CD22 +0.736` (paired-only); `REH`/`SEM` NS; `TOM-1` `6 h` trend up NS (`CD22 +0.573`, `MS4A1 +0.332`); `MOLT-4` T-ALL `CD33 -0.741` (`q_welch=0.0055`) | **`MS4A1`: `CONDITIONAL_GO`**, **`CD22`: `HOLD`** (single-line `KOPN-8` dependence) |
| **Entinostat** *(class-I HDAC1/2/3)* | `GSE297397` (`NALM6`, `500 nM`, `24 h`, `n=3`, `CHEMBL27759`) | **`CD22`: `849.5/862.1/795.9 -> 2100.6/2284.7/2680.1` (`+1.464` log2, `q_welch=0.00535`, `95.7th` pct!)**, `CD19` flat (`+0.008`), `MS4A1 +1.752` (low count, `0.053`), `CD33 +1.188`. Confounders: **`CDKN1A +1.440`**, **`PMAIP1 +1.283`**, **`PAX5 -0.670`**; partial `ARID5B`-KO phenocopy (**`rho = 0.1185, p = 5.27e-39`**) | **Separate Phase 48 record (`P48::ENTINOSTAT::CD22`): `CONDITIONAL_GO` (`L2`)** |
| **Romidepsin** *(class-I HDAC)* | **`GSE234091`** (`NALM6 WT`/`TP53-KO`, `RCH-ACV`, `2 nM`, `16 h`, `n=3`, FPKM) | **`NALM6 WT`:** **`CD22` `8.98 -> 17.64 FPKM` (`+0.901` log2, `q_welch=0.00202`, `q_paired=0.00009`, `RNA_UP`!)**, `CD19` flat (`-0.115`), `CD33` flat (`-0.108`). **`NALM6 TP53-KO`:** **`CD22` `11.40 -> 17.57 FPKM` (`+0.583` log2, `q_welch=0.00045`, `RNA_UP`!)**. **`RCH-ACV`:** NO `CD22` change (`+0.074`/`+0.023`, NS). **`COMBO ROM+AraC`:** `CD22 +0.888`, **`CD19 -0.222` (`RNA_DOWN`)**, `CD33 +0.442` (`RNA_UP`). | **Independently replicates class-I HDACi -> `CD22` in `NALM6` (and proves `TP53`-independence!), while confirming cell-line specificity (`RCH-ACV` null)!** |
| **Givinostat** *(pan-HDAC)* | **`GSE77270`** (`5` paired `CRLF2`-r BCP-ALL PDXs, `0.2 uM`, `6 h`, `16.04%` DE) | **`EBF1 -1.425` (`q_paired=0.00010`, `RNA_DOWN`)**, **`PAX5 -0.738` (`q_paired=0.01155`, `RNA_DOWN`)**, **`CD19 -1.557` (`p_paired=0.0143`, `q_paired=0.0540`, `q_welch=0.0217`)**, `IKZF1 -1.464`, `MS4A1 -0.794` (NS), `CD22 +0.086` (flat) | **Critical collateral warning:** pan-HDACi can suppress `CD19`/`PAX5`/`EBF1` in `CRLF2`-r PDXs! |
| **Vorinostat** *(pan-HDAC)* | `GSE34880` (`3` primary ALL pairs `1 uM` + `REH` `0/0.5/1/2.5 uM`, `n=1`/dose) | Primary pairs: all NS (`CD19 -0.042`, `CD22 -1.370`, `MS4A1 +0.043`, `CD276 +0.293`, all `q_paired >= 0.80`). | `INSUFFICIENT_EVIDENCE` (`L1`) |
| **Albendazole** *(repurposed)* | `GSE304223` (`NALM6`, `n=3`) | All NS (`CD19 +0.212`, `CD22 -0.111`, `MS4A1 +0.202`, `q_welch >= 0.065`) | `INSUFFICIENT_EVIDENCE` (`L1`) |

**PRIDE Proteomics Search Result:** `0` matching projects across all `4` PRIDE keyword queries (`panobinostat ALL`, `B-ALL surfaceome`, `entinostat leukemia`, `CD19 CAR-T B-ALL`) — confirming public post-drug B-ALL surfaceome proteomics remains genuinely absent!

---

## 2. Single-Cell Antigen Escape Heterogeneity (`GSE153697`, `n=1` Patient, `2,919` Cells)

Cell-level distribution analysis (`phase48_gse153697_coexpression_neg_fracs.csv`) exposes massive subpopulation heterogeneity obscured by bulk averages (with explicit scRNA-seq dropout caveat — NOT surface protein!):
- Clusters `0` (`n=1,134`) & `1` (`n=794`): `20.55%` / `23.43%` `CD19- CD22-`; `17.90%` / `21.91%` triple-negative (`CD19- CD22- MS4A1-`); only `4.94%` / `4.66%` triple-positive.
- Cluster `2` (`n=578`): **`95.16%`** `CD19- CD22-` (`94.29%` triple-negative).
- Clusters `3` (`n=306`), `4` (`n=60`), `5` (`n=47`): `48.37%`, `48.33%`, and `80.85%` `CD19- CD22-`.
- Combined with Mendeley pre/relapse AbSeq (`CD19` surface drops `-2.38` to `-2.93` CLR despite minimal RNA change), bulk mean RNA increases cannot guarantee elimination of antigen-negative escape clones.

---

## 3. Multi-Signature CellGemma Overlap Benchmark (Weight Strictly `0.00`)

| Independent Signature | Universe | CG in Univ | Hits | Overlap | Odds Ratio | One-Sided Fisher `p` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `GSE297397_Entinostat_absLFC_ge_1` | `12,667` | `1,089` | `1,252` | `168` | **`1.7659`** | **`0.0000`** (`< 1e-4`) |
| `GSE297397_ARID5B_KO_absLFC_ge_1` | `12,248` | `1,041` | `1,295` | `127` | `1.1943` | `0.0436` |
| `GSE130819_CART19_pos_escape_LFC_ge_1_5` | `19,112` | `1,307` | `1` | `0` | `0.0000` | `1.0000` |

> **Honest Interpretation (Zero Overclaim):** Both Phase 27 CellGemma prompts and `GSE297397` derive from **`NALM6`**, and `CellGemma` emits highly expressed, dynamically regulated genes. Therefore, the `OR = 1.77` overlap is **confounded by same-line baseline expression and general perturbation responsiveness** — it does **not** validate `CellGemma` as a causal antigen-restoration predictor. **`cellgemma_weight` stays strictly `0.00`** pending expression-matched null tests and a B-ALL-matched decoder.

---

## 4. Drug-Class Separation & Experimental Readiness Engines

- **Drug-class separation (`phase48_drug_class_catalog.csv`):** Explicitly separates **expression-modulating small molecules** (`Panobinostat`, `Entinostat`, `Romidepsin`, `Givinostat`, `Vorinostat`, `DNMTi`, `Albendazole`, `Dexamethasone`, `Malt1-Mi2`) from **cytolytic/targeting biologics** (`RITUXIMAB`, `BLINATUMOMAB`, etc.).
- **Reusable experimental validation engines (`src/pipeline/phase48/surface_and_cart_workflows.py`):**
  - `validate_surface_flow_table()`: enforces antibody clone, instrument, `MESF` calibration standard, FMO/compensation controls, live-singlet viability `>= 70%`, `%+` bounds, and `missing != zero`.
  - `analyze_cart_functional_table()`: subtracts direct drug lysis, tracks `UTD` and `KO-NEG` specificity, computes `MESF` vs net-lysis Spearman correlation, and requires `>= 2` independent donors for `L5` control completeness.
  - `evaluate_dose_time_washout()`: 4PL `EC50`/`IC50` with bootstrap 95% CIs (refuses `< 4` doses!), viability-adjusted antigen response, washout retention, and in-vitro selectivity index (zero clinical dose claims).
  - `validate_combination_matrix_submission()`: refuses non-paired single-drug synergy claims and missing `0.0` control margins.
  - `compute_pilot_sample_size_guidance()`: RNA-variance anchors yield `n=3` paired min (`cohens_dz`: `9.06` `MS4A1`, `3.87` `CD22`, `5.60` `Entinostat CD22`) — **pilot flow-cytometry variance is still required for definitive power calculations**.

---

## 5. Remaining Limitations & Next Laboratory Milestone

- **Zero real wet-lab surface-protein, viability, washout, or CAR-T killing data exist** (`AWAITING_REAL_EXPERIMENTAL_DATA`; `L3`–`L7` empty).
- **Highest-value next experiment (after qualified lab review):** Parallel Phase 36 Gates `G1`–`G4` calibrated `MESF` flow-cytometry + viability + `CD19`/`CD22`/`MS4A1`/`CD33`/`CD276` collateral multiplex panel comparing **(a) `Panobinostat` in `KOPN-8` (`+ REH/SEM/NALM6`)** and **(b) `Entinostat` (`+ Romidepsin` comparator) in `NALM6` (`+ KOPN-8/RCH-ACV`)** — explicitly monitoring `CD19`/`PAX5`/`EBF1` suppression seen in `GSE77270` PDXs!
- Dashboard verification uses headless Streamlit `AppTest` only (no live visual browser screenshots).
