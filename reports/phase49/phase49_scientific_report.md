# Phase 49 — Independent Patient-Level Validation, Surface Antigen Evidence & L0-L7 Decisions

**Project:** *CellGemma-Guided Discovery of Drugs That Restore CAR-T Target Antigens in Treatment-Resistant B-ALL*  
**Branch:** `main` | **Base Commit:** `76843510c23150387b63e9527526fbfb542c17d9` (`7684351`)  
**Experimental Status:** **`AWAITING_REAL_EXPERIMENTAL_DATA`** (`0` post-treatment surface-protein, washout, or CAR-T functional assays performed)  
**Preservation Guarantee:** Frozen Phase 29, Phase 46-47, and Phase 48 outputs untouched (`20` manifests, `327` OK, `0` bad, `0` missing).  
**CellGemma Weight:** `0.00` (unvalidated out-of-context emissions).

---

## 1. Headline Findings & New Public Datasets Downloaded

Phase 49 queried NCBI GEO, BioStudies/ArrayExpress, PRIDE, and EuropePMC and downloaded **84.62 MB** of verified public data into gitignored `data/raw/geo/phase49/`:

- **`GSE138177` (`PMID: 32733069`, pro-B MLL-r `RS4;11` & `SEM` bortezomib-resistant, `n=1`/drug arm EXPLORATORY ONLY — zero p-value claimed):**
  - `RS4;11` resistant + `LBH589` (Panobinostat, `n=1`): **`CD19` `67.31 -> 11.01` FPKM**, **`CD22` `106.97 -> 21.35`**, **`CD72` `111.01 -> 9.28`**, **`IKZF1` `76.73 -> 8.37`**, `MS4A1` `0.33 -> 1.36`, `CDKN1A` `9.31 -> 73.27`.
  - `RS4;11` resistant + `SAHA` (Vorinostat, `n=1`): `CD19` `67.31 -> 9.07`, `CD22` `106.97 -> 17.97`, `CD72` `111.01 -> 8.91`, `IKZF1` `76.73 -> 5.64`.
  - `SEM` resistant + `LBH589` (`n=1`): `MS4A1` `0.00 -> 0.01` (no rescue!), `CD19` `158.63 -> 156.18`, `CD22` `112.92 -> 110.84`.
- **`GSE302493` (Adult B-ALL PDLTC `ALL-BV` CITE-seq / BD AbSeq):** Real baseline **untreated** single-cell surface protein (`CD19`, `CD22`, `CD33`, `CD38`, `CD81`) paired with WTA RNA (`status=OK`, `n_cells=21522`, `patient_count=1`) plus `CD44-neg` vs `CD44-pos` bulk sorts (`n=3` vs `3`). **NOT post-drug surface restoration.**
- **`GSE297398` (`PMID: 42328790`):** CUT&Run metadata companion (`47` NALM6 samples) establishing the `ARID5B-HDAC1/2` repressor-complex context (peaks not downloaded; **does NOT prove `ARID5B` mediates Entinostat**).
- **`GSE26789` (`PMID: 22307227`):** Companion untreated primary B-ALL/T-ALL + xenograft baseline arrays (zero drug-treated arrays).
- **Audited & Excluded External Hits:** `GSE262394` (murine T-cell ADT), `GSE314616` (T-cell BiTE ADT without Core-5), `GSE298663` (CAR-T T-cell metabolism +/- Rapamycin).
- **Critical External Gaps:** `0` additional `Entinostat` B-ALL RNA datasets; **`0` public post-drug B-ALL surface-protein datasets** across PRIDE (`4` queries = `0` projects), GEO, and BioStudies.

---

## 2. Deep Candidate Reassessments (Strictly Unpooled)

### Entinostat -> CD22 (`GSE297397`, `NALM6`, `500 nM`, `24 h`, `n=3`)
- `CD22`: `+1.4641` (`log2(x+1)`), `+1.5143` (`log2(CPM+1)`), `q_welch=0.00516`, `q_paired=0.03538`, `94.3th` percentile.
- Expression-decile-binned permutation null vs `ARID5B`-KO: `obs_rho=0.1185`, `null_mean=0.09971`, `null_sd=0.00802`, `z=2.34`, `perm_p=0.00399` (`mediation_claim_permitted = False`).
- Low-expression sensitivity: `DE >=10`: `36.84%`, `>=50`: `40.18%`.

### Romidepsin -> CD22 (`GSE234091`, `2 nM`, `16 h`)
- Fixed Phase 48 zero-inflated denominator: unfiltered `58,735`-row `Welch BH` DE = `0.0%` vs expressed (`mean FPKM >= 1.0`, `n=11717`) = **`0.3%` Welch / `0.0%` paired**.
- `NALM6 WT CD22`: `+0.9006` (`q_welch=0.00349`); `NALM6 TP53-KO CD22`: `+0.5831` (`q_welch=0.00075`); `RCH-ACV TP53-KO`: `+0.0226` (NS).
- Global transcriptional shift magnitude (`median |LFC|`): `NALM6 WT = 0.1478` vs `RCH-ACV TP53-KO = 0.141`.
- Unpooled cross-drug `Entinostat` vs `Romidepsin` concordance (`n=9540` matched expressed genes): `rho=0.7129`, `perm_p=0.002`.

### Panobinostat -> MS4A1 (`GSE78234` + `GSE26790` + `GSE138177 n=1`)
- `KOPN-8`: `MS4A1 +2.7958` (`q_welch=0.0247`); `CD22 +0.7361` (paired-only; `q_welch=0.176`).
- LODO/LOCO: Dropping GSE78234 OR KOPN-8 reduces positive significant B-ALL lines from 1 -> 0 (100% single-line KOPN-8 dependence!).
- Heterogeneity diagnostic (NOT pooled): `{'k_studies': 4, 'cochran_q': 247.655, 'df': 3, 'p_het': 0.0, 'i2_pct': 98.8, 'sign_concordance': '2/4 same sign (2+ / 2-)', 'pooled_estimate_reported': False, 'note': 'Heterogeneity diagnostic ONLY; incompatible microarray/FPKM/count scales are NOT meta-pooled into a single effect claim.'}`.
- **Pan-HDACi collateral warning:** Both `GSE77270` (`5` paired `CRLF2`-r PDXs + `Givinostat`: `EBF1 -1.425`, `PAX5 -0.738`, `CD19 -1.557`) and `GSE138177` (`RS4;11_res n=1` + `LBH589`/`SAHA`) demonstrate severe B-lineage identity suppression under pan-HDACi in specific subtypes.

---

## 3. Separate Phase 49 L0-L7 Decisions (Prospective Lab Triage — NOT Experimental Success!)

| Rank | Candidate | Drug Class | Level | Decision | Scope | RNA log2FC | Warnings |
| ---: | --- | --- | --- | --- | --- | ---: | --- |
| 1 | `P49::ENTINOSTAT::CD22` | `CLASS_I_HDACI` | **`L1`** | **`GO`** | `PROSPECTIVE_LAB_TRIAGE_ONLY_NOT_EXPERIMENTAL_SUCCESS` | `+1.464` | `SINGLE_LINE_DEPENDENCE_WARNING;STRESS_APOPTOSIS_OR_P21_CONFOUNDER;RNA_ONLY_NO_POST_TX_SURFACE_PROTEIN` |
| 2 | `P49::ROMIDEPSIN::CD22` | `CLASS_I_HDACI` | **`L1`** | **`GO`** | `PROSPECTIVE_LAB_TRIAGE_ONLY_NOT_EXPERIMENTAL_SUCCESS` | `+0.901` | `SINGLE_LINE_DEPENDENCE_WARNING;CROSS_MODEL_REPLICATION_CONTRADICTION;STRESS_APOPTOSIS_OR_P21_CONFOUNDER;RNA_ONLY_NO_POST_TX_SURFACE_PROTEIN` |
| 3 | `P49::DEXAMETHASONE::MS4A1` | `GLUCOCORTICOID` | **`L3`** | **`HOLD`** | `PROSPECTIVE_LAB_TRIAGE_ONLY_NOT_EXPERIMENTAL_SUCCESS` | `+0.926` | `ADVERSE_COLLATERAL_ANTIGEN_OR_LINEAGE_LOSS;CROSS_MODEL_REPLICATION_CONTRADICTION;STRESS_APOPTOSIS_OR_P21_CONFOUNDER;RNA_ONLY_NO_POST_TX_SURFACE_PROTEIN` |
| 4 | `P49::PANOBINOSTAT::MS4A1` | `PAN_HDACI` | **`L1`** | **`HOLD`** | `PROSPECTIVE_LAB_TRIAGE_ONLY_NOT_EXPERIMENTAL_SUCCESS` | `+2.796` | `SINGLE_LINE_DEPENDENCE_WARNING;ADVERSE_COLLATERAL_ANTIGEN_OR_LINEAGE_LOSS;CROSS_MODEL_REPLICATION_CONTRADICTION;STRESS_APOPTOSIS_OR_P21_CONFOUNDER;RNA_ONLY_NO_POST_TX_SURFACE_PROTEIN` |
| 5 | `P49::PANOBINOSTAT::CD22` | `PAN_HDACI` | **`L0`** | **`HOLD`** | `PROSPECTIVE_LAB_TRIAGE_ONLY_NOT_EXPERIMENTAL_SUCCESS` | `+0.736` | `SINGLE_LINE_DEPENDENCE_WARNING;ADVERSE_COLLATERAL_ANTIGEN_OR_LINEAGE_LOSS;CROSS_MODEL_REPLICATION_CONTRADICTION;PAIRED_ONLY_WELCH_FDR_NS;RNA_ONLY_NO_POST_TX_SURFACE_PROTEIN` |
| 6 | `P49::GIVINOSTAT::CD19_CD22_COLLATERAL` | `PAN_HDACI` | **`L1`** | **`NO-GO`** | `PROSPECTIVE_LAB_TRIAGE_ONLY_NOT_EXPERIMENTAL_SUCCESS` | `-1.557` | `UNRESOLVED_MISSING_SAFETY_NEVER_SAFE;ADVERSE_COLLATERAL_ANTIGEN_OR_LINEAGE_LOSS;RNA_ONLY_NO_POST_TX_SURFACE_PROTEIN` |
| 7 | `P49::VORINOSTAT::CD19_CD22` | `PAN_HDACI` | **`L0`** | **`NO-GO`** | `PROSPECTIVE_LAB_TRIAGE_ONLY_NOT_EXPERIMENTAL_SUCCESS` | `-1.370` | `ADVERSE_COLLATERAL_ANTIGEN_OR_LINEAGE_LOSS;RNA_ONLY_NO_POST_TX_SURFACE_PROTEIN` |
| 8 | `P49::DEXAMETHASONE::CD33` | `GLUCOCORTICOID` | **`L0`** | **`NO-GO`** | `PROSPECTIVE_LAB_TRIAGE_ONLY_NOT_EXPERIMENTAL_SUCCESS` | `+0.371` | `ADVERSE_COLLATERAL_ANTIGEN_OR_LINEAGE_LOSS;RNA_ONLY_NO_POST_TX_SURFACE_PROTEIN` |

> **Critical Separation:** Zero candidates reach `L4` (post-treatment surface protein), `L5` (durable post-washout surface), `L6` (CAR-T functional activity), or `L7` (independent experimental replication). `GO` on `Entinostat -> CD22` and `Romidepsin -> CD22` denotes **prospective wet-lab validation prioritization**, NOT proven antigen restoration or clinical efficacy.

---

## 4. Single-Cell Escape & Figures Generated

- **`GSE153697` fixed grouping (`n=1 patient`, `2919 cells`):** Both real FACS `hash.ID` populations (`{'T1-CD19pos': 1189, 'T2-CD19neg': 764, 'T1-CD19neg': 524, 'T2-CD19pos': 442}`) and `seurat_clusters` reported with explicit scRNA-seq dropout caveat (zero RNA != biologically surface-negative cell).
- **Generated real-data PNG figures (`reports/phase49/figures/`):**
  - `reports/phase49/figures/fig1_hdaci_class_comparison_heatmap.png`
  - `reports/phase49/figures/fig2_entinostat_arid5b_romidepsin_concordance.png`
  - `reports/phase49/figures/fig3_gse73578_patient_gc_trajectories.png`
  - `reports/phase49/figures/fig4_gse153697_hash_escape_dropout_caveat.png`
  - `reports/phase49/figures/fig5_panobinostat_ms4a1_probeset_forest.png`
  - `reports/phase49/figures/fig6_expanded_10antigen_safety_rna.png`

## 5. Limitations & Next Laboratory Milestone

- Zero public or private post-drug B-ALL surface-protein (`MESF` flow / CITE-seq / surfaceome), washout-durability, or CAR-T killing datasets exist in this repository (`AWAITING_REAL_EXPERIMENTAL_DATA`).
- `Entinostat` (`GSE297397`) and `Romidepsin` (`GSE234091`) lack independent patient/PDX validation cohorts.
- Next decisive step: run Phase 49 Templates `T1-T3` (calibrated multiplex `MESF` flow for `CD22`, `CD19`, `MS4A1`, `CD72`, `CD33`, `CD276` + viability + washout) across `NALM6`, `KOPN-8`, `RCH-ACV`, `REH`, `SEM`, and `RS4;11` before any CAR-T co-culture (`T4`).
