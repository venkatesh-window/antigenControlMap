# Scientific Validation Report — Phase 14

**Primary Disease Context:** B-cell acute lymphoblastic leukemia (B-ALL) / `CD19` antigen escape  
**Generalization / Control Contexts:** `CD22`, `MS4A1` (`CD20`), `CD79A`, `CD72`, `CD276` (`B7-H3`), `GPNMB`  
**Wet-Lab Confirmation:** **NONE** (`surface_cd19_restoration_proven = False`; `0` `EXPERIMENTALLY VALIDATED` claims)

## 1. Evidence Taxonomy

Every claim in this report uses one of seven strict labels:
- `COMPUTATIONALLY PREDICTED`: Derived from scoring/mechanistic annotations without direct experimental B-ALL confirmation.
- `PUBLIC-DATASET SUPPORTED`: Observed directly in downloaded public omics matrices (with stated sample size and caveats).
- `INDEPENDENTLY VALIDATED`: Replicated across held-out datasets lacking CellGemma pretraining overlap (`eligible_for_independent_claim = True`).
- `PROTEIN SUPPORTED`: Supported by proteomics or published protein assays (total lysate != surface protein).
- `SURFACE-PROTEIN SUPPORTED`: Supported by surface epitope assays (e.g., AbSeq/CITE-seq `pAbO` or surface biotin LC-MS/MS).
- `EXPERIMENTALLY VALIDATED`: Confirmed in prospective wet-lab rescue + CAR-T killing (**0 items** in this repository).
- `NOT EXECUTED` / `INSUFFICIENT EVIDENCE`: Pending free cloud GPU or lacking primary data.

## 2. Key Empirical Discoveries in Phase 14

### 2.1 `GSE153697` — Relapse `CD19`-Negative Sorted Cells Retain B-Cell Identity & `CD19` mRNA (`PUBLIC-DATASET SUPPORTED`, `n=1` patient)
Source: `reports/phase14/gse153697_subclone_contrasts.csv`, `reports/phase14/multimodal_analysis_manifest.json`.
- `T1-CD19pos` (`1,189` cells): B-cell identity mean `0.9579`, `CD19` mean log1p `1.2191` (`71.4%` nonzero), `CD22` `0.4706`.
- `T1-CD19neg` (`524` pre-existing): B-cell identity mean `0.1368`, `CD19` mean log1p `0.0811` (`4.77%` nonzero), `CD22` `0.0470` (`approx_log2fc = -1.6418` vs `T1-CD19pos`).
- `T2-CD19pos` (`442` relapse): B-cell identity mean `1.0931`, `CD19` mean log1p `0.6204` (`36.2%` nonzero), `CD22` `0.5019`.
- `T2-CD19neg` (`764` relapse): B-cell identity mean **`1.1330`**, `CD19` mean log1p **`0.6035` (`46.47%` nonzero)**, `CD22` **`0.6139`** (`T2-CD19neg` vs `T2-CD19pos` `CD19 approx_log2fc = -0.0244`, Cliff's delta `+0.0314`; vs `T1-CD19pos` `CD19 approx_log2fc = -0.8881`, `CD22 +0.2067`).
- **Interpretation:** In this single patient, the pre-existing `T1-CD19neg` fraction lacked B-lineage transcripts, whereas the post-CAR-T `T2-CD19neg` sorted relapse population retained full B-cell identity (`PAX5 0.6832`, `EBF1 1.1652`, `CD79A 1.9087`) and nearly half expressed detectable `CD19` mRNA — consistent with post-transcriptional, splicing, or surface-trafficking escape rather than pure lineage loss. Intron retention cannot be tested without raw SRA BAMs (`PRJNA643723`).

### 2.2 Domizi et al. (2025) CITE-seq (`MENDELEY_X6KKJP7XYV`) — Dramatic Surface `CD19` Protein Collapse Despite Minimal RNA Change (`SURFACE-PROTEIN SUPPORTED`, `n=3` matched pairs)
Source: `reports/phase14/mendeley_pre_vs_relapse_pairs.csv`, `reports/phase14/mendeley_citeseq_paired_concordance.csv` (`32,973` singlets).

| Patient Pair | Cells (Pre / Rel) | `CD19` RNA Mean log1p (Pre -> Rel, delta) | `CD19` AbSeq Surface CLR (Pre -> Rel, delta) | `CD19` Single-Cell `rho` (Pre -> Rel) | `IKZF1` RNA Mean log1p (Pre -> Rel, delta) |
| --- | ---: | --- | --- | --- | --- |
| `CHP105 -> CHP105R` | `216 / 2,316` | `0.2289 -> 0.2594 (+0.0305)` | `0.2645 -> -2.1177 (-2.3822)` | `+0.4909 -> -0.1042` | `0.1291 -> 0.3022 (+0.1731)` |
| `CHP136 -> CHP136R` | `2,298 / 1,963` | `0.2760 -> 0.1515 (-0.1245)` | `1.4915 -> -1.4377 (-2.9292)` | `+0.3212 -> -0.1176` | `0.2817 -> 0.1298 (-0.1519)` |
| `UP29B -> UP29BR` | `4,438 / 3,741` | `0.3007 -> 0.1714 (-0.1293)` | `0.9495 -> -1.5922 (-2.5417)` | `+0.2601 -> -0.1182` | `0.1751 -> 0.1354 (-0.0397)` |

- Healthy bone-marrow bridge `BM17492` (`Cartridge1–3`): `CD19` single-cell RNA-vs-AbSeq `rho = 0.0756–0.1455` (`97.42%–99.68%` AbSeq+), vs `MS4A1` `rho = 0.6246–0.6631`.
- **Core scientific finding:** Across **all 3** matched primary pre/relapse pairs, surface `CD19` AbSeq protein collapsed by **`-2.3822` to `-2.9292` CLR units** while mean `CD19` RNA changed by only **`+0.0305` to `-0.1293` log1p units**, and within-sample single-cell RNA-to-surface correlation inverted from positive pre-treatment (`+0.2601` to `+0.4909`) to negative at relapse (`-0.1042` to `-0.1182`). This proves quantitatively that **RNA-only evaluation fails to track surface `CD19` loss in relapsed primary B-ALL**. Note: `n=3` matched patient pairs; single-cell counts are **not** independent patients.

### 2.3 `GSE225755` IKAROS 2025 SuperSeries (`n=3` B-ALL lines, `0` patients)
Source: `reports/phase14/ikaros_2025_rna_atac_integration.csv`.
- `shIKZF1` vs WT across `NALM6`, `REH`, `SUP-B15` (`12` ATAC `narrowPeak.gz` + `12` RNA libraries):
  - `CD19`: cis25kb ATAC `+0.0301`, prom2kb `-0.0045`, RNA `-0.2586` (BH FDR `0.5117`).
  - `CD22`: cis25kb ATAC `+0.1596`, RNA `-0.6826` (FDR `0.4677`).
  - `MS4A1`: cis25kb ATAC `+0.0916`, prom2kb `-0.1796`, RNA `-0.5916` (FDR `0.4677`).
  - `SPPL3`: cis25kb ATAC `-0.1078`, RNA `-0.1846` (nominal `p = 0.00098`, BH FDR **`0.0187`** — the only panel gene reaching FDR < 0.05 in `GSE225754` RNA!).
  - `PAX5`: cis25kb ATAC `+0.1683`, RNA `+0.2851` (nominal `p = 0.0145`, FDR `0.1376`).
  - `ZNF143`: cis25kb ATAC `-0.1900`, RNA `-0.0754` (FDR `0.4677`).
  - `CUL1`: cis25kb ATAC `-0.1723`, RNA `-0.0843` (FDR `0.4677`).

### 2.4 `GSE176418` NALM-6 Co-Culture (`0` patients, 1 exp/arm)
Source: `reports/phase14/gse176418_rna_atac_programs.csv`.
- Descriptive RNA shift (CAR-T 24h vs Ctrl-T, `495` vs `233` cells): `CD19` `+0.3788`, `CD69` `+0.7723`, `IRF4` `+0.3131`, `CD83` `+0.2889`, `IKZF1` `+0.2334`, `CUL1` `+0.2061`, `MKI67` `-0.4029`. Within CAR-T cells (`CD19`-low vs `CD19`-high): `CD19` `-1.0349`, `CD83` `+0.5158`, `CD72` `-0.3576`, `CD79A` `-0.3566`, `RHOA` `-0.2686`, `PRDX1` `-0.2175`.
- scATAC (`245` CAR-T cells only, `0` controls): `PAX5` cis25kb mean `71.40` (4 peaks), `TCF3` `62.40` (7), `CD72` `61.54` (7), `CD19` `51.32` (7). Control ATAC comparisons remain `NaN`.

## 3. Dual-Atlas Healthy-Tissue Safety (`GTEx v8` vs `HPA v24+`)

Source: `reports/phase14/gtex_v8_safety_summary.csv` and `reports/phase14/phase14_regulator_ranking.csv`.

- **Major Phase 14 Safety Catch — `PRDX1` (Rank #5):** `GTEx v8` reveals ubiquitous expression in **`51 / 51`** non-lymphoid tissues `>= 10 TPM` (max **`790.598 TPM`**, `Esophagus_Mucosa`; whole blood `52.979 TPM`), whereas `HPA` was missing for `PRDX1` in the earlier summary column. Systemic `PRDX1` modulation carries high off-target risk.
- **Most B-lineage restricted among Top 6:**
  - `PAX5` (#1): `0/51` non-lymphoid `>= 10 TPM` (max `4.087`, `Small_Intestine_Terminal_Ileum`; blood `0.86`).
  - `BTK` (#3): `1/51` (max `17.428`, `Lung`; blood `28.488`).
  - `IKZF1` (#6): `2/51` (max `11.056`, `Small_Intestine_Terminal_Ileum`; blood `30.062`).
- **Broad non-lymphoid expression & essentiality cautions:** `EBF1` (#2, `21/51`, max `61.128`), `ZNF143` (#4, `25/51`, pan-essential Chronos `-0.5511` / B-cell `-0.7111`), `CD81` (#7, `51/51`, max `1119.46`), `CUL1` (#20, `51/51`, pan-essential `-0.7009`), `NUDT21` (#17, `51/51`, pan-essential `-1.7144`), `SRSF3` (#21, `51/51`, pan-essential `-2.5719`), `SPPL3` (#13, `47/51`), `RHOA` (#16, `51/51`, max `994.224`).
- RNA expression in healthy tissues is a preclinical screening proxy, **not** direct CAR-T clinical toxicity proof.

## 4. Six-Pillar Ranking Stability & Surface-Proof Ceiling

Source: `reports/phase14/phase14_regulator_ranking.csv`, `reports/phase14/phase14_ranking_stability.json`.

| Rank | Gene | Phase 14 Index (95% Bootstrap CI) | Safety Tier | Evidence Label | GTEx `>=10 TPM` | Surface Proven |
| ---: | --- | --- | --- | --- | ---: | --- |
| 1 | `PAX5` | `0.6926` (`0.5257–0.7000`) | `FAVORABLE_PRECLINICAL_SELECTIVITY` | `PUBLIC-DATASET SUPPORTED` | `0/51` | `False` |
| 2 | `EBF1` | `0.6251` (`0.4496–0.7000`) | `FAVORABLE_PRECLINICAL_SELECTIVITY` | `PUBLIC-DATASET SUPPORTED` | `21/51` | `False` |
| 3 | `BTK` | `0.5788` (`0.3416–0.7000`) | `FAVORABLE_PRECLINICAL_SELECTIVITY` | `PUBLIC-DATASET SUPPORTED` | `1/51` | `False` |
| 4 | `ZNF143` | `0.5494` (`0.3967–0.7000`) | `LOW_SAFETY_ESSENTIAL` | `PUBLIC-DATASET SUPPORTED` | `25/51` | `False` |
| 5 | `PRDX1` | `0.5058` (`0.3536–0.6947`) | `MODERATE_CAUTION` | `COMPUTATIONALLY PREDICTED` | `51/51` | `False` |
| 6 | `IKZF1` | `0.5043` (`0.3643–0.6729`) | `MODERATE_CAUTION` | `PUBLIC-DATASET SUPPORTED` | `2/51` | `False` |

- Scores remain capped at **`0.70`** until direct surface-protein restoration evidence exists. All Top 6 ranks remain identical to Phase 13 (`delta = 0.0`), reflecting strict refusal to inflate scores without new direct perturbation or surface-rescue evidence.
- Multi-seed ranking stability Spearman `rho`: `seed_42 = 0.9844`, `seed_123 = 1.0000`, `seed_2026 = 0.9935`.

## 5. Two-Route Drug Ranking & Secondary Antigen Escape Risk

- **Two-Route Scoring (`85` compounds = 82 Phase 13 + `IBRUTINIB`, `PEVONEDISTAT`, `INGENOL MEBUTATE`):**
  - `REGULATOR_ROUTE_ONLY_HYPOTHESIS`: **`44`**
  - `INSUFFICIENT_EVIDENCE`: **`41`**
  - `HIGH_CONFIDENCE_TWO_ROUTE`: **`0`** (Route 1 CellGemma is `NOT EXECUTED`)
  - Leading hypotheses (max confidence `0.3825/1.0`, zero clinical recommendations): `TIRABRUTINIB` (`0.3825`), `Tirabrutinib (hydrochloride)` (`0.3825`), `IBRUTINIB` (`0.3450`), `PEVONEDISTAT` (`0.3350`), `5-Azacytidine` (`0.3325`), `Belinostat` (`0.3325`), `Bortezomib` (`0.3325`), `Lenalidomide (hemihydrate)` (`0.3325`), `Fostamatinib` (`0.3075`), `Decitabine` (`0.2875`), `INGENOL MEBUTATE` (`0.2800`).
- **Secondary Antigen Risk (`10` cohorts; `reports/phase14/phase14_secondary_antigen_risk.csv`):**
  - `GSE221273 (MALT1 MI-2, n=12 lines)`: risk **`1.00 UNACCEPTABLE_COLLATERAL_LOSS`** (`CD22`, `MS4A1`, `CD79A`, `CD72` all downregulated).
  - `GSE225754 (shIKZF1, n=3 lines)`: risk **`0.30 NOMINAL_DOWNREGULATION_WATCH`**.
  - `GSE34880 (Vorinostat, n=6 patients)`: risk **`0.20 NOMINAL_DOWNREGULATION_WATCH`** (`CD22 -1.3703`).
  - `GSE212591 (Decitabine, n=6 KMT2A-r lines)`: risk **`0.15 CHECKPOINT_INDUCTION_RISK`** (`CD276 +1.3024`).
  - `GSE78234 (Panobinostat, n=3 lines)`: risk **`0.10 NOMINAL_DOWNREGULATION_WATCH`** (`CD72 -0.4886`).
  - `GSE153697`: `DESCRIPTIVE_SINGLE_PATIENT_NOT_SCORED` (`n=1` patient).

## 6. AntigenBench & Leakage Audit

Source: `reports/phase14/antigenbench.csv`, `reports/phase14/antigenbench_metrics.json`, `reports/phase14/phase14_leakage_audit.csv`.
- **AntigenBench (`6` records; strict grade separation):**
  - Verified regulator perturbations (`Grade A`): `AB-01` `NUDT21` (rank `#17`), `AB-02` `ZNF143` (rank `#4`); Baseline biology anchor (`Grade B`): `AB-04` `CD81` (rank `#7`); Unverified/data-blocked drug hypotheses (`Grade C`): `AB-03` `CUL1`/`PEVONEDISTAT` (reg `#20`, drug `#4`), `AB-05` `BTK`/`IBRUTINIB` (reg `#3`, drug `#3`, `GSE169152` quarantined), `AB-06` `PRKCD`/`INGENOL MEBUTATE` (drug `#11`).
  - **Metrics:** Top-5 regulator recovery `2/5` (`ZNF143`, `BTK`); Top-10 regulator recovery `3/5` (`+CD81`); Top-5 drug recovery `2/3` (`IBRUTINIB`, `PEVONEDISTAT`); shortlist reduction ratio `0.1176`; two-route improvement `NOT EXECUTED`.
- **Leakage Audit (`25` rows):** Five pretraining-overlapping datasets (`TAHOE_100M`, `FIGSHARE_29498366`, `GSE92742`, `GSE139944`, `GSE133344`) are marked `cellgemma_pretraining_overlap = True` and `eligible_for_independent_claim = False`. `CYTOBANK_121064/121078/121091` and `GSE169152` are blocked/excluded (`eligible_for_independent_claim = False`).
