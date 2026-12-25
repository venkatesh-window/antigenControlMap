# Scientific Validation Report — Authoritative Summary (Through Phase 29)

**Latest Authoritative Commit:** `68b8609441917a87f35a4b432dcf8568217f80ca`  
**Primary Disease Context:** B-cell acute lymphoblastic leukemia (B-ALL) / `CD19` antigen loss  
**Core-5 Antigen Panel (Phases 18–29):** `CD19`, `CD22`, `MS4A1` (`CD20`), `CD33`, `CD276` (`B7-H3`)  
**Extended Context Panel:** `CD79A`, `CD72`, `CD81`, `CD38`, `GPNMB`  
**Post-Treatment Surface-Antigen Restoration:** **`NOT EXPERIMENTALLY MEASURED` (`0` assays)**  
**CAR-T Cytolysis / Efficacy Validation:** **`NOT PERFORMED` (`0` assays)**

## 1. Authoritative Phase 29 Integrated Validation Outcome

Source: [reports/phase29/phase29_integration_report.md](reports/phase29/phase29_integration_report.md), [reports/phase29/phase29_candidate_prioritization.csv](reports/phase29/phase29_candidate_prioritization.csv), [reports/phase29/phase29_adverse_and_unresolved_watchlist.csv](reports/phase29/phase29_adverse_and_unresolved_watchlist.csv).

- **Total evaluated hypotheses:** **`296`** (`285` prioritization queue + `11` adverse/discordant/checkpoint/unresolved watchlist).
- **Confidence tiers:** **`HIGH = 0` (blocked)**, **`MODERATE = 2`**, **`LOW = 224`**, **`INSUFFICIENT_EVIDENCE = 70`**.
- **CellGemma scoring weight:** **`0.0`** (`0/13` B-ALL-matched decoders; Phase 28 QC: `17/17` `PASS_WITH_QC_FLAGS`, `11/17` potentially truncated, `6/17` early-stopped with `0` DOWN, `113` dropped signed tokens, `CD19` `0/17`).
- **Lead computational hypotheses (RNA-only; NOT proven surface restoration):**
  1. **`Panobinostat -> CD22` (`MODERATE`, score `0.3550`):** `GSE78234` `GPL570` RMA (`n=4 vs 4`), significant in **`KOPN-8` only** (`+0.7361` delta RMA log2, **paired BH `padj = 0.0300`**, **Welch BH `adjusted_p_value_welch = 0.1760`** — fails unpaired Welch FDR); non-significant in `REH`/`SEM`. ChEMBL (`CHEMBL483254`, `+0.12` component) supports primary-target pan-HDAC biochemical potency, not direct `CD22` binding.
  2. **`Panobinostat -> MS4A1` (`MODERATE`, score `0.3550`):** `GSE78234` `GPL570` RMA (`n=4 vs 4`), significant in **`KOPN-8` only** (`+2.7958` delta RMA log2, **paired BH `padj = 0.0073`**, **Welch BH `adjusted_p_value_welch = 0.0247`**); non-significant in `REH`/`SEM`. Post-treatment surface protein not measured. ChEMBL supports pan-HDAC potency, not direct `MS4A1` binding.
  3. **`Dexamethasone -> CD33` (`LOW`, score `0.1200` — downgraded from `MODERATE`):** Both `RNA_UP` sublines (`NALM6 +1.8440`, `REH-GCR +2.1867`) come from **one** `n=2 vs 2` dataset (`GSE214319`; orthogonal author VST `NALM6 padj = 0.0916`). Same-dataset `CD22` (`NALM6 -1.2577`, `REH-GCR -2.4940`) and `CD19` (`REH-GCR -2.4254`) downregulation triggers fail-closed `MODERATE` disqualification (`-0.08` penalty). Flagged `NOT_IN_PHASE14_RISK_TABLE` and `MISSING_FROM_LOCAL_SAFETY_PANEL`.
- **Quarantined watchlist (`11` direct-drug rows):** All `5` `Malt1-Mi2` rows (`UNRESOLVED_CHEMBL_ID`; collateral RNA loss `risk = 1.0`), `Dexamethasone -> CD19` (`MIXED_LINE_DISCORDANT_RNA`), `Dexamethasone -> CD22` (`ADVERSE_SIGNAL_RNA_DOWN`), `Panobinostat -> CD33` (`ADVERSE_SIGNAL_RNA_DOWN` in `SEM`), and `CD276` checkpoint-caution rows (`Decitabine`, `5-Azacytidine`, `Vorinostat`).
- **Key Phase 27 RNA/CROP-seq separation:** `GSE214319` PyDESeq2 (`n=2 vs 2`, `REH-WT` mean-fit Jaccard `0.0041`; `CD276` low-count filtered) is primary and kept strictly separate from author VST (`is_primary_for_dataset = False`), `GSE78234` RMA (`n=4`), `GSE272398` RSEM-DESeq2 (`n=2 vs 2` per sgRNA contrast; `6` libraries total), and `E-MTAB-13204` (`NALM6_noNK`, `n_bio_rep = 1` single pooled lane).
- **Protein modality separation:** Baseline surface AbSeq (`MENDELEY_X6KKJP7XYV`) and baseline surfaceome (`PXD016800`) are kept strictly separate from baseline **total whole-cell lysate** proteomics (`CCLE_PROTEOMICS_2020`, never labeled surface protein) and missing post-treatment assays (`NOT_EXPERIMENTALLY_MEASURED`).

---

## 2. Historical Snapshot — Phase 14 Empirical Discoveries (Preserved)

> **Historical note:** The sections below preserve the verified Phase 14 findings that feed into Phase 29's multimodal evidence tables. Phase 14 regulator/drug scores (`PAX5 0.6926`, `85` two-route compounds) remain historical baselines; Phase 29 (`296` hypotheses) supersedes them for final candidate prioritization.

### 2.1 `GSE153697` — Relapse `CD19`-Negative Sorted Cells Retain B-Cell Identity & `CD19` mRNA (`PUBLIC-DATASET SUPPORTED`, `n=1` patient)
- `T1-CD19pos` (`1,189` cells): B-cell identity mean `0.9579`, `CD19` `1.2191` (`71.4%` nonzero).
- `T1-CD19neg` (`524` pre-existing): B-cell identity `0.1368`, `CD19` `0.0811` (`4.77%` nonzero).
- `T2-CD19pos` (`442` relapse): B-cell identity `1.0931`, `CD19` `0.6204` (`36.2%` nonzero).
- `T2-CD19neg` (`764` relapse): B-cell identity **`1.1330`**, `CD19` **`0.6035` (`46.47%` nonzero)**, `CD22` `0.6139` (consistent with post-transcriptional/splicing/trafficking escape; `n=1` patient only).

### 2.2 Domizi et al. (2025) CITE-seq (`MENDELEY_X6KKJP7XYV`) — Surface `CD19` Collapse Despite Near-Flat RNA (`n=3` paired patients)

| Patient Pair | Cells (Pre / Rel) | `CD19` RNA Mean log1p (Pre -> Rel, delta) | `CD19` AbSeq Surface CLR (Pre -> Rel, delta) | `CD19` Single-Cell `rho` (Pre -> Rel) |
| --- | ---: | --- | --- | --- |
| `CHP105 -> CHP105R` | `216 / 2,316` | `0.2289 -> 0.2594 (+0.0305)` | `0.2645 -> -2.1177 (-2.3822)` | `+0.4909 -> -0.1042` |
| `CHP136 -> CHP136R` | `2,298 / 1,963` | `0.2760 -> 0.1515 (-0.1245)` | `1.4915 -> -1.4377 (-2.9292)` | `+0.3212 -> -0.1176` |
| `UP29B -> UP29BR` | `4,438 / 3,741` | `0.3007 -> 0.1714 (-0.1293)` | `0.9495 -> -1.5922 (-2.5417)` | `+0.2601 -> -0.1182` |

### 2.3 `GSE225755` IKAROS 2025 (`n=3` B-ALL lines) & `GSE176418` (`0` patients)
- `GSE225754` `shIKZF1` RNA: `SPPL3` `-0.1846` (BH FDR `0.0187`); `PAX5` `+0.2851` (FDR `0.1376`); `CD19` `-0.2586` (FDR `0.5117`); `CD22` `-0.6826` (FDR `0.4677`).
- `GSE176418`: NALM-6 CAR-T exposure descriptive shifts only (`scATAC` lacks uninfected T-cell controls).

### 2.4 Dual-Atlas Healthy-Tissue Safety (`GTEx v8` vs `HPA v24+`) & Secondary Risk
- `PRDX1`: `51/51` non-lymphoid `>= 10 TPM` (max `790.598`); `CD81` (`51/51`), `NUDT21` (`51/51`), `SRSF3` (`51/51`), `SPPL3` (`47/51`), `CD276` (`33/51`) ubiquitous cautions.
- `PAX5` (`0/51`), `MS4A1` (`1/51`), `BTK` (`1/51`), `CD19` (`2/51`), `IKZF1` (`2/51`) restricted.
- `GSE221273` (`Malt1-Mi2`, `n=12` lines): **`1.00 UNACCEPTABLE_COLLATERAL_LOSS`** (`CD22`, `MS4A1`, `CD79A`, `CD72` down). `GSE212591` (`Decitabine`): **`0.15 CHECKPOINT_INDUCTION_RISK`** (`CD276 +1.3024`). `GSE78234` (`Panobinostat`): **`0.10 NOMINAL_DOWNREGULATION_WATCH`**.
- Phase 14 regulator baseline (`PAX5 0.6926`, `EBF1 0.6251`, `BTK 0.5788`, `ZNF143 0.5494`, `PRDX1 0.5058`, `IKZF1 0.5043`; cap `0.70`, `seed_42 = 0.9844`, `seed_123 = 1.0000`, `seed_2026 = 0.9935`).
