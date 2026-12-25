# Phase 36 — Executive Summary: Experimental Validation Handoff & Supplemental Dashboard

**Project:** *CellGemma-Powered Antigen Control Map* (`antigenControlMap`)  
**Repository Base Commit:** `98a5b8b37ebce20b7f7450fa3fd2ce7d22e22ac9` (`main`)  
**Document Status:** **`PROPOSED — NOT PERFORMED`** (`execution_status = NOT_YET_PERFORMED`)  
**Clinical Scope:** Pre-clinical *in vitro* research planning only. Zero clinical efficacy claims, zero therapeutic recommendations, and zero experimentally validated restoration claims.

---

## 1. Objective & Scope

Phase 36 transitions the project from computational drug prioritization (Phases 0–35) to a bench-ready **prospective experimental validation handoff**, while exposing isolated Phase 35 normal-tissue safety and Phase 34 `GSE302493` baseline AbSeq/RNA context in a new read-only tab of the Phase 29 Drug Prioritization Explorer.

**Primary computationally prioritized hypotheses (NOT experimentally validated):**

| Rank | Hypothesis ID | Drug (`ChEMBL ID`) | Target | Frozen Phase 29 Score | Tier | Primary Evidence Anchor | Key Limitation Flags |
| ---: | --- | --- | --- | ---: | --- | --- | --- |
| `1` | `DIRECT::PANOBINOSTAT::CD22` | `Panobinostat` (`CHEMBL483254`) | `CD22` | **`0.355`** | `MODERATE` | `GSE78234` `KOPN-8` (`n=4` pairs, `5 nM / 24 h`), RMA `log2FC = +0.7361`, paired BH `padj = 0.0300` | `FLAG_SINGLE_LINE_KOPN8_ONLY`, `FLAG_PAIRED_ONLY_WELCH_FDR_0_176`, `FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED` |
| `2` | `DIRECT::PANOBINOSTAT::MS4A1` | `Panobinostat` (`CHEMBL483254`) | `MS4A1` (`CD20`) | **`0.355`** | `MODERATE` | `GSE78234` `KOPN-8` (`n=4` pairs, `5 nM / 24 h`), RMA `log2FC = +2.7958`, paired BH `padj = 0.0073`, Welch BH `0.0247` | `FLAG_SINGLE_LINE_KOPN8_ONLY`, `FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED`, baseline `PXD016800` surface `ND (0/3)` |

**Secondary comparator/benchmark (kept strictly distinct):** `Dexamethasone -> CD33` remains **`LOW (0.120)`** (`GSE214319` `n=2 vs 2` VST sublines, same-dataset `CD19`/`CD22` RNA drop flag, `NOT_IN_PHASE14_RISK_TABLE`). `Panobinostat` in `SEM` also showed `CD33` RNA drop (`-0.6273`, paired BH `padj = 0.0127`) and must be tracked as a collateral-loss sentinel.

---

## 2. Three Strictly Separate Endpoints

1. **RNA restoration / upregulation** (`Tier A`: RT-qPCR `DeltaDeltaCq`, bulk RNA-seq `DESeq2` on integer counts) — **does NOT prove surface protein**.
2. **Surface-antigen restoration** (`Tier B`: live-singlet calibrated flow cytometry `% positive`, `gMFI`, `MESF` molecules/cell, `FSC-A`-normalized density) — **primary endpoint for antigen availability**.
3. **Functional CAR-T sensitization** (`Tier D`: post-washout E:T co-culture killing using antigen-specific CAR-T vs untransduced T-cells and antigen-KO controls) — **conditional on passing surface-protein and viability gates**.

Cell health (`Tier C`: viability, apoptosis, proliferation) runs concurrently at every harvest to prevent cytotoxicity-induced autofluorescence artifacts.

---

## 3. Core Deliverables in `reports/phase36/`

1. `phase36_executive_summary.md` — this summary
2. `phase36_experimental_validation_protocol.md` — prospective 4-line (`KOPN-8`, `NALM6`, `REH`, `SEM`) dose-finding and powered validation protocol
3. `phase36_assay_design_and_controls.md` — assay specifications, antibody clones, controls, gating, sample-tracking, and reporting templates
4. `phase36_statistical_analysis_plan.md` — replicate definitions, paired tests, BH-FDR families, missing-data and outlier rules
5. `phase36_success_failure_criteria.md` — prospective Go/No-Go criteria distinguishing RNA, surface protein, and functional CAR-T endpoints
6. `phase36_wetlab_handoff.md` — bench-ready checklist, biosafety/ethics boundaries, sample-ID schema, and blinded data-return templates
7. `phase36_supplemental_dashboard_validation.md` — headless `AppTest` verification of the new read-only dashboard tab
8. `phase36_reproducibility_and_limitations.md` — provenance, baseline-only caveats, and unresolved technical/biological limits
9. `phase36_validation_report.md` — automated test execution results and Phase 29 invariant/manifest checks
10. `phase36_manifest.json` — SHA-256 and byte-size inventory of Phase 36 deliverables

---

## 4. Supplemental Dashboard Addition (Read-Only)

Added the fifth tab **`Phase 35 Supplemental Safety & Baseline Context`** to `dashboard/pages/phase29_drug_prioritization_page.py`, backed by `load_phase35_supplemental_bundle()` in `src/visualization/phase29_views.py`:

- Displays **GTEx v8 RNA (`TPM`)**, **Human Protein Atlas (`nTPM` & IHC)**, **DepMap 24Q4 Copy Number**, and **`GSE302493` baseline AbSeq & RNA** in **four strictly separate sub-tabs**.
- Displays explicit labels **`BASELINE ONLY`**, **`NOT POST-TREATMENT`**, and **`NOT CLINICALLY VALIDATED`**.
- Flags missing evidence explicitly (including `GPNMB` HPA `MISSING_NOT_REPORTED` IHC/subcellular location and `GSE302493` absent `pAbO` genes `MS4A1, CD276, CD79A, CD72, GPNMB`).
- **Zero Phase 29 score impact:** Phase 29 rankings remain frozen (`296` total = `285` queue + `11` watchlist; `HIGH=0`, `MODERATE=2`, `LOW=224`, `INSUFFICIENT_EVIDENCE=70`; `cellgemma_weight = 0.0`).

---

## 5. Non-Execution Declaration

No wet-lab experiments, live GPU inference, paid API calls, external downloads, or GitHub Release publications were performed during Phase 36. All experimental measurements described in `reports/phase36/` are **prospective specifications (`NOT_YET_PERFORMED`)**.
