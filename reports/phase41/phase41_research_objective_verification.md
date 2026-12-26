# Phase 41 — Original 8-Stage Research Objective Verification

**Original Objective:** *CellGemma-guided computational framework to prioritize drug candidates that may restore or increase CAR-T target antigen expression in resistant B-cell acute lymphoblastic leukemia (B-ALL).*

| Stage | Required Research Capability | Implemented Module / Report / UI | Status | Connected to Next Stage? |
| ---: | --- | --- | :---: | :---: |
| **1** | Identify resistant B-ALL target-antigen loss | Phases 2–3, 14 (`MENDELEY_X6KKJP7XYV` paired AbSeq collapse, `GSE153697`, `GSE176418`, `GSE225755`), Phase 29 Tab 2 | **COMPLETE** | Yes |
| **2** | Analyse gene-level expression and regulatory context | `GSE214319` (`P27`, `P39`), `GSE78234`, `GSE272398`, `E-MTAB-13204`, `Phase 13` regulators, `Phase 38` PyDESeq2 adapter | **COMPLETE** | Yes |
| **3** | Use CellGemma technical outputs with appropriate QC | Kaggle `GPU T4 x2` Stage 1 (`17/17`, `P27`), Phase 28 QC (`17/17 PASS_WITH_QC_FLAGS`), `cellgemma_weight = 0.0` (`0/13` B-ALL decoders) | **COMPLETE** | Yes |
| **4** | Integrate independent biological evidence | `src/pipeline/phase29/` strictly separating RNA, baseline surface protein, total lysate protein, and ChEMBL; Phase 34 `GSE302493` AbSeq | **COMPLETE** | Yes |
| **5** | Identify drug–target relationships | Stage D ChEMBL dynamic retrieval (`70` PubChem-enriched / `263` total molecules; `14/28` targets resolved) | **COMPLETE** | Yes |
| **6** | Prioritize candidate drugs | Frozen Phase 29 conservative scoring (`296` total = `285` queue + `11` watchlist; `HIGH=0`, `MODERATE=2`) + Phase 29 Explorer Tab 1 | **COMPLETE** | Yes |
| **7** | Evaluate collateral antigen and safety risks | Phase 14 secondary-escape risk, Phase 29 Tab 3 quarantined watchlist (`11` rows), Phase 35 `GTEx v8` / `HPA` / `DepMap 24Q4 CN` Tab 5 | **COMPLETE** | Yes |
| **8** | Prepare experimental validation | Phase 20 blueprint, Phase 36 wet-lab handoff (`reports/phase36/`), Phase 37 ingestion/QC/stats/outcome pipeline (Tab 6), Phase 38 safe upload & bulk RNA-seq (Tab 7) | **COMPLETE (Computational Handoff)** | Pending external wet-lab data |

**Identified Connection Gap (Expected Boundary — NOT a Software Bug):**
- The computational-to-experimental handoff (Stage 8 -> wet-lab confirmation) is fully built and tested synthetically (`P37`/`P38`), but **zero real prospective `Panobinostat` wet-lab data** exist in this repository yet (`AWAITING_REAL_EXPERIMENTAL_DATA`). No code modification is required or justified until genuine lab data return.
