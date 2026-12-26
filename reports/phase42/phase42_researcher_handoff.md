# Phase 42 — External Researcher & Experimental Collaboration Handoff

**Document Status:** **`COMPUTATIONAL HYPOTHESES ONLY — AWAITING EXPERIMENTAL VALIDATION`**  
Zero wet-lab experiments described below have been performed.

---

## 1. Research Objective & Computational Workflow
`antigenControlMap` prioritizes small-molecule candidates that may restore or increase CAR-T target antigen expression (`CD19`, `CD22`, `MS4A1`/`CD20`, `CD33`, `CD276`) in treatment-resistant B-ALL by linking:
1. Public B-ALL antigen-loss & perturbation datasets (`MENDELEY_X6KKJP7XYV`, `GSE153697`, `GSE176418`, `GSE225755`, `GSE214319`, `GSE78234`, `GSE272398`, `E-MTAB-13204`, `GSE302493`).
2. `google/cellgemma-e4b` Stage 1 technical execution (`17/17` `NALM6_noNK` prompts on Kaggle `GPU T4 x2`) audited by Phase 28 QC (`17/17 PASS_WITH_QC_FLAGS`, **`cellgemma_weight = 0.0`**).
3. ChEMBL biochemical primary-target potency (`70` PubChem-enriched / `263` total Stage D molecules; primary-target binding != direct antigen binding).
4. Strictly separated modality evidence (RNA, baseline surface protein, baseline total lysate protein, normal-tissue `GTEx v8`/`HPA`, `DepMap 24Q4 CN`).
5. Conservative capped scoring (`<= 0.70`), adverse watchlist quarantine (`11` rows), and prospective Phase 36–38 validation infrastructure.

## 2. Leading Hypotheses for Experimental Collaboration (NOT Validated)

| Rank | Hypothesis | Frozen Phase 29 Score | Tier | Primary Public RNA Evidence | Key Caveat |
| ---: | --- | ---: | --- | --- | --- |
| `1` | **`Panobinostat -> CD22`** | **`0.355`** | `MODERATE` | `GSE78234` `KOPN-8` (`n=4` pairs, `5 nM / 24 h`, RMA `+0.7361`, paired BH `0.0300`) | **Single line (`KOPN-8` only); Welch BH `0.1760` (non-sig); no post-tx surface protein** |
| `2` | **`Panobinostat -> MS4A1`** | **`0.355`** | `MODERATE` | `GSE78234` `KOPN-8` (`n=4` pairs, `5 nM / 24 h`, RMA `+2.7958`, paired BH `0.0073`, Welch BH `0.0247`) | **Single line (`KOPN-8` only); baseline `PXD016800` surface `ND (0/3)`; no post-tx surface protein** |

**Collateral sentinel to monitor:** `Panobinostat` in `SEM` reduced `CD33` RNA (`-0.6273`, paired BH `padj = 0.0127`).

## 3. Experimental Collaboration Protocol & Return Package
Follow the pre-registered Phase 36 protocol verbatim:
- [phase36_experimental_validation_protocol.md](../phase36/phase36_experimental_validation_protocol.md) — `KOPN-8`, `NALM6` (avoid stable `CD19-/-`), `REH` (preferred `CD19-/-` control), `SEM`; Stage 1 `Panobinostat` `0.5–25 nM` × `6–48 h` viability/dose-finding (`>= 70%` live gate); Stage 2 powered paired validation (`n >= 3` min; `n >= 4` paired recommended), `H3K27ac` PD control, `+24/+48 h` washout; conditional Stage 3 `CAR-T` vs donor-matched `UTD` + `KO-NEG` (`>= 2` healthy donors, E:T `0.25:1–2:1`).
- [phase36_assay_design_and_controls.md](../phase36/phase36_assay_design_and_controls.md) — exact antibody clone rules (incl. `FMC63`), `Quantibrite PE`/`MESF` beads, FMOs/isotypes, RT-qPCR `>= 2` stable refs, and Template A & B CSV headers.
- [phase36_success_failure_criteria.md](../phase36/phase36_success_failure_criteria.md) — strict Go/No-Go separating RNA, surface protein, and functional CAR-T killing.
- [phase36_wetlab_handoff.md](../phase36/phase36_wetlab_handoff.md) — biosafety/IRB checklist and checksummed return package.

**Data-Return Ingestion (Phases 37 & 38):**
- Return `sample_tracking_log.csv`, `rna_rtqpcr_results.csv`, `surface_flow_results.csv`, `cell_health_results.csv`, optional `cart_cytotoxicity_results.csv`, optional raw integer-count `bulk_rnaseq_counts.csv` + `bulk_rnaseq_metadata.csv`, plus `sha256sums.txt`.
- Ingest via `python -m src.pipeline.phase37.runner --provenance REAL_EXPERIMENTAL_DATA` or Tab 6's safe upload panel (explicit provenance + confirmation required). Do **not** submit TPM/FPKM/VST matrices to the PyDESeq2 adapter.

## 4. Reproducing Computational Results
1. Clone repository & install `requirements.txt` (CPU-only).
2. Run `pytest -q` to verify all regression, invariance, and `14`-manifest integrity tests.
3. Inspect `reports/phase29/` CSVs and `reports/phase39/gse214319_phase38_vs_phase27_comparison.csv` (`max_abs_diff = 0.0` vs Phase 27).
4. Note: full raw multi-GB re-downloads are only required if repeating upstream ETL from scratch (see [phase40_reproducibility_audit.md](../phase40/phase40_reproducibility_audit.md)).
