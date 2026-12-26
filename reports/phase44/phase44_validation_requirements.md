# Phase 44 — Prospective Validation Requirements & Pipeline Handoff

**Status:** **`PROPOSED — NOT PERFORMED`** (`0` real experimental assays executed or ingested; zero fabricated results).  
**Authoritative Protocol Source:** `reports/phase36/phase36_success_failure_criteria.md` and companion `reports/phase36/` documents.

---

## 1. Prospective Gate-by-Gate Requirements (`G1`–`G6`)

Primary hypotheses handoff: **`Panobinostat -> CD22`** and **`Panobinostat -> MS4A1`** across `KOPN-8`, `NALM6`, `REH`, and `SEM` (with matched untreated and `VEH-DMSO` controls; minimum `n >= 3` biological replicates, `n >= 4` paired recommended).

| Gate | Assay / Tier | Prospective `GO` Threshold | Fail / Stop Classification |
| --- | --- | --- | --- |
| **`G1`** Target Engagement | HDAC inhibition PD (`H3K27ac` / acetyl-H3) | Significant increase vs `VEH-DMSO` (`p < 0.05` or `>= 2x` densitometry in positive batch) | `INVALID_TARGET_ENGAGEMENT` |
| **`G2`** Viability & Cell-Size Control | Annexin V-/7-AAD- or FVD- + ATP note + `FSC-A` | Live fraction **`>= 70%`** vs `VEH-DMSO`; directional effect persists after `FSC-A` normalization | `INCONCLUSIVE_TOXICITY_CONFOUNDED` |
| **`G3A`** RNA Endpoint | `Tier A` (RT-qPCR with `>= 2` stable refs or raw-count `DESeq2`) | BH-FDR **`q < 0.05`** AND **`|log2FC| >= +0.585` (`>= 1.5x`)** | `RNA_NULL_OR_SUBTHRESHOLD` |
| **`G3B`** Surface-Protein Endpoint *(Primary)* | `Tier B` (calibrated live-singlet flow: `MESF`, `gMFI`, `%+`, `AB-POS`/`KO-NEG`) | BH-FDR **`q < 0.05`** (check paired vs Welch consistency) AND **`>= 1.5x` `MESF` (`log2FC >= +0.585`)** OR **`>= +20 pp` `%+`** (for baseline antigen-low `MS4A1`) | `RNA_ONLY_EFFECT_NOT_SURFACE_RESTORED` (if `G3A` passes) or `NO_SURFACE_RESTORATION` |
| **`G4`** Collateral Escape & Checkpoint Check | `Tier B` multiplex panel (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`) | No `>= 25%` surface loss (`q < 0.05`) on secondary B-cell antigens; monitor `CD33` (`SEM`) and no `>= 2.0x` (`q < 0.05`) `CD276` surge | `ANTIGEN_TRADEOFF_OR_ESCAPE_RISK` |
| **`G5`** Reproducibility & Generality | Independent batches & B-ALL models | `>= 2` independent batches within line; `>= 2` independent B-ALL models passing `G2`–`G3B` | `SUBTYPE_SPECIFIC_SURFACE_GAIN_IN_VITRO` (if 1 line only) |
| **`G6`** Functional CAR-T Recognition *(Conditional)* | `Tier D` (post-washout E:T co-culture, `>= 2` T-cell donors, `UTD` + `KO-NEG`) | Significant positive `(pretreatment x CAR-T vs UTD)` interaction (`q < 0.05`), post-washout persistence, excess lysis abolished in `KO-NEG`, `IFN-gamma`/`IL-2` recorded | `SURFACE_GAIN_NO_FUNCTIONAL_PROOF` |

---

## 2. Three-Endpoint Separation Rule

1. **`Tier A` RNA** cannot prove **`Tier B` surface-protein restoration**.
2. **`Tier B` surface-protein gain** cannot prove **`Tier D` functional CAR-T sensitization**.
3. Even passing **`G1`–`G6` *in vitro*** yields `FUNCTIONALLY_VALIDATED_CART_SENSITIZATION_IN_VITRO` — **not** *in vivo* efficacy or clinical proof.

---

## 3. Automated Ingestion Pipelines Ready for Future Real Data

| Pipeline Module | Entry Functions | Safeguards Enforced | Current State |
| --- | --- | --- | --- |
| `src/pipeline/phase37/runner.py` | `run_phase37_pipeline`, `load_phase37_dashboard_state` | Strict schema & sample-tracking validation, paired vs Welch checks, `KO-NEG` separation, outcome taxonomy mapping, immutable raw inputs | `AWAITING_REAL_EXPERIMENTAL_DATA` |
| `src/pipeline/phase38/deseq2_adapter.py` | `validate_bulk_rnaseq_inputs`, `run_bulk_rnaseq_deseq2` | Raw integer counts only (`TPM`/`FPKM`/`VST` rejected), minimum `n >= 3` biological replicates in standard mode, batch-confounding check | `AWAITING_REAL_BULK_RNASEQ_DATA` |
| `src/pipeline/phase38/upload_workflow.py` | `stage_and_validate_uploads`, `execute_confirmed_upload_analysis`, `build_independent_evidence_comparison` | CSV/TSV/TXT extensions only (executable scripts like `.py` rejected), explicit user provenance selection (`REAL` vs `SYNTHETIC`), zero Phase 29 score mutation | Safe-upload ready in Tab 6 |

**Additional requirements for `Dexamethasone -> CD33` (if ever evaluated separately):** Must supply `>= 3` (recommended `4`) independent biological replicates per arm per cell line, assess viability/glucocorticoid apoptosis (`G2`), quantify `CD19` and `CD22` collateral surface loss alongside `CD33` (`G4`), and explicitly address myeloid on-target/off-tumor toxicity before any functional CAR-T follow-up.
