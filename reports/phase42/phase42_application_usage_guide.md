# Phase 42 — Application Usage Guide (External Evaluators)

## 1. Installation & Launch (CPU-Only, INR 0)

```powershell
git clone https://github.com/venkatesh-window/antigenControlMap.git
cd antigenControlMap
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
streamlit run app.py
```

*(Linux/macOS: activate with `source .venv/bin/activate`. PyTorch is optional in `requirements.txt` and not required for the dashboard or Phase 29–41 workflows.)*

## 2. Navigating the Unified 7-Tab Explorer
Open **`Phase 29 Drug Prioritization Explorer`** in the left sidebar (under `Phase 29: Unified Drug Prioritization`):

1. **KPI Strip & Scientific Interpretation Guide:** Displays frozen counts (`296`, `268`, `0`, `2`, `224`, `70`) and collapsible epistemic rules explaining confidence tiers, RNA-vs-surface boundaries, and `cellgemma_weight = 0.0`.
2. **Tab 1 — `Prioritization Queue (285 / 285)`:** Filter by antigen, drug/ChEMBL ID, tier, evidence type, collateral risk class, or `CD19/CD22 down flag only`. Toggle `Compact Core View` vs `Full Audit View (26 cols)` and export CSV/Markdown (always includes all `26` columns and disclaimers).
3. **Tab 2 — `Evidence Inspector`:** Switch between Queue and Watchlist. Inspect separated RNA, `Baseline Surface Protein`, `Baseline Total Lysate (NOT Surface)`, `Post-Treatment Surface & Unprocessed` (`NOT_EXPERIMENTALLY_MEASURED`), ChEMBL primary-target bioactivity, and `CellGemma` Stage 1 technical emissions (`w = 0.0`) + Phase 28 QC.
4. **Tab 3 — `Quarantined Watchlist (11 / 11)`:** Dedicated quarantine for `Malt1-Mi2`, `Dexamethasone -> CD19/CD22`, `Panobinostat -> CD33`, and `CD276` checkpoint risks. Exportable separately.
5. **Tab 4 — `Figures & Provenance`:** All `6` authoritative Phase 29 figures and repository-relative source table list.
6. **Tab 5 — `Phase 35 Supplemental Safety & Baseline Context`:** Read-only `GTEx v8` (`TPM`), `HPA` (`nTPM` & IHC, `GPNMB` `MISSING_NOT_REPORTED`), `DepMap 24Q4 CN` (`combined_with_normal_tissue_expression = False`), and `GSE302493` PDX baseline AbSeq vs RNA (`BASELINE ONLY`, `NOT POST-TREATMENT`, `NOT CLINICALLY VALIDATED`).
7. **Tab 6 — `Phase 37 Experimental Validation`:** Shows `AWAITING_REAL_EXPERIMENTAL_DATA`, supported immutable CSV schemas, 4-tier evaluation rules, and the safe non-executing **Phase 38 Upload Workflow** (`Upload -> Preview -> Validate -> Checksum -> Explicit Provenance & Confirmation -> Run`).
8. **Tab 7 — `Phase 38 Bulk RNA-seq`:** Shows `AWAITING_REAL_BULK_RNASEQ_DATA` (`Surface Protein From RNA = NEVER`) and the unpooled 5-modality comparison scaffold (`A`–`E`).

## 3. Running Pipelines Directly from CLI (CPU-Only)

- **Prospective wet-lab package (Phase 37):**
  `python -m src.pipeline.phase37.runner --input-dir <lab_csv_dir> --output-dir <out_dir> --provenance REAL_EXPERIMENTAL_DATA --sha256-file <lab_csv_dir>/sha256sums.txt`
- **Verify Phase 29–41 automated tests:**
  `pytest tests/phase29/ tests/phase32/ tests/phase35/ tests/phase36/ tests/phase37/ tests/phase38/ tests/phase39/ tests/phase40/ -v`
