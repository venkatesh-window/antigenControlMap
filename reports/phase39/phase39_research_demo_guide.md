# Phase 39 — Research Demonstration Guide

Use this 5-minute walkthrough to present `antigenControlMap` accurately without overclaiming computational results.

## 1. Fresh-Clone Setup (CPU-Only, Offline Core)

```powershell
git clone https://github.com/venkatesh-window/antigenControlMap.git
cd antigenControlMap
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
pytest tests/phase29/ tests/phase32/ tests/phase35/ tests/phase36/ tests/phase37/ tests/phase38/ tests/phase39/ -v
streamlit run app.py
```

*(Note: Core Phase 29–39 Explorer tabs run from committed `reports/` CSV/JSON/PNG files without downloading multi-GB raw datasets under `data/`. If optional files are absent, loaders display explicit missing-file warnings without crashing.)*

## 2. Seven-Tab Live Demo Flow (`Phase 29 Drug Prioritization Explorer`)

1. **Tab 1 — Prioritization Queue (`285 / 285`):** Highlight frozen KPI strip (`296` total, `HIGH=0`, `MODERATE=2`, `LOW=224`, `INSUFFICIENT_EVIDENCE=70`). Filter `"Panobinostat"` (`4` queue rows) and toggle `Full Audit View (26 cols)` to show `welch_fdr_kopn8 = 0.1760` for `CD22` vs `0.0247` for `MS4A1`. Show CSV/Markdown exports.
2. **Tab 2 — Evidence Inspector:** Show strict separation across `Baseline Surface Protein`, `Baseline Total Lysate (NOT Surface)`, and `Post-Treatment Surface & Unprocessed` (`NOT_EXPERIMENTALLY_MEASURED`), plus `cellgemma_weight = 0.0` (`0/13` B-ALL decoders).
3. **Tab 3 — Quarantined Watchlist (`11 / 11`):** Explain why `Malt1-Mi2`, `Dexamethasone -> CD19/CD22`, `Panobinostat -> CD33`, and `CD276` checkpoint risks stay quarantined outside the ranking queue.
4. **Tab 4 — Figures & Provenance:** Walk through the 6 authoritative Phase 29 figures and repository-relative source list.
5. **Tab 5 — Phase 35 Supplemental Safety & Baseline Context:** Emphasize `BASELINE ONLY`, `NOT POST-TREATMENT`, `NOT CLINICALLY VALIDATED` across GTEx v8 (`TPM`), HPA (`nTPM` & `GPNMB` `MISSING_NOT_REPORTED`), DepMap 24Q4 CN (`combined_with_normal_tissue_expression = False`), and `GSE302493` PDX baseline AbSeq vs RNA.
6. **Tab 6 — Phase 37 Experimental Validation:** Show `AWAITING_REAL_EXPERIMENTAL_DATA`, the 5 immutable input schemas, and expand the safe Phase 38 upload workflow (explicit provenance selection & confirmation gate required before execution).
7. **Tab 7 — Phase 38 Bulk RNA-seq:** Show `AWAITING_REAL_BULK_RNASEQ_DATA` (`Surface Protein From RNA = NEVER`) and the unpooled 5-modality comparison scaffold (`A`–`E`, zero double counting). Mention `GSE214319` (`dexamethasone`, `n=2`) reproduced Phase 27 with `0.0` max diff strictly as an *exploratory software validation* in `reports/phase39/`.

## 3. Core Scientific Statements to Keep Exact

- Never describe `Panobinostat -> CD22` or `MS4A1` as experimentally validated or clinically effective.
- Never claim RNA-seq upregulation proves surface-protein restoration or CAR-T killing.
- Never present CellGemma Stage 1 out-of-context token emissions as biological evidence.
