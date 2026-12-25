# CellGemma Antigen Control Map

**Full Research Title:** *CellGemma-Powered Antigen Control Map: A Six-Pillar Computational Framework for Discovering Antigen-Restoration Mechanisms and Drug Candidates in CAR-T Resistance.*  
**Authoritative Commit:** `68b8609441917a87f35a4b432dcf8568217f80ca` (`main`, Phases 0–29; Phase 11 intentionally absent/consolidated into Phase 13)  
**Budget:** INR 0 (open-source Python, public datasets, free cloud GPU)

> **Key Scientific Boundary:** `0/13` official CellGemma `ExpressionDecoder` checkpoints match B-ALL. Stage 1 executed technically on Kaggle (`17/17` `NALM6_noNK` targets, audited in Phase 28) and carries **`cellgemma_weight = 0.0`** in Phase 29. Across all `296` integrated hypotheses: **`HIGH = 0`**, **`MODERATE = 2`** (RNA-only), **`LOW = 224`**, **`INSUFFICIENT_EVIDENCE = 70`**. Post-treatment surface-antigen restoration is **`NOT EXPERIMENTALLY MEASURED`**, and CAR-T cytolysis/efficacy validation is **`NOT PERFORMED`**.

---

## 1. Overview

This repository investigates target-antigen loss (`CD19`, `CD22`, `MS4A1`/`CD20`, `CD33`, `CD276`, plus extended escape markers) in CAR-T-resistant B-cell acute lymphoblastic leukemia (B-ALL). It strictly separates:
- **Experimental RNA expression** (`GSE214319` PyDESeq2, `GSE78234` RMA, `GSE272398` RSEM-DESeq2, `E-MTAB-13204` `n=1` scRNA pseudobulk, legacy cohorts)
- **Baseline surface protein** (`MENDELEY_X6KKJP7XYV` AbSeq, `PXD016800` biotin-LC-MS/MS)
- **Baseline total whole-cell lysate proteomics** (`CCLE_PROTEOMICS_2020`, never labeled surface protein)
- **CellGemma Stage 1 technical token emissions** (out-of-context, `weight = 0.0`)
- **ChEMBL biochemical target potency** (primary-target potency, not direct antigen binding)
- **Post-treatment surface restoration / CAR-T efficacy** (`NOT EXPERIMENTALLY MEASURED` / `NOT PERFORMED`)

## 2. Final Authoritative Results (Phases 27–29)

| Component | Key Verified Outcome | Authoritative Report |
| --- | --- | --- |
| **Phase 27 — Multi-omic & ChEMBL + Kaggle Stage 1** | `GSE214319` PyDESeq2 (`n=2 vs 2`, `REH-WT` Jaccard `0.0041`), `E-MTAB-13204` `NALM6_noNK` (`n=1` pooled lane), `70` PubChem-enriched ChEMBL compounds (`203` bioactivity + `60` mechanism = `263` total Stage D; `14/28` targets resolved), genuine Kaggle `GPU T4 x2` Stage 1 execution (`17/17`) | [PHASE27_SCIENTIFIC_REPORT.md](reports/phase27/PHASE27_SCIENTIFIC_REPORT.md) |
| **Phase 28 — Stage 1 Output QC** | `17/17` `PASS_WITH_QC_FLAGS`; **`11/17` potentially truncated**; **`6/17` early-stopped (`0` DOWN)**; **`113` dropped signed tokens**; `39` duplicate rows; `2` U/D self-overlaps; **`CD19` `0/17`** | [phase28_qc_report.md](reports/phase28/phase28_qc_report.md) |
| **Phase 29 — Conservative Integration** | `296` hypotheses (`285` prioritization + `11` watchlist); **`HIGH = 0`**, **`MODERATE = 2`**, **`LOW = 224`**, **`INSUFFICIENT_EVIDENCE = 70`**; `cellgemma_weight = 0.0`; `40/40` local inputs unchanged | [phase29_integration_report.md](reports/phase29/phase29_integration_report.md) |

**Top Phase 29 Hypotheses (RNA-only; NOT proven surface restoration):**
- **`Panobinostat -> CD22` (`MODERATE`, `0.3550`):** `KOPN-8` only (`n=4 vs 4`, paired BH `padj = 0.0300`, Welch BH `adjusted_p_value_welch = 0.1760` — fails unpaired Welch FDR); non-significant in `REH`/`SEM`.
- **`Panobinostat -> MS4A1` (`MODERATE`, `0.3550`):** `KOPN-8` only (`n=4 vs 4`, paired `padj = 0.0073`, Welch `padj = 0.0247`); non-significant in `REH`/`SEM`.
- **`Dexamethasone -> CD33` (`LOW`, `0.1200`):** Downgraded from `MODERATE` (two sublines from one `n=2 vs 2` dataset, orthogonal VST `NALM6 padj = 0.0916`, same-dataset `CD19`/`CD22` downregulation penalty `-0.08`, `NOT_IN_PHASE14_RISK_TABLE`, `MISSING_FROM_LOCAL_SAFETY_PANEL`).

## 3. Phase 30 Final Documentation Package

- [Final Research Manuscript](docs/phase30_final_manuscript.md)
- [Presentation Outline (13 Slides)](docs/phase30_presentation_outline.md)
- [Reproducibility Checklist](docs/phase30_reproducibility_checklist.md)
- [Submission Manifest (SHA-256)](reports/phase30/phase30_submission_manifest.json)
- Synchronized root docs: [LIMITATIONS.md](LIMITATIONS.md), [REPRODUCIBILITY.md](REPRODUCIBILITY.md), [DATA_PROVENANCE.md](DATA_PROVENANCE.md), [CELLGEMMA_INFERENCE_RESULTS.md](CELLGEMMA_INFERENCE_RESULTS.md), [SCIENTIFIC_VALIDATION_REPORT.md](SCIENTIFIC_VALIDATION_REPORT.md)

## 4. Quick Start (CPU-Only)

```powershell
git clone https://github.com/venkatesh-window/antigenControlMap.git
cd antigenControlMap
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
pytest -q
streamlit run app.py
```

- `app.py` provides interactive views for **Phases 0–15**; authoritative **Phases 27–29** outputs reside under `reports/phase27/`–`reports/phase29/`.
- Cloud GPU dependencies live separately in `requirements-cloud.txt`. PyTorch is optional in `requirements.txt` (needed only for the Phase 25 Stage 2 POC).
- See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) and [docs/phase30_reproducibility_checklist.md](docs/phase30_reproducibility_checklist.md) for the `31/40` tracked vs `8/40` gitignored vs `1/40` external input breakdown.

## 5. Repository Structure

```text
antigenControlMap/
├── app.py                        # Streamlit multipage dashboard (Phases 0-15 views)
├── requirements.txt              # CPU-only dependencies (incl. pydeseq2>=0.7.0; torch optional)
├── requirements-cloud.txt        # Optional Colab/Kaggle GPU dependencies
├── kaggle_stage1_bundle.zip      # Tracked Phase 26-27 Stage 1 execution bundle (12.90 MB)
├── config/                       # YAML configs & settings (Phases 0-15)
├── data/                         # Registry (tracked) + raw/processed (gitignored)
├── src/                          # Modular Python codebase (incl. pipeline/phase27-29)
├── notebooks/                    # Colab & Kaggle notebooks (Phases 4-15, Phase 27)
├── tests/                        # Unit, integration & doc-consistency suites (Phases 0-30)
├── docs/                         # Phase reports, manuscript, slides & reproducibility checklist
└── reports/                      # Phase 2-30 tables, 300-DPI figures & SHA-256 manifests
```

## 6. Historical Phase Lineage (Phases 0–26)

- **Phases 0–3:** Project scaffold, dataset registry (`29` verified datasets), preprocessing (`13` cohorts), baseline DE/regulators/pathways (`reports/phase2`–`3/`).
- **Phases 4–10 & 12–13:** Six-pillar framework, HPA/DepMap CN expansion, `GSE302493`/`GSE212591`/`GSE221273` validation, `top_k=1000` `CD19` visibility audit, technical vs B-ALL eligibility gates, cloud preflight, and Phase 13 ledger (`285` rows; **Phase 11 intentionally absent**).
- **Phases 14–15:** Multimodal CAR-T integration (`MENDELEY_X6KKJP7XYV` paired AbSeq relapse `CD19` collapse, `GSE153697`, `GSE176418`, `GSE225755`, `GTEx v8`), Colab T4 telemetry archival, and Kaggle hardening. Historical Phase 14 docs remain under [PHASE14_FINAL_REPORT.md](PHASE14_FINAL_REPORT.md).
- **Phases 16–26:** External RNA audits & integration (`GSE272398`, `GSE214319`, `GSE78234`), wet-lab blueprint (`reports/phase20/`), `0/13` decoder audit (`reports/phase21/`), `E-MTAB-13204` (`cropseq_nalm6.rds`) integrity validation (`reports/phase24/`), Stage 2 PyTorch POC (`reports/phase25/`), and Stage 1 prompt preparation (`reports/phase26/`).

## 7. License & Research Disclaimer

MIT License (`LICENSE`). Strictly for computational research and hypothesis generation; **not** clinical, diagnostic, or therapeutic advice. Zero paid APIs or services used (INR 0).
