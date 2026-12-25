# Phase 34 — Executive Summary

**Repository:** `antigenControlMap` (`main` @ `78f0cc5ac3d86d5ac8eee60ce2e87fa868ec87f4`)  
**Date (UTC):** `2026-12-25`  
**Mode:** Strictly conservative alignment, UI refinement, safety-gap audit, isolated `GSE302493` baseline preprocessing, and reproducibility guide. Zero Phase 29 scores altered; zero Git commits or pushes performed.

---

## Key Outcomes

1. **Documentation Corrections (`5` files + Phase 30 manifest hashes refreshed):**
   - Verified directly from `GSE272398_genes.RSEM.counts.tsv.gz` header: **`6` libraries = `3` conditions x `2` biological replicates -> `n=2 vs 2` per sgRNA contrast** (NOT `n=3 vs 3`). Corrected in `docs/phase30_final_manuscript.md`, `DATA_PROVENANCE.md`, `docs/phase30_presentation_outline.md`, and `SCIENTIFIC_VALIDATION_REPORT.md`.
   - Clarified Stage D ChEMBL counts (`70` PubChem-enriched subset vs `203` bioactivity + `60` disjoint mechanism = **`263` total Stage D molecules**) in `docs/phase30_final_manuscript.md`, `DATA_PROVENANCE.md`, `docs/phase30_presentation_outline.md`, and `README.md`.
2. **Phase 29 Dashboard Refinements:**
   - Added all **`6` omitted audit columns** (`26` total; Compact Core `13`-col vs Full Audit `26`-col toggle; CSV always exports all `26`, Markdown exports expanded audit columns).
   - Fixed `filter_watchlist_df()` to apply `risk_statuses` and `same_dataset_down_only` while keeping the `11` watchlist entries strictly quarantined.
   - Replaced misleading 1-row `NOT_EMITTED_0_OF_17` placeholder tables with explicit status banners showing integer `Source:` prompt rank (`#9321` for `CD33`, `#1767` for `CD19`, `#12687` for `CD276`), `cellgemma_weight = 0.0`, and explicit paired vs Welch FDR + missing-value framing.
3. **Safety Evidence Audit (`CD33`, `CD38`, `GPNMB`):**
   - Confirmed `CD33` and `CD38` remain missing from local `GTEx v8` and `HPA`; `GPNMB` is **present** in `GTEx v8` (`36/51` non-lymphoid `>= 10 TPM`, max `316.157 TPM`), missing from `HPA`. All three **are** present in raw `OmicsAbsoluteCNGene.csv` (`33` B-ALL lines, diploid median `2.0`). Zero values fabricated or promoted.
4. **`GSE302493` Isolated Baseline Workflow (`42,999` cells, `PDLTC-CR`, `n=1` human donor across `2` mice):**
   - Processed `GSM9104967` (`21,706` cells) and `GSM9104969` (`21,293` cells) into [gse302493_baseline_abseq_rna_concordance.csv](gse302493_baseline_abseq_rna_concordance.csv) (`14` rows across `CD19`, `CD22`, `CD33`, `CD38`, `CD81`, and `2` `CD44` epitopes). Strictly unperturbed baseline PDX — **NOT** post-treatment rescue and excluded from Phase 29 scoring.
5. **Reproducibility & Release Safety:**
   - Audited `phase27_kaggle_cellgemma_outputs.zip` (`29,457` B, `5` entries, zero secrets/tokens/weights; `hf_` matches are `/kaggle/tmp/hf_models_cache` and `hf_device_map_present`) — safe for manual GitHub Release publication (NOT published automatically).
6. **Regression Testing:**
   - Targeted Phase 29/30/32/34 suite: **`19 passed in 8.43s`**.
   - Full repository suite: **`161 passed, 1 warning in 141.65s`** (`EXIT=0`).
   - Exact Phase 29 totals & scores verified unchanged (`296 = 285 + 11`; `HIGH=0, MODERATE=2, LOW=224, INSUFFICIENT_EVIDENCE=70`; `Panobinostat -> CD22 = 0.355`, `Panobinostat -> MS4A1 = 0.355`, `Dexamethasone -> CD33 = 0.120`).

See [phase34_manifest.json](phase34_manifest.json) for SHA-256 digests of all Phase 34 deliverables.
