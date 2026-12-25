# Phase 33 — Blockers, Risks & Prioritized Recommendations

---

## 1. Remaining Blockers

### A. Scientific Blockers (Prevent Any Biological Restoration or Efficacy Claim)
1. **Zero post-treatment surface-protein restoration assays (`CRITICAL`):** No drug- or KO-treated flow cytometry or post-treatment AbSeq MFI/`%`-positive measurements exist locally (`NOT_EXPERIMENTALLY_MEASURED`).
2. **Zero CAR-T cytolysis / functional efficacy assays (`CRITICAL`):** No viability, apoptosis, or antigen-dependent CAR-T killing data exist (`NOT_PERFORMED`).
3. **No B-ALL-matched CellGemma `ExpressionDecoder` (`CRITICAL`):** `0/13` official checkpoints match B-ALL; Stage 1 emits `CD19` `0/17` times and suffers `11/17` truncations (`cellgemma_weight = 0.0`).
4. **Statistical fragility of lead RNA-only hypotheses (`MODERATE–HIGH`):** `Panobinostat -> CD22` (`KOPN-8`, `n=4`) passes paired BH (`0.0300`) but fails unpaired Welch BH (`0.1760`) and does not replicate in `REH`/`SEM`. `Dexamethasone -> CD33` comes from one `n=2 vs 2` study (`GSE214319`) with same-dataset `CD19`/`CD22` downregulation.

### B. Data & Reproducibility Blockers
5. **External `phase27_kaggle_cellgemma_outputs.zip` (`29.5 KB`) not published in Git/Release (`MODERATE`):** Blocks turnkey fresh-clone re-execution of Phases 28–29 without passing the user's local `Downloads` file.
6. **Gitignored `data/` inputs (`469/476`, `6.75 GB`; `8/40` Phase 29 inputs = `49.6 MB`) (`MODERATE`):** Requires an automated download/restore manifest script for fresh clones wanting full rebuilds.
7. **Missing `CD33` / `CD38` / `GPNMB` safety coverage & `Dexamethasone` risk entry (`MODERATE`):** `CD33` and `CD38` absent from GTEx/HPA/CN panels; `GPNMB` absent from HPA/CN; `BTK` absent from DepMap absolute CN (`chrX`); `Dexamethasone` absent from `phase14_secondary_antigen_risk.csv`.
8. **Empty `GSE190841_cd19_apa_events.csv` (`0` rows) & unprocessed `GSE302493` AbSeq archive (`LOW–MODERATE`):** Documented honestly; not converted into positive evidence.
9. **Auth-blocked external resources (`LOW–MODERATE`):** `CYTOBANK_121064/121078/121091` and `DRUGBANK_PUBLIC` require manual academic registration.

### C. Minor Documentation & UX Items (Caught by Phase 33)
10. **`GSE272398` replicate-count prose mismatch (`WARNING`):** `docs/phase30_final_manuscript.md` (lines 13, 60) and `DATA_PROVENANCE.md` (line 12) write `n=3 vs 3` instead of **`n=2 vs 2` per sgRNA contrast** (`6` libraries total: `2` scramble + `2` sg1164 + `2` sg833, matching `ball_external_evidence.csv` and `phase29_rna_evidence.csv`).
11. **Phase 32 export columns & CellGemma placeholder display (`LOW`):** Add `hypothesis_id`, `hypothesis_direction_role`, `welch_fdr_kopn8`, `same_dataset_cd19_or_cd22_down`, `per_line_rna_summary`, and `n_independent_rna_up_datasets` to `DISPLAY_RANKING_COLUMNS`; render `NOT_EMITTED_0_OF_17` placeholder rows with an explicit `0/17 NOT_EMITTED` summary badge; optionally add `risk_statuses` filtering to the Watchlist tab.
12. **Live Chrome screenshots (`LOW`):** Enable Chrome remote debugging (`chrome://inspect/#remote-debugging`) if visual browser screenshots are required for a presentation deck.

---

## 2. Prioritized Recommendations & Proposed Phase 34

| Priority | Action | Effort | Target Phase |
| :---: | --- | --- | --- |
| **P0** | Correct `GSE272398` `n=3 vs 3` -> `n=2 vs 2` per sgRNA contrast in `docs/phase30_final_manuscript.md` and `DATA_PROVENANCE.md` (and note `70` PubChem-enriched vs `263` total Stage D molecules in `README.md` / manuscript). | `< 30 min` | **Phase 34** |
| **P1** | Publish `phase27_kaggle_cellgemma_outputs.zip` (`29.5 KB`) on a GitHub Release alongside an immutable SHA-256 verification note, and add a helper check in Phase 28/29 CLIs. | `< 1 hr` | **Phase 34** |
| **P1** | Enrich Phase 32 CSV/Markdown export schema (`hypothesis_id`, `welch_fdr_kopn8`, `hypothesis_direction_role`, `per_line_rna_summary`), clarify `NOT_EMITTED_0_OF_17` badge in Evidence Inspector, and add Watchlist risk filter. | `1–2 hr` | **Phase 34** |
| **P2** | Extend GTEx v8, HPA, and DepMap CN panels to cover `CD33`, `CD38`, and `GPNMB`; add `Dexamethasone` to `phase14_secondary_antigen_risk.csv`; process `GSE302493` AbSeq into a baseline concordance CSV. | `3–6 hr` | **Phase 34–35** |
| **P3** | Prospective wet-lab validation of **`Panobinostat -> CD22 / MS4A1`** across `KOPN-8`, `NALM6`, `REH`, and `SEM` (`n >= 3` bio replicates, paired RT-qPCR/RNA-seq + surface flow cytometry + viability + CAR-T cytolysis). | Wet-lab | **External Lab** |
| **P4** | Train and hold-out validate a genuinely B-ALL-matched `ExpressionDecoder` only once replicated human B-ALL perturbation scRNA cohorts become available. | Future | **Future** |
