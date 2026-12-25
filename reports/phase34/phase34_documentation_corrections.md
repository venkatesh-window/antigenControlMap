# Phase 34 — Scientific Documentation Corrections

**Date (UTC):** `2026-12-25`  
**Base Commit:** `78f0cc5ac3d86d5ac8eee60ce2e87fa868ec87f4` (`main`)  
**Rule Enforced:** Zero Phase 0–29 pipeline outputs or Phase 29 scores modified. Phase 30 doc manifest (`reports/phase30/phase30_submission_manifest.json`) refreshed strictly for the 5 edited documentation files.

---

## 1. `GSE272398` Replicate-Count Resolution (Verified from Raw Source)

- **Raw source checked:** `data/raw/geo/phase18/GSE272398_genes.RSEM.counts.tsv.gz`
- **Exact sample columns (`6` libraries total):**
  1. `KOPN-8_sgZNF217_1164_rep1`
  2. `KOPN-8_sgZNF217_1164_rep2`
  3. `KOPN-8_sgZNF217_833_rep1`
  4. `KOPN-8_sgZNF217_833_rep2`
  5. `KOPN-8_sgScramble_rep1`
  6. `KOPN-8_sgScramble_rep2`
- **Experimental design:** `3` experimental conditions (`sgZNF217-1164`, `sgZNF217-833`, `sgScramble`) x **`2` biological replicates each** -> **`n=2 vs 2` per sgRNA contrast** (`4` total KO libraries across `2` independent sgRNAs vs `2` scramble controls). Matches `reports/phase18/ball_external_evidence.csv` and `reports/phase29/phase29_rna_evidence.csv` verbatim.
- **Correction applied:** Replaced stale `n=3 vs 3` / `n=3` wording with `n=2 vs 2` per sgRNA contrast (`6` libraries total).

---

## 2. Phase 27 Stage D Compound-Count Clarification

- **`reports/phase27/stage_d_discovered_compounds.csv`:** **`70`** PubChem-enriched subset compounds.
- **`reports/phase27/stage_d_chembl_bioactivities.csv`:** **`203`** unique human `pChEMBL` bioactivity molecules (`254` records).
- **`reports/phase27/stage_d_chembl_mechanisms.csv`:** **`60`** unique mechanism-of-action molecules (`61` records; `0` overlap with the `203` bioactivity molecules).
- **Combined Stage D molecules feeding Phase 29:** `203 + 60 =` **`263`** unique ChEMBL molecule IDs (plus `5` resolved cohort drugs = **`268`** real ChEMBL IDs in Phase 29, plus `1` unresolved `Malt1-Mi2` = `269` unique drug names).

---

## 3. Exact Files Updated & Phase 30 Manifest Hash Changes

| File | Edits Applied | Bytes (Before -> After) | SHA-256 (After) |
| --- | --- | ---: | --- |
| `docs/phase30_final_manuscript.md` | Lines 13, 60 (`GSE272398` `n=2 vs 2`, `6` libs); line 63 (`70` / `203` / `60` / `263`) | `24629 -> 24952` | `8f6302ea0b79357f2459775b999de7fb104f5ae9cb28d2401da4ec0abf9d9cda` |
| `DATA_PROVENANCE.md` | Line 13 (`GSE272398` `n=2 vs 2`, `6` libs); line 15 (`70` / `203` / `60` / `263`) | `7232 -> 7374` | `bc4a78139e7bef33c899dee3b0ffbf199908c7e8603da9507370805481d71c93` |
| `docs/phase30_presentation_outline.md` | Line 41 Slide 6 (`GSE272398` `n=2 vs 2`, `6` libs); line 59 Slide 9 (`70` / `203` / `60` / `263`) | `11958 -> 12076` | `f2646e11c139c56f7746f9b7350f44556293366a4f3f169e1d262f49467e42b5` |
| `README.md` | Line 25 (`70` PubChem-enriched; `203 + 60 = 263` total Stage D) | `7585 -> 7652` | `7ec31539d2b2e020b39acf6be180d53cd678217cd323b5661f58e0506ef2d78c` |
| `SCIENTIFIC_VALIDATION_REPORT.md` | Line 22 (`GSE272398` `n=2 vs 2` per sgRNA contrast; `6` libs) | `6881 -> 6926` | `32019741f2080325a047274d2a493fa0bed60cc16307e7eac76151dfda1fc4e3` |

*Note:* Historical audit manifests (`reports/phase27`–`phase29` and `reports/phase33/phase33_audit_manifest.json`) remain untouched as immutable snapshots.
