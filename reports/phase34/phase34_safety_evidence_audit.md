# Phase 34 — Safety Evidence Gap Audit (`CD33`, `CD38`, `GPNMB`)

**Rule Enforced:** Zero safety values fabricated, zero missing measurements treated as safe, zero automatic drug–antigen promotions.

---

## 1. Local Coverage Matrix

| Gene | `GTEx v8` Normal Tissue RNA (`22`-gene panel) | `HPA v24+` Normal IHC & RNA (`20`-gene panel) | Processed `DEPMAP_24Q4_CN` (`20`-gene panel) | Raw `OmicsAbsoluteCNGene.csv` (`1,607` all / `220` lymphoid / `33` B-ALL) | Baseline Protein Sources in Phase 29 |
| --- | --- | --- | --- | --- | --- |
| **`CD33`** | **MISSING** (`False` in raw JSON & CSV) | **MISSING** (`False` in `data/raw/hpa/` & P5 CSV) | **MISSING** | **PRESENT (`CD33 (945)`):** B-ALL `n=33`, median `2.0`, deep del `<0.5`: `0`, het loss `<1.5`: `0`, gain `>2.5`: `4` (lymphoid het loss: `2`) | `PXD016800` (`9` rows), `CCLE` total lysate (`3` rows), post-tx surface `MISSING` |
| **`CD38`** | **MISSING** (`False` in raw JSON & CSV) | **MISSING** (`False` in `data/raw/hpa/` & P5 CSV) | **MISSING** | **PRESENT (`CD38 (952)`):** B-ALL `n=33`, median `2.0`, deep del `<0.5`: `0`, het loss `<1.5`: `3`, gain `>2.5`: `7` (lymphoid het loss: `10`) | `MENDELEY_X6KKJP7XYV` AbSeq (`12` rows), `PXD016800` (`9`), `CCLE` (`3`), post-tx `MISSING` |
| **`GPNMB`** | **PRESENT:** `54` total tissues, `51` non-lymphoid `>= 1 TPM`, **`36` non-lymphoid `>= 10 TPM`**, max **`316.157 TPM`** (`Cervix_Ectocervix`), whole blood `0.551 TPM` | **MISSING** (`False` in `data/raw/hpa/` & P5 CSV) | **MISSING** | **PRESENT (`GPNMB (10457)`):** B-ALL `n=33`, median `2.0`, deep del `<0.5`: `0`, het loss `<1.5`: `6`, gain `>2.5`: `8` (lymphoid het loss: `13`) | `PXD016800` (`9`), `CCLE` (`3`), post-tx `MISSING` |

*(Reference check: `CD19 (930)` yields `220` lymphoid / `33` B-ALL models in the exact same `Model.csv` subtype filter, confirming identical cohort alignment with `reports/phase5/phase5_copy_number_summary.csv`. Note `BTK` remains absent from `OmicsAbsoluteCNGene.csv`, `chrX`.)*

---

## 2. Scientific Implications

- **`CD33` (`Dexamethasone -> CD33`, `LOW`, `0.12`):** Zero local normal-tissue RNA/IHC safety data exist in `GTEx v8` or `HPA`; `MISSING_FROM_LOCAL_SAFETY_PANEL` must remain active. Note myeloid lineage expression is biologically critical for `CD33` off-tumor toxicity and requires fetching `GTEx`/`HPA` entries (e.g., `ENSG00000105383`) before any prioritization upgrade.
- **`CD38`:** Zero local normal-tissue RNA/IHC safety data; raw DepMap CN confirms diploid baseline (`2.0`) with `3/33` B-ALL heterozygous loss.
- **`GPNMB`:** High non-lymphoid breadth already captured locally in `GTEx v8` (`36/51 >= 10 TPM`, max `316.157 TPM` -> strong off-tumor caution); `HPA` IHC confirmation remains absent locally.
- **No external API calls were made in Phase 34** per strict zero-download/offline safety rules.
