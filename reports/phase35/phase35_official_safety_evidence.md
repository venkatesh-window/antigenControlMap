# Phase 35 — Official Safety Evidence (`CD33`, `CD38`, `GPNMB`)

**Fetched UTC:** `2026-12-25`  
**Isolated Tables (Phase 29 frozen; zero score changes):**
- [phase35_gtex_v8_tissue_expression.csv](phase35_gtex_v8_tissue_expression.csv) (`162` rows: `54` tissues x `3` genes)
- [phase35_hpa_safety_evidence.csv](phase35_hpa_safety_evidence.csv) (`10` measured tissue/blood-specific `nTPM` rows)
- [phase35_safety_summary.csv](phase35_safety_summary.csv) (`3` rows; units strictly unpooled)
- Raw fetched API snapshots archived locally under gitignored `data/raw/phase35_safety/`.

---

## 1. Official Sources & Versions

| Source | Official URL | Version / Build | Coverage |
| --- | --- | --- | --- |
| **GTEx Portal API v2** | `https://gtexportal.org/api/v2/expression/medianGeneExpression?datasetId=gtex_v8` | `gtex_v8` / `GENCODE v26` / `GRCh38.p12` | `54` tissues (`51` non-lymphoid + `3` lymphoid/blood: `Whole_Blood`, `Spleen`, `Cells_EBV-transformed_lymphocytes`) per gene (`162/162` measured; `0` missing) |
| **Human Protein Atlas JSON API** | `https://www.proteinatlas.org/{ENSG}.json` | Live HPA JSON API fetched `2026-12-25` (version tag not embedded in per-gene JSON) | Enriched tissue/blood-specific `nTPM` dicts, IHC reliability, antibody IDs, and subcellular location (unreturned tissues are **not** treated as zero) |

**Cross-check against Phase 14 baseline:** `GPNMB` (`ENSG00000136235.15`) reproduces `reports/phase14/gtex_v8_safety_summary.csv` identically (`54` total, `51/51 >= 1 TPM`, `36/51 >= 10 TPM`, max `316.157 TPM` in `Cervix_Ectocervix`, `Whole_Blood = 0.551 TPM`).

---

## 2. Gene-by-Gene Normal-Tissue Summary (Units Strictly Separate)

### `CD33` (`ENSG00000105383.14`, `chr19`)
- **GTEx v8 median bulk RNA (`TPM`):** `54/54` tissues measured; `34/51` non-lymphoid `>= 1 TPM`; **`1/51` non-lymphoid `>= 10 TPM`** (`Lung = 12.390`, `Adipose_Subcutaneous = 6.603`, `Adipose_Visceral_Omentum = 6.422`); `Whole_Blood = 20.319 TPM`.
- **HPA RNA (`nTPM`, distinct unit/atlas):** Tissue specificity = `Tissue enhanced` (`bone marrow = 30.6`, `lymphoid tissue = 22.6`); Blood specificity = `Group enriched` (**`myeloid DC = 213.7`**, **`classical monocyte = 166.7`**, **`intermediate monocyte = 122.1`**, **`non-classical monocyte = 58.0`**).
- **HPA IHC & localization:** `Reliability (IH) = Enhanced`; Subcellular = `Plasma membrane; Cytosol`; Antibodies = `CAB011442, HPA035832, CAB079996, CAB080305`.
- **Limitation / Safety Note:** Whole-organ GTEx RNA understates **myeloid hematopoietic compartment exposure** captured by HPA sorted blood cells. Normal-tissue RNA/IHC is **not** proof of clinical toxicity, and **`Dexamethasone -> CD33` remains `LOW (0.120)` in frozen Phase 29**.

### `CD38` (`ENSG00000004468.12`, `chr4`)
- **GTEx v8 median bulk RNA (`TPM`):** `54/54` tissues measured; `40/51` non-lymphoid `>= 1 TPM`; **`0/51` non-lymphoid `>= 10 TPM`** (top 3: `Brain_Caudate_basal_ganglia = 7.286`, `Small_Intestine_Terminal_Ileum = 6.510`, `Lung = 6.087`); `Whole_Blood = 3.199 TPM`.
- **HPA RNA (`nTPM`):** Tissue specificity = `Tissue enhanced` (`lymphoid tissue = 58.9`); Blood specificity = `Immune cell enhanced` (`NK-cell = 18.3`).
- **HPA IHC & localization:** `Reliability (IH) = Enhanced`; Subcellular = `Plasma membrane`; Antibodies = `CAB002493, HPA022132, CAB025255, HPA052381`.
- **Limitation:** Bulk RNA/IHC does not measure live epitope density on plasma cells, NK cells, or activated T cells.

### `GPNMB` (`ENSG00000136235.15`, `chr7`)
- **GTEx v8 median bulk RNA (`TPM`):** `54/54` tissues measured; `51/51` non-lymphoid `>= 1 TPM`; **`36/51` non-lymphoid `>= 10 TPM`** (top 3: `Cervix_Ectocervix = 316.157`, `Skin_Not_Sun_Exposed_Suprapubic = 299.508`, `Cervix_Endocervix = 270.060`); `Whole_Blood = 0.551 TPM`.
- **HPA RNA (`nTPM`):** Tissue specificity = `Low tissue specificity` (empty `RNA tissue specific nTPM` dict — **not** zero expression); Blood specificity = `Group enriched` (`intermediate monocyte = 3.9`, `classical monocyte = 2.1`).
- **HPA IHC & localization:** `Reliability (IH) = MISSING_NOT_REPORTED` (`None`); Subcellular = `MISSING_NOT_REPORTED`; Antibody = `None`.
- **Limitation:** Missing IHC/subcellular annotations remain explicitly missing (never imputed as absent protein). Broad GTEx non-lymphoid RNA flags potential on-target/off-tumor caution — not proof of clinical toxicity.

---

## 3. Strict Scientific Disclaimers

- `clinical_toxicity_proven = False` for all rows.
- Missing entries in HPA `RNA tissue specific nTPM` or `Reliability (IH)` represent unenriched/unreported fields, **never** zero expression.
- Normal-tissue RNA (`GTEx TPM`, `HPA nTPM`), IHC metadata, and DepMap cell-line copy number ([phase35_depmap_cn_analysis.md](phase35_depmap_cn_analysis.md)) remain in strictly separate tables and units.
- Zero changes applied to Phase 29 scores (`Panobinostat -> CD22 = 0.355`, `Panobinostat -> MS4A1 = 0.355`, `Dexamethasone -> CD33 = 0.120`).
