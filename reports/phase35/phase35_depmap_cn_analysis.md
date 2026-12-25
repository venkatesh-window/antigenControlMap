# Phase 35 — DepMap 24Q4 Copy-Number Safety Context (`CD33`, `CD38`, `GPNMB`)

**Isolated Table:** [phase35_depmap_cn_safety_context.csv](phase35_depmap_cn_safety_context.csv) (`3` rows)  
**Source Dataset:** `DEPMAP_24Q4_PUBLIC` (`data/raw/depmap_24q4/OmicsAbsoluteCNGene.csv`, `OmicsSomaticMutationsMatrixDamaging.csv`, `Model.csv`; CC BY 4.0)  
**Strict Separation Rule:** `combined_with_normal_tissue_expression = False` — cell-line somatic copy number is never pooled with GTEx/HPA normal-tissue expression.

---

## 1. Cohort Alignment Verification

Using `Model.csv` (`2,105` total models; `260` `OncotreeLineage == 'Lymphoid'`; `35` `B-Lymphoblastic` / `B-ALL` subtype models), `CD19 (930)` returns exactly **`220` lymphoid** and **`33` B-ALL** lines with absolute CN measurements — matching `reports/phase5/phase5_copy_number_summary.csv` verbatim.

---

## 2. Absolute Copy-Number & Damaging-Mutation Summary

| Gene | Ensembl / DepMap Col | All / Lymph / B-ALL `n` | B-ALL Median CN (`min–max`) | B-ALL Deep Del (`<0.5`) | B-ALL Het Loss (`<1.5`) | B-ALL Gain (`>2.5`) | Lymphoid Het Loss / Gain | B-ALL / Lymph Damaging Mut. | B-ALL Het-Loss Cell Lines |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **`CD33`** | `ENSG00000105383` / `CD33 (945)` | `1,607 / 220 / 33` | **`2.0`** (`2.0–3.0`) | **`0`** | **`0`** | **`4`** | `2` / `58` | `0` / `0` | `none` |
| **`CD38`** | `ENSG00000004468` / `CD38 (952)` | `1,607 / 220 / 33` | **`2.0`** (`1.0–4.0`) | **`0`** | **`3`** | **`7`** | `10` / `56` | `0` / `0` | `697; HB1119; HG3` |
| **`GPNMB`** | `ENSG00000136235` / `GPNMB (10457)` | `1,607 / 220 / 33` | **`2.0`** (`1.0–4.0`) | **`0`** | **`6`** | **`8`** | `13` / `85` | `0` / `0` | `KASUMI2; RS411; SEM; SEMK2; TOM1; Z181` |

*(Exact per-line gain lists: `CD33` = `ALLPO; CII; MHHCALL2; NALM16`; `CD38` = `ALLPO; CII; MHHCALL2; NALM16; NALM6; REH; SUPB8`; `GPNMB` = `ALLPO; BALL1; CII; GRANTA452; MHHCALL2; NALM16; TANOUE; U698M`; pan-cancer median CN = `3.0` (`CD33`), `2.0` (`CD38`), `3.0` (`GPNMB`). Source: [phase35_depmap_cn_safety_context.csv](phase35_depmap_cn_safety_context.csv).)*

---

## 3. Limitations & Interpretation

- All three loci remain **diploid (median CN `2.0`) with `0` deep deletions and `0` damaging mutations** across the `33` profiled B-ALL cell lines.
- `CD38` (`3/33`) and `GPNMB` (`6/33`) show heterozygous losses in subsets of lines, whereas `CD33` shows `0/33` losses (`4/33` gains).
- Cell-line CN profiles are unperturbed baseline genomics; they do **not** reflect post-CAR-T selective pressure or surface protein abundance, and do **not** modify Phase 29 scores.
