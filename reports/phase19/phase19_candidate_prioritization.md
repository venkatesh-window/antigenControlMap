# Phase 19: Evidence-Weighted CAR-T Antigen Restoration Candidate Prioritization

- **Generated UTC:** `2026-12-20T03:52:51Z`
- **Analysis Mode:** Read-only integration of existing Phase 0-18 outputs (`19` candidates x `5` target antigens = `95` evaluated pairs)
- **Confidence Distribution:** `{"HIGH": 0, "MODERATE": 6, "LOW": 62, "INSUFFICIENT_EVIDENCE": 27}`
- **Score Ceiling Enforced:** `<= 0.70` (zero post-perturbation surface-protein proof exists)
- **Clinical Efficacy / Therapeutic Recommendation:** **`False`** — future wet-lab validation prioritization only.

## Executive Summary

- **`HIGH` confidence candidates: `0 / 95`.** No candidate has direct, independent B-ALL perturbation evidence paired with post-perturbation total-protein and cell-surface antigen confirmation.
- **`MODERATE` confidence RNA-only evidence (`6` pairs: `2` `RNA_UP` + `4` `RNA_DOWN`; `MODERATE` measures RNA statistical strength, not restoration direction):**
  - **Potential subtype-specific `RNA_UP` hypotheses (`2` pairs — KOPN-8 microarray only, NOT CD19):** `Panobinostat -> CD22` (`+0.7361` RMA `log2`, `FDR=0.0300`, `priority_score=0.6000`) and `Panobinostat -> CD20/MS4A1` (`+2.7958` RMA `log2`, `FDR=0.00732`, `priority_score=0.5500`). `CD22` edges `CD20/MS4A1` solely because of the `visibility_component` (`0.10` vs `0.05`), not a larger RNA change. Neither raises `CD19`, neither replicates in `SEM` or `REH`, and neither has protein/surface confirmation.
  - **Statistically supported `RNA_DOWN` / adverse-escape signals (`4` pairs — NOT restoration candidates; all scored `0.0000`):** `MALT1-MI2 -> CD22` (`GSE221273`, `n=12` B-ALL lines, `UNACCEPTABLE_COLLATERAL_LOSS`), `Panobinostat -> CD33` (`GSE78234` `SEM` microarray, `-0.6273` RMA `log2`, `FDR=0.0127`), `MALT1-MI2 -> CD20/MS4A1` (`GSE221273`, `n=12` B-ALL lines, `UNACCEPTABLE_COLLATERAL_LOSS`), and `ZNF217 -> CD20/MS4A1` (`GSE272398` `KOPN-8` bulk RNA-seq, both sgRNAs `-2.1212`/`-2.4552` `l2fc`, `padj <= 1.67e-06`).
- **`CD19` specifically:** **Zero (`0 / 19`)** `HIGH` or `MODERATE` restoration candidates exist. Leading `LOW`-confidence triage hypotheses for future experimental testing (ranked by confidence tier first, then direction within tier, then heuristic triage score) include `5-Azacytidine` (`GSE212591`, `n=6`, `CD19 +0.0820`, `BH_FDR=0.6392`, rank `7`, score `0.4300`, non-significant minimal trend), `Decitabine` (`GSE212591`, `n=6`, `CD19 +0.2193`, `BH_FDR=0.2470`, rank `13`, score `0.3100`, **`CD276 +1.30` checkpoint warning**), `NUDT21` (`GSE191007` KO, `n=3`, `CD19 +0.6919`, `BH_FDR=0.2618`, rank `17`, score `0.1100`, **pan-essential toxicity warning**), `PAX5` (Phase 13 #1 observational correlate, rank `38`, score `0.2747`, **no direct B-ALL rescue assay**), and `EBF1` (Phase 13 #2 observational correlate, rank `40`, score `0.2025`, `21/51` GTEx non-lymphoid tissues `>=10 TPM`).

## Per-Antigen Confidence Overview (Strict Separation)

| target_antigen | HIGH | MODERATE | LOW | INSUFFICIENT_EVIDENCE | top_candidate_by_score |
| --- | --- | --- | --- | --- | --- |
| CD19 | 0 | 0 | 15 | 4 | 5-Azacytidine (TREND_UP_NS) |
| CD22 | 0 | 2 | 13 | 4 | Panobinostat (UP_IN_KOPN8) |
| CD20/MS4A1 | 0 | 3 | 13 | 3 | Panobinostat (UP_IN_KOPN8) |
| CD33 | 0 | 1 | 7 | 11 | ZNF217 (NO_SIGNIFICANT_CHANGE) |
| CD276 | 0 | 0 | 14 | 5 | 5-Azacytidine (TREND_UP_UNVERIFIED_FDR) |

## All `MODERATE` Confidence Pairs (RNA-Only; Restoration vs Downregulation Separated)

| overall_rank | target_antigen_display | candidate_name | candidate_type | supporting_datasets | evidence_modality | direction_of_effect | priority_score_0_to_0_70 | confidence_category | secondary_antigen_escape_note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | CD22 | Panobinostat | drug | GSE78234 | microarray_gpl570_rma_log2 | UP_IN_KOPN8 | 0.6000 | MODERATE | none_recorded |
| 2 | CD20/MS4A1 | Panobinostat | drug | GSE78234 | microarray_gpl570_rma_log2 | UP_IN_KOPN8 | 0.5500 | MODERATE | none_recorded |
| 3 | CD22 | MALT1-MI2 | drug | GSE221273 | existing_phase7_14_bulk_or_pseudobulk_rna | DOWN_COLLATERAL_LOSS | 0.0000 | MODERATE | UNACCEPTABLE_COLLATERAL_LOSS_PANEL |
| 4 | CD33 | Panobinostat | drug | GSE78234 | microarray_gpl570_rma_log2 | DOWN_IN_SEM | 0.0000 | MODERATE | none_recorded |
| 5 | CD20/MS4A1 | MALT1-MI2 | drug | GSE221273 | existing_phase7_14_bulk_or_pseudobulk_rna | DOWN_COLLATERAL_LOSS | 0.0000 | MODERATE | UNACCEPTABLE_COLLATERAL_LOSS_PANEL |
| 6 | CD20/MS4A1 | ZNF217 | regulator | GSE272398 | rnaseq_gpl24676_rsem_deseq2 | DOWN_CONCORDANT_2_SGRNAS | 0.0000 | MODERATE | CD20_LOSS_BOTH_SGRNAS |

## Top `CD19` Hypotheses for Future Experimental Triage (`LOW` / `INSUFFICIENT_EVIDENCE` Only)

| overall_rank | candidate_name | candidate_type | supporting_datasets | evidence_class | direction_of_effect | priority_score_0_to_0_70 | confidence_category | safety_flags |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 7 | 5-Azacytidine | drug | GSE212591 | direct_ball_perturbation_rna_phase7_14 | TREND_UP_NS | 0.4300 | LOW | none |
| 13 | Decitabine | drug | GSE212591 | direct_ball_perturbation_rna_phase7_14 | TREND_UP_NS | 0.3100 | LOW | none |
| 17 | NUDT21 | regulator | GSE191007 | direct_ball_perturbation_rna_phase7_14 | TREND_UP_NS | 0.1100 | LOW | broad_gtex_expression;pan_essential |
| 23 | Panobinostat | drug | GSE78234 | direct_ball_microarray_rna | NO_SIGNIFICANT_CHANGE | 0.2000 | LOW | none |
| 24 | ZNF217 | regulator | GSE272398 | direct_ball_crispr_ko_rnaseq | NO_SIGNIFICANT_CHANGE | 0.1800 | LOW | none |
| 30 | Vorinostat | drug | GSE34880 | direct_ball_perturbation_rna_phase7_14 | TREND_DOWN_NS | 0.2500 | LOW | none |
| 32 | IKZF1 | regulator | GSE225754 | direct_ball_perturbation_rna_phase7_14 | TREND_DOWN_NS | 0.2000 | LOW | none |
| 35 | MALT1-MI2 | drug | GSE221273 | direct_ball_perturbation_rna_phase7_14 | TREND_DOWN_NS | 0.1000 | LOW | none |
| 36 | ZNF143 | regulator | GSE191007 | direct_ball_perturbation_rna_phase7_14 | TREND_DOWN_NS | 0.0000 | LOW | broad_gtex_expression;pan_essential |
| 38 | PAX5 | regulator | Phase13_DepMap_SixPillar | indirect_pathway_or_correlate | UNKNOWN | 0.2747 | LOW | none |
| 39 | BTK | regulator | Phase13_DepMap_SixPillar | indirect_pathway_or_correlate | UNKNOWN | 0.2542 | LOW | none |
| 40 | EBF1 | regulator | Phase13_DepMap_SixPillar | indirect_pathway_or_correlate | UNKNOWN | 0.2025 | LOW | moderate_gtex_expression |

## Strict Modality, Safety & Scientific Boundaries

- **Modalities kept strictly separated:** `microarray_gpl570_rma_log2` (`GSE78234`), `rnaseq_gpl24676_deseq2_vst` (`GSE214319`), `rnaseq_gpl24676_rsem_deseq2` (`GSE272398`), existing Phase 7/14 RNA cohorts (`GSE191007`, `GSE212591`, `GSE221273`, `GSE225754`, `GSE34880`), observational correlates (DepMap), baseline-only surface-protein evidence (`MENDELEY_X6KKJP7XYV` AbSeq, `GSE302493` AbSeq, `PXD016800`), and GTEx/HPA normal-tissue safety tables are never pooled into a single effect size.
- **Critical RNA-vs-surface decoupling:** In paired `MENDELEY_X6KKJP7XYV` B-ALL samples (`n=3` pairs), surface CD19 AbSeq collapses `-2.3822` to `-2.9292` CLR while mRNA stays nearly flat (`+0.0305` to `-0.1293` log1p). Thus RNA increases never prove surface restoration.
- **Safety & missing-data warnings:** `PRDX1`, `SRSF3`, `NUDT21`, `SPPL3`, `CD276`, and `CD81` show broad normal-tissue expression (`GTEx`/`HPA`); `ZNF143`, `NUDT21`, and `SRSF3` carry DepMap pan-essentiality risk; `CD33` is absent from cached GTEx/HPA tables (myeloid lineage risk requires external audit).
- **Untested / excluded hypotheses kept honest:** `Ibrutinib` (`GSE169152` excluded corrupted), `Tirabrutinib`, and `Tazemetostat` remain `INSUFFICIENT_EVIDENCE` with `priority_score_0_to_0_70 = NaN` (never fabricated as zero).
- **CellGemma status:** `0 / 13` decoders match B-ALL; B-ALL eligibility gate remains `NOT_ELIGIBLE_FOR_BALL_PREDICTION`. No training, GPU inference, or raw downloads occurred.

## Generated Artifacts & Full Matrix

- `reports/phase19/candidate_rankings.csv` — all `95` ranked `(candidate, target_antigen)` pairs with transparent score components.
- `reports/phase19/candidate_evidence_matrix.csv` — unranked full evidence matrix with dataset provenance, modality tags, protein/surface status, safety notes, and limitations.
- `reports/phase19/phase19_provenance.json` — SHA-256 checksums for all 10 upstream input CSVs, scoring formula, and confidence rubric.
