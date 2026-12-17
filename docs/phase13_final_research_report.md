# CellGemma-Powered Antigen Control Map: Final Scientific Consolidation Report (Phases 0–13)

**Full Research Title:** CellGemma-Powered Antigen Control Map: A Six-Pillar Computational Framework for Discovering Antigen-Restoration Mechanisms and Drug Candidates in CAR-T Resistance  
**Repository:** `venkatesh-window/antigenControlMap` (`main` branch)  
**Budget:** INR 0 (100% open-source software and public datasets)  
**Cloud Model Reference:** `google/cellgemma-e4b` (pinned revision `6212145e0131d3744171739ea5232afc6aaa7c76`)  
**Consolidation Date:** 2026-12-17

---

## 1. Abstract

Target-antigen escape—most prominently CD19 loss or epitope down-modulation—remains a leading mechanism of relapse after chimeric antigen receptor T-cell (CAR-T) therapy in B-cell acute lymphoblastic leukemia (B-ALL). Here we consolidate Phases 0–13 of the **CellGemma Antigen Control Map** under strict zero-budget and scientific-honesty constraints into a deduplicated, source-verified **285-record Master Scientific Evidence Ledger** integrating transcriptional, copy-number, CRISPR dependency, healthy-tissue immunohistochemistry, whole-cell lysate, cell-surface N-glycoprotein mass spectrometry, and paired single-cell CITE-seq/AbSeq datasets across six CAR-T target antigens (`CD19`, `CD22`, `MS4A1`/`CD20`, `CD79A`, `CD72`, `CD276`) and 21 candidate regulators. Across verified Phase 3–12 cohorts, transcriptional lineage factors **PAX5** (`0.6926`), **EBF1** (`0.6251`), **BTK** (`0.5788`), **ZNF143** (`0.5494`), **PRDX1** (`0.5058`), and **IKZF1** (`0.5043`) rank highest under a weighted Six-Pillar aggregation capped at `0.70` due to absent post-perturbation cell-surface CD19 measurements. Independent DepMap Chronos (`n=1,178` Pan-Cancer; `n=70` B-cell lines) and Human Protein Atlas (51 tissues) screens reveal severe pan-essentiality and ubiquitous off-tumor expression for RNA-processing regulators (`SRSF3` Chronos `-2.572`, `NUDT21` `-1.714`, `ZNF143` `-0.551`, all 46 non-lymphoid tissues >=10 nTPM). Audit of **82 compound-target hypotheses** confirms **0** statistically significant B-ALL CD19 RNA rescue outcomes (`BH-FDR < 0.05`) and **0** experimentally proven surface CD19 restorations, while exposing collateral downregulation of `CD22`, `MS4A1`, `CD79A`, and `CD72` upon MALT1 inhibition (`MI-2`, `GSE221273`, `n=12` B-ALL lines, `FDR = 0.0073–0.0284`) and checkpoint `CD276` elevation trends with Decitabine (`+1.3024` log2FC, `p=0.0338`, `FDR=0.1128`). Single-cell paired BD AbSeq profiling (`GSE302493`, `42,999` cells across `n=2` PDX mice) confirms substantial RNA-to-surface decoupling (`CD19` Spearman `rho = 0.125`, `CD22` `rho = 0.0113`). Live `google/cellgemma-e4b` cloud inference (`0/13` planned perturbations) remains deferred under `OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE` with all predictions preserved strictly as `NaN`.

---

## 2. Introduction

Anti-CD19 CAR-T therapies achieve high initial remission rates in relapsed/refractory B-ALL, yet 30–60% of relapses exhibit reduced, spliced, epitope-masked, or abolished CD19 expression. Pharmacological or genetic preservation and restoration of CAR-T target density requires separating reversible transcriptional or post-transcriptional repression from irreversible biallelic *CD19* genetic deletion, distinguishing mRNA shifts from plasma-membrane epitope accessibility, guarding against host tissue toxicity and collateral loss of fallback antigens (`CD22`, `CD20`/`MS4A1`, `CD79A`, `CD72`), and rigorously validating perturbation hypotheses across independent B-ALL models.

The **CellGemma Antigen Control Map** was developed progressively across Phases 0–13 (note: repository audit confirms Phase 11 was never implemented or committed; all consolidation requirements are unified cleanly in Phase 13). Every analytical stage distinguishes between computational hypotheses, statistical associations, perturbation-supported findings, deferred cloud foundation-model tasks, and unexecuted wet-lab validation.

---

## 3. Research Problem

Existing antigen-escape discovery workflows suffer from five recurrent analytical failures:
1. **Assay Conflation:** Treating bulk or single-cell mRNA changes as proof of functional CAR-T target epitope density on the leukemia cell membrane.
2. **Irreversibility Blindness:** Nominating transcriptional activators without screening whether clinical tumors or models harbor deep copy-number deletions or truncating mutations in *CD19* or core regulators (*PAX5*, *EBF1*, *IKZF1*).
3. **Essentiality & Off-Tumor Toxicity Blindness:** Prioritizing ubiquitous splicing or polyadenylation regulators without accounting for severe pan-essentiality or broad expression across healthy organs and infiltrating CAR-T cells.
4. **Statistical Pseudoreplication & Context Leakage:** Treating thousands of sequenced single cells from a single co-culture dish as independent patients, or extrapolating perturbation models trained on non-B-ALL lineages (`Jurkat` T-ALL, `K562` CML, solid tumors in `Tahoe-100M`) directly to B-ALL without context auditing.
5. **Single-Antigen Myopia:** Ignoring collateral downregulation of alternative CAR targets (`CD22`, `MS4A1`, `CD79A`, `CD72`) or induction of inhibitory checkpoints (`CD276`/`B7-H3`).

---

## 4. Objectives

1. **Audit Project-Wide Status:** Classify all Phase 0–13 workstreams into strictly verified maturity categories (`implemented`, `tested_locally`, `executed_in_cloud`, `independently_validated`, `experimentally_validated`, `deferred`, `not_executed`, `hypothesis`).
2. **Construct a Source-Verified Evidence Ledger:** Unify 285 deduplicated biological records (`master_evidence_ledger.{csv,json}`) with explicit provenance, sample sizes, statistics, measurement layers, and limitations.
3. **Reassess Six-Pillar Candidate Rankings:** Verify mathematical reproducibility of the 21-regulator baseline index and enforce the `<= 0.70` score ceiling absent direct surface-antigen proof.
4. **Audit the 82-Compound Drug Space:** Classify every small-molecule and biological entry strictly against real B-ALL RNA cohorts, surface-protein gaps, and safety flags.
5. **Preserve Honest Cloud & Experimental Boundaries:** Retain Phase 12 `OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE`, preserve unexecuted CellGemma predictions as `NaN`, and provide a complete CPU/GPU reproducibility specification (`docs/phase13_reproducibility.md`).

---

## 5. Computational Methodology

All offline verification, statistical modeling, ledger synthesis, and figure generation executed deterministically on CPU (`Python 3.12.10`, `pandas 3.0.5`, `numpy 2.5.2`, `scipy 1.18.1`, `matplotlib 3.11.2`, random seed `42`, budget INR 0):

- **Assay-Stratified Preprocessing:** Bulk RNA-seq counts normalized via `log2(CPM+1)` (or published TMM in `GSE212591`), microarrays preserved as `log2 RMA` (`GSE78234`) or `log2(MAS5+1)` (`GSE34880`), and single-cell cohorts aggregated to biological sample/line/mouse pseudobulk prior to two-sided paired/Welch t-tests and Mann-Whitney U tests with Benjamini-Hochberg false discovery rate (`BH-FDR < 0.05`) correction.
- **Unit-of-Analysis Enforcement:** Unpaired single-cell co-culture comparisons (`GSE176418`, 728 SMART-seq2 cells from `n=1` CAR-T vs `n=1` control dish) were isolated and excluded from inferential validation scores (`PSEUDOREPLICATED_SINGLE_EXPERIMENT_EXCLUDED`). Corrupted multi-dot matrices (`GSE169152`, 98.8% malformed decimals) were quarantined (`EXCLUDED_CORRUPTED_DECIMALS`).
- **Six-Pillar Weighted Scoring (`config/scoring_config.yaml`):** Linear weighted aggregation (`0.15 P1 + 0.25 P2 + 0.15 P3 + 0.20 P4 + 0.10 P5 + 0.15 P6`), verified across all 21 candidates (`max_abs_diff = 0.0` vs Phase 7/8 tables) and capped at `0.70` when direct post-treatment surface CD19 restoration is unproven.
- **CellGemma Preflight & Target-Visibility Audit:** Inspected pinned `google/cellgemma-e4b` (`6212145e0131d3744171739ea5232afc6aaa7c76`, 8,453,065,728 parameters, `15.46 GB` BF16 / `6.999 GiB` unquantized `embed_tokens` + `PLE` tables / `9.071 GiB` static 4-bit NF4). Hardware preflight (`mem_get_info` / CUDA / `transformers >= 5.18.0`) blocks unsafe CPU downloads cleanly.

![Project Execution Transparency Matrix](../reports/phase13/figures/fig6_project_execution_status.png)
*Figure 6. Phase 0–13 workstream execution status audit across 17 project milestones (`4` independently_validated, `6` tested_locally, `2` implemented, `1` hypothesis [82 compounds], `1` deferred [`OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE`], `3` not_executed including Phase 11 absence, GPU inference, and wet-lab validation, `0` executed_in_cloud, and `0` experimentally_validated).*

---

## 6. Dataset Descriptions

Across the unified registry (`data/registry/dataset_registry.csv`, `n=29`: `11 HIGH`, `14 MEDIUM`, `2 LOW`, `2 UNSUITABLE`) and expanded Phase 5–8 cohorts, analyses span:
- **B-ALL Transcriptomics & Clinical Relapse:** `GSE153670` (27 ENSIGN/ELIANA bone marrow samples: 19 CR vs 8 NR), `GSE153697` (1 patient paired pre-CAR-T vs CD19-negative relapse scRNA pseudobulks, `n=4`), `GSE255306` (parental vs CD19-immunotoxin-resistant REH, `n=2` descriptive), `GSE309375` (65 CART19/CART22 patient + IL-10 line samples).
- **Experimental Genetic & Pharmacologic Perturbations:** `GSE191007` (41 RNA-seq samples across BCP-ALL lines `697, NALM6, Reh` and mature `HG3, TMD8` for `sgZNF143`/`sgNUDT21`), `GSE130819` (Nalm6 Brunello CRISPR screen under CART19, `n=9`), `GSE212591` (6 KMT2A-r ALL lines `5-Azacytidine` & `Decitabine`, `n=54`), `GSE221273` (12 matched B-ALL lines `MI-2` MALT1 inhibitor, `n=24`), `GSE78234` (`SEM, KOPN8, REH` Panobinostat `n=3` lines; Jurkat excluded), `GSE34880` (`n=6` primary pre-B ALL patients Vorinostat), `GSE225754` (`NALM6, REH, SUP-B15` `shIKZF1`, `n=3` lines), `GSE304223` (`NALM-6` Albendazole, `n=6`).
- **Genomic, Proteomic & Healthy Tissue References:** `DEPMAP_24Q4_PUBLIC` (`n=1,607` WES CN / `220` lymphoid / `33` B-ALL; `n=1,178` Pan-Cancer / `70` B-cell Chronos), `CCLE_PROTEOMICS_2020` (`375` total-cell lysate TMT-MS3 lines), `PXD016800` (`27` B-ALL/lymphoma cell-surface biotin N-glycoprotein LC-MS/MS runs), `GSE302493` (Adult BCP-ALL `PDLTC-CR` PDX: `42,999` paired scRNA + BD AbSeq cells from `M72, M73` + sorted `CD44+`/`CD44-` across `M60, M62, M63`), `HPA_ANTIGEN_PANEL` (`51` normal tissues + blood cells + IHC), and `PMC9188573` (`SPPL3` glycosylation negative control).
- **Upstream CellGemma Reference Compendia (Out-of-Context for B-ALL):** `FIGSHARE_29498366` (`K562, Jurkat, HepG2, RPE1`), `TAHOE_100M` (`95.6M` cells, 102 solid tumor lines, `0` B-ALL lines), `GSE139944` (`SciPlex 3`), `GSE133344` (`Norman`), `GSE92742`/`GSE70138` (`LINCS L1000`).

---

## 7. Six-Pillar Framework

Pillar scores aggregate verified biological mechanisms (`P1`), experimental/observational regulator recovery (`P2`), total vs surface proteomics (`P3`), safety/essentiality selectivity (`P4`), secondary antigen escape trade-offs (`P5`), and independent validation (`P6`). Because direct post-treatment surface CD19 restoration remains unmeasured experimentally (`surface_protein_restoration_proven = False`), all integrated indices are strictly capped at `<= 0.70`.

| Phase 13 Rank | Gene | Phase 13 Index | Recomputed Index (Abs Diff) | P1 Mech | P2 Reg | P3 Prot | P4 Safety | P5 Escape | P6 Valid | Safety Tier |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **1** | **PAX5** | **0.6926** | `0.6926` (`0.0`) | 0.87 | 0.4536 | 0.5315 | 1.00 | 0.58 | 0.74 | `FAVORABLE_PRECLINICAL_SELECTIVITY` |
| **2** | **EBF1** | **0.6251** | `0.6251` (`0.0`) | 0.87 | 0.3382 | 0.5000 | 0.80 | 0.58 | 0.78 | `FAVORABLE_PRECLINICAL_SELECTIVITY` |
| **3** | **BTK** | **0.5788** | `0.5788` (`0.0`) | 0.85 | 0.1871 | 0.5000 | 1.00 | 0.50 | 0.53 | `FAVORABLE_PRECLINICAL_SELECTIVITY` |
| **4** | **ZNF143** | **0.5494** | `0.5494` (`0.0`) | 0.87 | 0.5385 | 0.5118 | 0.25 | 0.48 | 0.73 | `LOW_SAFETY_ESSENTIAL` |
| **5** | **PRDX1** | **0.5058** | `0.5058` (`0.0`) | 0.85 | 0.2333 | 0.5000 | 0.45 | 0.35 | 0.80 | `MODERATE_CAUTION` |
| **6** | **IKZF1** | **0.5043** | `0.5043` (`0.0`) | 0.87 | 0.2971 | 0.5000 | 0.60 | 0.58 | 0.31 | `MODERATE_CAUTION` |
| **7** | **CD81** | **0.4717** | `0.4717` (`0.0`) | 0.64 | 0.3987 | 0.5500 | 0.35 | 0.35 | 0.59 | `MODERATE_CAUTION` |
| **13** | **SPPL3** | **0.4108** | `0.4108` (`0.0`) | 0.47 | 0.1500 | 0.5456 | 0.50 | 0.55 | 0.44 | `MODERATE_CAUTION` |
| **17** | **NUDT21** | **0.3730** | `0.3730` (`0.0`) | 0.74 | 0.0500 | 0.5098 | 0.00 | 0.86 | 0.58 | `LOW_SAFETY_ESSENTIAL` |
| **21** | **SRSF3** | **0.2968** | `0.2968` (`0.0`) | 0.74 | 0.0000 | 0.5151 | 0.00 | 0.35 | 0.49 | `LOW_SAFETY_ESSENTIAL` |

*(Complete 21-gene reassessment matrix recorded in `reports/phase13/phase13_six_pillar_reassessment.csv`.)*

![Six-Pillar Ranking](../reports/phase13/figures/fig1_six_pillar_ranking.png)
*Figure 1. Integrated Six-Pillar evidence scores across all 21 candidate regulators (`reports/phase13/phase13_six_pillar_reassessment.csv`), stratified by DepMap/HPA safety concern tiers and constrained below the `0.70` surface-protein-proof ceiling.*

---

## 8. Regulator Discovery Findings

Integration across co-expression, copy-number, CRISPR perturbation, essentiality, and HPA atlases separates true lineage-restricted transcriptional correlates from hazardous housekeepers or RNA-blind modulators:

- **PAX5 (#1, `0.6926`) & EBF1 (#2, `0.6251`):** Strongest CD19 RNA correlates across DepMap lymphoid lines (`n=186`: `PAX5 r = 0.8142, FDR = 2.27e-41`; `EBF1 r = 0.7530, FDR = 3.84e-32`) and ENSIGN/ELIANA patient marrows (`PAX5 r = 0.5617`; `EBF1 r = 0.5769`). Both exhibit lineage-restricted B-cell dependency (`PAX5` B-cell Chronos `-0.6758` vs Pan-Cancer `-0.0825`; `EBF1` `-0.8335` vs `-0.0035`) and restricted healthy-tissue footprints (`PAX5` `0/46` non-lymphoid tissues >=10 nTPM, `0/82` High/Med IHC, `T/NK max = 0.2 nTPM`; `EBF1` `6/46` tissues >=10 nTPM, `T/NK = 0.1 nTPM`, IHC absent in TSV). Crucially, DepMap `OmicsCNGene` reveals somatic deletions in B-ALL (`PAX5`: `2` deep deletions `<0.5` in `TOM-1`/`Z-119`, `4` heterozygous losses in `33` B-ALL lines; `EBF1`: `1` deep deletion in `TOM-1`), warning that genomic *PAX5*/*EBF1* loss limits transcriptional reversibility. Also, no direct B-ALL overexpression rescue experiment is yet present.
- **BTK (#3, `0.5788`) & IKZF1 (#6, `0.5043`):** Strong lymphoid CD19 RNA correlation (`BTK r = 0.7483`; `IKZF1 r = 0.1884`) and low non-lymphoid HPA burden (`BTK` `2/46` tissues, `4/111` High/Med IHC; `IKZF1` `4/46` tissues, though `T/NK max = 46.9 nTPM`). `BTK` is absent from `OmicsAbsoluteCNGene` (chrX ploidy omission — never inferred as diploid); `IKZF1` exhibits `1` deep deletion and `5` heterozygous losses in 33 B-ALL lines, and `shIKZF1` (`GSE225754`, `n=3` lines) reduced CD19 RNA mildly (`LFC = -0.2586`, `FDR = 0.5117`).
- **PRDX1 (#5, `0.5058`):** Ranks #5 based on `DepMap` lymphoid correlation (`r = 0.5333`, `FDR = 4.42e-13`) and ENSIGN/ELIANA correlation (`r = 0.6917`, `p = 0.0310`), but lacks direct B-ALL perturbation tests and was absent from the 20-gene Phase 5 HPA/Chronos extract (carrying a conservative `0.45` safety tier).
- **ZNF143 (#4, `0.5494`), NUDT21 (#17, `0.3730`), & SRSF3 (#21, `0.2968`):** Experimental BCP-ALL knockouts (`GSE191007`) confirm that `sgZNF143` lowers CD19 RNA across `697` (`-2.9729`), `NALM6` (`-2.0271`), and `Reh` (`+0.5502`) with BCP-ALL pooled `LFC = -1.6928` (`n=3` paired lines, `p=0.0569`, `BH-FDR = 0.2847`), whereas `sgNUDT21` elevates CD19 RNA across BCP-ALL lines (`+0.6919` pooled LFC, `FDR = 0.2618`) while decreasing CD19 in mature B-cell lines (`HG3 -0.5503`, `TMD8 -0.2160`). However, all three are **pan-essential** (`SRSF3` Chronos `-2.5719`, `NUDT21 -1.7144`, `ZNF143 -0.5511`), expressed across `46/46` non-lymphoid HPA tissues for `NUDT21`/`SRSF3` and `10/46` (`T/NK = 28.1 nTPM`) for `ZNF143`, precluding direct systemic inhibition/depletion without selective toxicity risk.
- **CD81 (#7, `0.4717`) & SPPL3 (#13, `0.4108`):** `CD81` is an essential co-chaperone for CD19 surface trafficking (`Spearman r = 0.5950` in DepMap), yet ubiquitous across `46/46` non-lymphoid HPA tissues (`seminal vesicle 1494.1 nTPM`, `T/NK 34.1 nTPM`). `SPPL3` regulates CD19 N-glycosylation post-translationally (`PMC9188573`, negative-control RNA-blind escape gene; near-zero mRNA correlation `r = -0.095`).

![Regulator Evidence Comparison](../reports/phase13/figures/fig2_regulator_evidence_comparison.png)
*Figure 2. Comparison of the top priority candidate regulators across CD19 RNA correlation (`DepMap` `n=186` lymphoid lines; `GSE153670` `n=27` patient marrows) versus DepMap CRISPR Chronos dependency (`n=1,178` Pan-Cancer; `n=70` B-cell lines) and HPA normal-tissue count (`>=10` nTPM among 46 non-lymphoid tissues).*

---

## 9. Drug Screening Findings

Exhaustive audit of all **82 candidate compounds** (`reports/phase13/phase13_drug_evidence_review.csv`) yields a disciplined negative/cautionary conclusion:
- **Direct B-ALL CD19 RNA Restoration Proven (`FDR < 0.05`):** **0 / 82**
- **Total-Protein Restoration Proven:** **0 / 82**
- **Cell-Surface CD19 Restoration Proven:** **0 / 82**
- **Secondary-Antigen Effects Without Significant CD19 Rescue:** **3** compounds evaluated directly in verified B-ALL RNA cohorts:
  - `Decitabine` (`GSE212591`, `n=6` KMT2A-r ALL line pseudobulks): CD19 `LFC = +0.2193` (`FDR = 0.2470`, non-significant), paired with checkpoint `CD276` elevation trend (`+1.3024`, paired `p = 0.0338`, `FDR = 0.1128`) and `MS4A1` elevation (`+1.7600`, `p = 0.0275`, `FDR = 0.1128`).
  - `5-Azacytidine` (`GSE212591`, `n=6` lines): CD19 `LFC = +0.0820` (`FDR = 0.6392`, non-significant).
  - `Panobinostat` (`GSE78234`, `n=3` lines `SEM, KOPN8, REH`): CD19 `LFC = -0.0970` (`FDR = 0.4578`), accompanied by nominal `CD72` decrease (`-0.4886`, paired `p = 0.0248`, `FDR = 0.3084`).
- **Additional Non-82 B-ALL Experimental Benchmarks:**
  - `Vorinostat` (`GSE34880`, `n=6` primary pre-B ALL patients): CD19 `LFC = -0.0417` (`FDR = 0.8959`).
  - `MI-2` MALT1 inhibitor (`GSE221273`, `n=12` matched B-ALL lines): CD19 `LFC = -0.0264` (`FDR = 0.6496`), alongside statistically significant collateral antigen loss (`CD22`, `MS4A1`, `CD79A`, `CD72`).
  - `Ibrutinib` (`GSE169152`): excluded from numeric scoring due to 98.8% upstream decimal corruption.
- **Essentiality & Toxicity Concerns (`n=23`):** Includes `TCDD` (`Disqualified safety concern`), `PF-477736` (targeting essential `ZNF143`), and `SYK`/`TCF3`/`RHOA`/`CD81`-linked agents with `safety_score <= 0.35` (`Fostamatinib`, `Niraparib`, `Simvastatin`, etc.).
- **Remaining Unverified Hypotheses (`n=56`):** Comprises **29** unvalidated mechanistic small-molecule hypotheses (e.g., `Tazemetostat`, `Tirabrutinib`, `Tucidinostat`, `Belinostat`, `Fludarabine`, `Imatinib`, `Bortezomib`) and **27** unsupported target associations (monoclonal/ADC biologics targeting `CD19`/`CD22`/`MS4A1`/`CD276` directly rather than modulating antigen transcription).

![Drug Evidence Classification](../reports/phase13/figures/fig3_drug_evidence_classification.png)
*Figure 3. Audit breakdown of 82 compound-target hypotheses (Panel A) paired with observed sample-level CD19 RNA log2 fold changes across all experimentally tested B-ALL cohorts (Panel B; `0/5` achieve BH-FDR `< 0.05`).*

---

## 10. Secondary Antigen Escape Findings

Across six CAR-T targets (`CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD276`), B-ALL cohorts demonstrate both coordinated B-lineage co-regulation (`DepMap` `n=186` lymphoid lines Spearman vs CD19: `CD22 r = 0.7625`, `CD79A r = 0.7608`, `CD72 r = 0.7087`, `MS4A1 r = 0.6837`; contrast `CD276 r = -0.2618`) and critical intervention-induced trade-offs:
- **Severe Collateral B-Antigen Suppression Under `MI-2` (`GSE221273`, `n=12` B-ALL lines):** While CD19 mRNA was nearly flat (`-0.0264`, `FDR = 0.6496`), MALT1 inhibition significantly suppressed **all four alternative B-cell CAR targets**: `CD72` (`-0.5071`, `FDR = 0.0117`), `MS4A1` (`-0.3751`, `FDR = 0.0073`), `CD22` (`-0.2450`, `FDR = 0.0267`), and `CD79A` (`-0.1736`, `FDR = 0.0284`).
- **Divergent Perturbation Patterns (`GSE191007`):** `sgZNF143` reduced CD19 RNA (`-1.6928`) while shifting `MS4A1` positively (`+0.5531`, paired `p = 0.0265`, `FDR = 0.2353`), whereas `sgNUDT21` induced `MS4A1` broadly (`+3.1255`, paired `p = 0.0092`, `FDR = 0.1760`) alongside positive trends on `CD19`, `CD22`, `CD79A`, and `CD72`.
- **Inhibitory Checkpoint Induction Risk (`CD276`):** `Decitabine` showed a `CD276` RNA increase (`+1.3024`, paired `p = 0.0338`, `FDR = 0.1128`). Whether chromatin-remodeling drugs induce suppressive checkpoints while failing to raise CD19 requires dedicated functional testing.
- **Clonal Resistance Plasticity (`GSE302493` `CD44+` vs `CD44-` `M60/62/63` PDX & `GSE255306` REH):** Immunotoxin-resistant REH showed co-downregulation of `CD19` (`-1.475`), `CD22` (`-0.682`), `CD79A` (`-0.796`), and `CD72` (`-1.098`). Conversely, matched `CD44+` PDLTC-CR PDX cells showed elevated RNA for `CD22` (`+1.6757`, `FDR = 0.0396`), `CD72` (`+0.6451`, `FDR = 0.0396`), and `CD19` (`+0.6351`, `FDR = 0.0428`), illustrating heterogeneous lineage states.

![Antigen Escape Trade-Off Matrix](../reports/phase13/figures/fig4_antigen_escape_tradeoff.png)
*Figure 4. Six-antigen RNA log2 fold-change matrix across nine independent B-ALL genetic, pharmacologic, and PDX contrasts (`*` indicates sample-level/pseudobulk BH-FDR `< 0.05`). Notice widespread statistically significant collateral loss of `CD22`, `MS4A1`, `CD79A`, and `CD72` under `MI-2` (`n=12` lines).*

---

## 11. RNA versus Protein versus Surface-Expression Findings

Enforcing strict three-level separation exposes why transcriptomics alone cannot claim therapeutic antigen restoration:
1. **Level 1 (RNA):** Strong B-cell co-expression among `CD19`, `CD22`, `MS4A1`, `CD79A`, and `CD72`.
2. **Level 2 (CCLE Whole-Cell Total Lysate TMT-MS3, `CCLE_PROTEOMICS_2020`):** RNA-to-total-protein Spearman concordance within matched lymphoid lines (`n=9..24`) reaches `r = 0.8947` for `CD22` (`n=19`, `FDR = 4.47e-6`), `r = 0.8077` for `MS4A1` (`n=13`, `FDR = 0.0040`), `r = 0.7182` for `CD72` (`n=11`, `FDR = 0.0320`), `r = 0.6667` for `CD19` (`n=9`, `FDR = 0.0790`), and `r = 0.5858` for `CD79A` (`n=17`, `FDR = 0.0320`), whereas `CD276` is weak in lymphoid lines (`r = 0.2673`, `n=24`) despite strong pan-cancer correlation (`r = 0.6990`, `n=370`). Critically, whole-cell lysate detects intracellular pools rather than folded membrane epitopes, and biotin surfaceome enrichment (`PXD016800`) even co-captures intracellular transcription/RNA factors (`PAX5` not detected; `EBF1` `26/27`, `SRSF3` `26/27`, `NUDT21` `17/27`, `BTK` `27/27` flagged as biotin co-capture artifacts rather than CAR targets).
3. **Level 3 (Single-Cell BD AbSeq Cell-Surface Epitopes, `GSE302493`, `42,999` cells across `n=2` PDX mice):** Across paired single cells from `GSM9104967` (`M72`, `n=21,706`) and `GSM9104969` (`M73`, `n=21,293`), single-cell mRNA vs surface AbSeq correlation is **near zero**: `CD19:SJ25C1` mean `rho = 0.1250` (`0.1340` M72, `0.1160` M73; despite 98.5–99.0% surface positivity vs only 16.3–22.1% mRNA detection due to dropout and protein half-life stability) and `CD22` mean `rho = 0.0113` (`0.0095` M72, `0.0130` M73; 43.3–45.8% surface positivity). This confirms quantitatively that mRNA abundance and membrane epitope presentation decouple at single-cell resolution, reinforced by post-translational `SPPL3` glycosylation blockade (`PMC9188573`).

![RNA Protein Surface Concordance](../reports/phase13/figures/fig5_rna_protein_surface_concordance.png)
*Figure 5. Strict empirical separation between Level 2 CCLE whole-cell lysate proteomics (`r` up to `0.895`), Level 3 single-cell BD AbSeq surface epitopes (`CD19 rho=0.125`, `CD22 rho=0.0113` across `42,999` BCP-ALL PDX cells), and `PXD016800` baseline surfaceome MS coverage (`n=27` unperturbed samples).*

---

## 12. CellGemma Implementation and Execution Status

All infrastructure for cloud-based `google/cellgemma-e4b` inference (`6212145e0131d3744171739ea5232afc6aaa7c76`) is implemented and locally verified, while GPU execution remains **honestly deferred**:
- **Target Visibility Solved (`Phase 8`):** Selection of the primary Pre-CART19 B-ALL bone marrow baseline (`GSE153670_PreCART19_BM_RAW`) places `CD19` naturally inside Google's unmodified official `top_k=1000` Source window (`#325` in `jurkat` vocabulary, `#356` in `tahoe` vocabulary; resolving `T-ALL`/`solid-tumor` rank exclusions `1,643`/`1,717` seen with non-B-ALL baselines).
- **Hardware & Quantization Audit (`Phases 7/10/12`):** The `8.45B`-parameter `Gemma4ForCausalLM` (`gemma4_text`, `transformers >= 5.18.0`) model occupies `15.46 GB` in BF16. Crucially, `6.999 GiB` of `embed_tokens` + Per-Layer Embeddings (`PLE`) remain unquantized under 4-bit NF4, yielding `9.071 GiB` static weights and `~12.2 GiB` estimated peak VRAM with 8192 KV cache (`torch.float16` required on Turing T4 `15.0 GiB`).
- **Decoder Context Mismatch (`CRITICAL LIMITATION`):** None of the 13 upstream `ExpressionDecoder` heads represent B-ALL (`jurkat` is T-ALL; `tahoe` is 102 solid tumor lines with `0` hematologic lines). Any future inference outputs using `jurkat` or `tahoe` must remain labeled out-of-context (`is_out_of_context_for_ball = True`).
- **Current Phase 12/13 Outcome:** **`OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE`** on CPU host (`Windows-11`, `0` CUDA GPUs, `transformers` omitted locally). **0 / 13** planned perturbations executed, `0` model weights downloaded locally, `0` genuine Stage 1 residuals, and all `78` prediction rows preserved strictly as `NaN` (`reports/phase12/phase12_predictions.csv`).

---

## 13. Independent Validation

Independent B-ALL evaluation (`reports/phase7/phase7_pseudoreplication_audit.csv`, `n=10` distinct cohort audits) confirmed:
- **Valid Pseudobulk / Sample-Level Cohorts (`8` usable cohorts + `GSE302493` AbSeq):** `GSE191007` (`n=3` BCP-ALL lines), `GSE225754` (`n=3` B-ALL lines), `GSE78234` (`n=3` B-ALL lines), `GSE34880` (`n=6` primary patients), `GSE212591` (`n=6` KMT2A-r lines), `GSE221273` (`n=12` matched B-ALL lines), `GSE302493_CD44_Sorted` (`n=3` paired PDX mice), `GSE302493_AbSeq` (`42,999` cells from `n=2` mice, flagged `LOW_BIOLOGICAL_N_PDX_SURFACEOME`), and single-line `GSE304223` (`NALM-6`, `n=3 vs 3` technical dishes).
- **Quarantined Cohorts:** `GSE176418` (`n=1` vs `1` dish; `excluded_from_validation_score = True`) and `GSE169152` (98.8% corrupted decimals; excluded).
- **CellGemma Prediction Validation:** Marked **`not_executed`** (`0` paired prediction-vs-experiment correlations or MAE/RMSE metrics computed; zero fabricated metrics).

---

## 14. Limitations

1. **Unexecuted Foundation-Model GPU Inference:** Live `google/cellgemma-e4b` weights (`15.46 GB`) were not executed on cloud hardware locally (`OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE`).
2. **Absence of B-ALL-Specific Decoder:** All available `cellgemma-e4b` decoders are out-of-context for B-ALL.
3. **Lack of Perturbed Surface-CD19 Measurements:** No public perturbation cohort verified here quantifies surface CD19 protein flow cytometry or AbSeq density before and after genetic/drug intervention (`0` wet-lab confirmations).
4. **Essentiality & Selectivity Barriers:** Functional RNA regulators verified experimentally in B-ALL (`ZNF143`, `NUDT21`, `SRSF3`) carry severe pan-essentiality and broad normal-tissue expression (`HPA`), limiting direct clinical translation.
5. **Pre-Training Overlap & Small Sample Sizes:** `CELLxGENE`, `LINCS`, `Tahoe-100M`, `SciPlex`, and `Perturb-seq` sets overlap CellGemma's training corpus and cannot serve as leakage-free benchmarks; several B-ALL RNA cohorts rely on small line/PDX counts (`n=3` to `n=12`).
6. **Research Only:** Outputs constitute computational hypothesis prioritization, never clinical or therapeutic recommendations.

---

## 15. Discussion

Taken together, Phases 0–13 demonstrate how disciplined multi-omic auditing overturns premature drug-repurposing claims while sharpening mechanistic hypotheses. Naive literature or L1000-connectivity scoring initially highlights broad epigenetic and splicing modulators, yet sample-level auditing across real B-ALL cohorts refutes every candidate claiming statistically significant CD19 RNA rescue (`0/82`), uncovers collateral B-lineage antigen suppression under `MI-2`, and confirms via single-cell AbSeq that RNA fluctuations only weakly mirror membrane CD19 density (`rho=0.125`). Meanwhile, strict safety-and-reversibility gating preserves **PAX5** (`0.6926`), **EBF1** (`0.6251`), **BTK** (`0.5788`), and **IKZF1** (`0.5043`) as top mechanistic focus nodes precisely in tumors lacking biallelic *PAX5*/*EBF1*/*CD19* deletions.

---

## 16. Future Work

1. **Free Cloud Execution of Pinned CellGemma Workflow (User Action on Free Colab T4 / Kaggle T4 x2):** Execute [notebooks/phase12_preflight.ipynb](../notebooks/phase12_preflight.ipynb) followed (if GPU passes) by [notebooks/phase12_cloud_execution.ipynb](../notebooks/phase12_cloud_execution.ipynb) to test Pilot A (`CRISPR_KD_ZNF143_jurkat`) and Pilot B (`DRUG_Panobinostat_tahoe`), preserving Stage 1 residual vs `mean_global` fallback classification and importing verified results back via Phase 12 bundle ingestion.
2. **Prospective Wet-Lab Validation (`docs/phase5_validation_protocol.md`):** Measure matched qRT-PCR, whole-cell immunoblot, quantitative flow cytometry (`SJ25C1` / `FMC63` surface MFI), viability, and antigen-low NALM6/REH CAR-T cytolysis—explicitly tracking `CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, and `CD276` simultaneously to detect collateral antigen escape.
3. **B-ALL Decoder Fine-Tuning (Long-Term):** Train or calibrate a dedicated B-ALL `ExpressionDecoder` head once larger harmonized B-ALL Perturb-seq / drug atlases become publicly available.

---

## 17. Conclusion

Phase 13 completes an auditable, zero-budget (`INR 0`), reproducible scientific synthesis across 285 verified ledger records, 29 cataloged public datasets plus 10 expanded B-ALL cohorts, 21 Six-Pillar candidate rankings, 82 compound audits, and 6 publication figures. By refusing to conflate RNA with surface epitopes, quarantining pseudoreplicated and corrupted matrices, documenting `MI-2` collateral antigen loss, and maintaining `OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE` and `NaN` integrity for unexecuted CellGemma runs, this framework provides a rigorous, peer-review-ready computational foundation prior to cloud GPU execution and wet-lab validation.

---

## 18. References

1. Witkowski MT et al. NUDT21 and ZNF143 transcriptional/APA control of CD19 in B-cell malignancy. *Nature Immunology* (2022), PMID: 36138187 (`GSE191007` / `GSE190844`).
2. Rabilloud T et al. Single-cell profiling identifies pre-existing CD19-negative subclones in B-ALL CAR-T relapse. *Nature Communications* (2021), PMID: 33558546 (`GSE153697`).
3. Singh N et al. Impaired death receptor signaling & ENSIGN/ELIANA CART19 response / Nalm6 CRISPR screen. *Cancer Discovery* (2020), PMID: 32001516 (`GSE153670`, `GSE130819`).
4. Heard A et al. Antigen glycosylation regulates efficacy of CAR T cells targeting CD19 (`SPPL3`). *Nature Communications* (2022), PMID: 35690611 (`PMC9188573`, `GSE130663`).
5. Nix MA et al. Surface proteomics reveals CD72 as a CAR-T target in refractory B-cell malignancies. *Cancer Discovery* (2021), PMC8338785 (`PXD016800`).
6. Nusinow DP et al. Quantitative Proteomics of the Cancer Cell Line Encyclopedia. *Cell* (2020), PMID: 31978347 (`CCLE_PROTEOMICS_2020`).
7. Broad Institute DepMap Consortium. DepMap 24Q4 Public (`DEPMAP_24Q4_PUBLIC`), Figshare Plus DOI: `10.25452/figshare.plus.27993248.v1`.
8. Uhlen M et al. Human Protein Atlas normal tissue & immune expression (`HPA_ANTIGEN_PANEL`), *Science* (2015) / HPA v24+.
9. Subramanian A et al. LINCS L1000 Connectivity Map (`GSE92742`, PMID: 29195078; `GSE70138`).
10. Srivatsan SR et al. SciPlex 3 massively multiplex chemical transcriptomics. *Science* (2020), PMID: 31806696 (`GSE139944`).
11. Nadig A et al. Genome-scale CRISPRi Perturb-seq differential expression statistics (`K562, Jurkat, HepG2, RPE1`), *Nature Genetics* (2025), DOI: `10.6084/m9.figshare.29498366.v1`.
12. Tahoe Therapeutics / Arc Institute. Tahoe-100M single-cell drug perturbation atlas (`tahoebio/Tahoe-100M`, `TAHOE_100M`).
13. Google DeepMind. CellGemma (`google/cellgemma-e4b`), Hugging Face model revision `6212145e0131d3744171739ea5232afc6aaa7c76`.
14. Independent B-ALL Validation Cohorts: `GSE212591` (PMID: 36380143), `GSE221273` (PMID: 37767562), `GSE78234` (PMID: 28690313), `GSE34880` (PMID: 22496163), `GSE225754` (PMID: 40268897), `GSE176418` (PMID: 35759797), `GSE302493` (Adult BCP-ALL PDX AbSeq), `GSE304223`, `GSE309375` (PMID: 42320984), `GSE255306`, `GSE283984` (PMID: 41679729).
