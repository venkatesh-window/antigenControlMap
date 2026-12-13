# A Six-Pillar Computational Framework for Investigating Antigen Regulation and Candidate Restoration Strategies in CAR-T-Resistant B-ALL

**Research Package & Manuscript Draft — Phase 6 Consolidation (Zero-Budget Public Data Edition)**

---

## 1. Abstract

**Background:** Relapse driven by CD19 antigen downregulation, alternative splicing, lineage drift, or impaired membrane trafficking remains a major obstacle following CD19-directed chimeric antigen receptor T-cell (CAR-T) therapy in B-cell precursor acute lymphoblastic leukemia (B-ALL). Although pharmacologic restoration of target antigen density has been hypothesized, transcriptomic screening alone frequently conflates intracellular mRNA fluctuations with functional CAR-accessible cell-surface protein and overlooks host T-cell or normal-tissue toxicities.

**Methods:** We developed the open-source, six-pillar **CellGemma Antigen Control Map** computational framework across public functional genomics (`DepMap 24Q4`, `GSE191007`, `GSE130819`), clinical/patient single-cell and bulk relapsed B-ALL cohorts (`GSE153670`, `GSE153697`, `GSE255306`, `GSE309375`, `GSE225754`, `GSE176418`), drug-perturbed ALL datasets (`GSE78234`, `GSE34880`, `GSE304223`, `GSE212591`, `GSE221273`), quantitative proteomics (`CCLE_PROTEOMICS_2020`, `PXD016800` B-cell N-glycoproteome), paired single-cell WTA + BD AbSeq BCP-ALL PDXs (`GSE302493`, 42,999 cells across Mouse 72 and Mouse 73), and Human Protein Atlas (`HPA`) 20-gene normal-tissue/immune selectivity profiles. We additionally built a hardware- and architecture-gated integration wrapper for `google/cellgemma-e4b` (`Gemma4ForCausalLM`, requiring `transformers >= 5.18.0`), audited all drug candidates against a strict 7-tier hierarchy, and ran multi-preset sensitivity analyses capped at `0.70` whenever paired post-perturbation surface CD19 protein restoration is absent.

**Results:** Across `220` DepMap lymphoid and `33` B-ALL cell lines (`OmicsAbsoluteCNGene.csv`), `CD19` showed `0` deep deletions (`CN < 0.5`) and `0` heterozygous losses (`CN < 1.5`), whereas focal deep deletions occurred in lineage regulators `PAX5` (`2` deep, `6` heterozygous), `EBF1` (`1` deep, `3` heterozygous), and `IKZF1` (`1` deep, `7` heterozygous). Across `42,999` single BCP-ALL PDX cells in `GSE302493`, BD AbSeq cell-surface `CD19:SJ25C1` (`98.5–99.0%` surface positive) and `CD22` (`43.3–45.8%` positive) exhibited weak single-cell correlation with matched mRNA (`mean rho = +0.125` for `CD19`; `+0.011` for `CD22`). Among `82` compound entries audited across `GSE78234` (`Panobinostat`: `CD19 LFC = -0.097`, `FDR = 0.890`), `GSE34880` (`Vorinostat`: `CD19 LFC = +0.291`, `FDR = 0.714`), `GSE212591` (`Decitabine`: `CD19 LFC = +0.219`, `FDR = 1.000`, despite strong `MS4A1/CD20` induction `LFC = +1.760`, `FDR = 0.0046`; `5-Azacytidine`: `CD19 LFC = +0.082`, `FDR = 0.976`), and `GSE221273` (`MALT1 MI-2`: `CD19 LFC = -0.026`, `FDR = 0.997`), zero compounds satisfied the statistically significant `Experimental CD19 RNA increase` threshold (`FDR < 0.05`) or possessed experimental surface CD19 restoration assays. In Six-Pillar consolidation, `PAX5` (`0.693`, Rank 1 across all 5 weight presets) and `EBF1` (`0.625`, Rank 2 across all 5 presets) emerged as the most selective lineage hypotheses, while CRISPR-supported `ZNF143` (`0.549`, Rank 3–7 across presets) and APA regulator `NUDT21` (`0.373`) accrued severe HPA multi-organ/T-NK expression and DepMap pan-essentiality penalties. Remote GPU execution of `google/cellgemma-e4b` (`0/13` perturbations executed on the local CPU host) and collaborating wet-lab testing remain future steps.

**Conclusions:** Our multi-modal evidence synthesis reveals that transcriptional and post-transcriptional regulators correlate only weakly with single-cell surface CD19/CD22 levels and that tested HDAC inhibitors, hypomethylating agents, and MALT1 inhibition fail to induce significant bulk `CD19` RNA restoration in public ALL cohorts—even where hypomethylation markedly induces `MS4A1` (`CD20`). Strict separation of RNA, total protein, and surface epitope evidence prevents over-optimistic prioritization of unproven small molecules and focuses prospective flow-cytometric CAR-T testing onto genetically intact, context-matched models.

---

## 2. Introduction

CD19-directed CAR-T immunotherapy induces high initial remission rates in relapsed or refractory B-ALL, yet `30–50%` of treated patients relapse, frequently via CD19 antigen downregulation, epitope masking, lineage switch, or post-translational trafficking defects (Rabilloud et al., 2021; Singh et al., 2020; Heard et al., 2022; Im et al., 2022). Prior functional genomics studies identified transcriptional (`PAX5`, `EBF1`, `IKZF1`, `ZNF143`), alternative polyadenylation (`NUDT21`), splicing (`SRSF3`), and Golgi-proteolytic/glycosylation (`SPPL3`) determinants of CD19 abundance (Witkowski et al., 2022; Heard et al., 2022; Domizi et al., 2025). However, translating regulator biology into small-molecule antigen-restoration hypotheses faces three persistent failure modes:

1. **Modalities Conflation:** Assuming bulk or single-cell RNA elevation translates into CAR-accessible surface CD19 density.
2. **Irreversible Genetics:** Screening small molecules against clones harboring biallelic `CD19` loss or focal regulator deletions (`PAX5`/`EBF1`/`IKZF1`).
3. **Host Toxicity & Secondary Escape Blindness:** Prioritizing pleiotropic essential factors (`NUDT21`, `SRSF3`, `ZNF143`) or single-antigen shifts that harm CAR-T effector viability or simultaneously depress `CD22` (`Domizi et al., 2025`).

Here we establish and audit the **CellGemma Antigen Control Map** across Phases 0–6 under strict INR 0 open-science reproducibility controls, incorporating public multi-omic cohorts and readiness tooling for Google DeepMind's non-conversational biological foundation model `google/cellgemma-e4b` without fabricating unsupported predictions.

---

## 3. Research Objectives

The framework tests whether multi-modal public functional genomics can rigorously answer: **Can computationally identified regulatory mechanisms or candidate compounds identify safe strategies that restore or preserve CD19 and alternative CAR-T target antigens in antigen-low B-ALL?** Specifically, Phase 6 aimed to:

1. Audit and verify genuine upstream `google/cellgemma-e4b` execution compatibility (`Gemma4ForCausalLM`, `transformers >= 5.18.0`, 4-bit NF4 VRAM feasibility, `controls_sample.json` scale alignment) and document decoder context mismatches (`jurkat` T-ALL / `tahoe` solid tumors vs B-ALL).
2. Expand independent human B-ALL validation across drug perturbations (`GSE212591`, `GSE78234`, `GSE34880`, `GSE221273`, `GSE304223`), acute CAR-T interaction (`GSE176418`), and paired single-cell RNA + AbSeq surface proteomics (`GSE302493`).
3. Audit every candidate drug under a transparent 7-tier hierarchy that refuses positive CD19 classification for non-significant results or off-target secondary antigen shifts.
4. Consolidate Six-Pillar scores with multi-preset sensitivity analysis and produce a laboratory-ready validation blueprint.

---

## 4. Materials and Methods

### 4.1 Zero-Budget Software & Provenance Architecture
All code runs open-source Python (`3.12.10`, Pandas, NumPy, SciPy, Scanpy/AnnData, Matplotlib, PyYAML, Streamlit). Raw downloads use streaming HTTP with SHA-256 verification and a `550 MB` per-file ceiling (`DownloadManager`). All random operations use `seed = 42`. Missing experimental measurements remain explicit `NaN`, never `0.0`.

### 4.2 Genetic Alteration & Copy-Number Streaming (DepMap 24Q4)
Rather than downloading the `1.33 GB` `OmicsCNGene.csv` file, we streamed `OmicsAbsoluteCNGene.csv` (`227.75 MB`, Figshare DOI `10.25452/figshare.plus.27993248.v1`) in chunks across `1,607` Cancer Cell Line Encyclopedia models (`220` Oncotree Lymphoid, `33` B-ALL subset), integrating `OmicsSomaticMutationsMatrixDamaging.csv` and `OmicsExpressionProteinCodingGenesTPMLogp1.csv` for 19 autosomal targets (`BTK` omitted as chrX/sex-chromosome exclusion and preserved `NA`).

### 4.3 Normal-Tissue & Immune Selectivity (HPA 20-Gene Panel)
Public Human Protein Atlas TSV archives (`rna_tissue_consensus.tsv.zip`, `rna_immune_cell.tsv.zip`, `normal_ihc_data.tsv.zip`) were indexed by canonical Ensembl ID for all `20` panel genes (`PAX5`, `EBF1`, `ZNF143`, `NUDT21`, `SRSF3`, `SPPL3`, `CD81`, `CD19`, `CD22`, `CD79A`, `CD72`, `MS4A1`, `CD276`, `BTK`, `SYK`, `EZH2`, `RHOA`, `CUL1`, `TCF3`, `IKZF1`), tracking non-lymphoid tissues `>= 10 nTPM`, B-cell vs T/NK-cell RNA nTPM, and IHC High/Med counts (`MISSING_IHC_DATA` flagged for missing IHC TSV entries).

---

## 5. Dataset Descriptions & Quality Rejection Audits

Across Phases 2–6, cohorts were strictly separated into training/discovery references (`GSE153670`, `GSE153697`, `GSE191007`, `GSE130819`, `GSE255306`, `GSE309375`, `GSE283984`, `DepMap 24Q4`, `CCLE_PROTEOMICS_2020`, `PXD016800`) and non-overlapping independent Phase 5–6 evaluation cohorts:

- **`GSE212591` (Included, n=54):** Bulk stranded mRNA-seq (`TMM` normalized counts converted via `log2(TMM+1)`) of 6 infant KMT2A-rearranged ALL cell lines (`PER490`, `PER703`, `PER784`, `PER785`, etc.) treated 72h with Control (`n=18`), 5-Azacytidine (`n=18`), or Decitabine (`n=18`) (`PMID: 36380143`).
- **`GSE78234` (Included, n=32):** Affymetrix GPL570 RMA microarray comparing Control vs Panobinostat (`5 nM`, 24h) across MLL-rearranged B-ALL (`SEM`, `KOPN8`, `REH`: `n=12 vs 12`) isolated separately from `Jurkat` T-ALL (`n=4 vs 4`) (`PMID: 28690313`).
- **`GSE34880` (Included, n=14):** Affymetrix GPL570 MAS5 (`log2(MAS5+1)`) Baseline vs Vorinostat (24h) across 6 primary pediatric pre-B ALL patient blasts + `REH` + `RS4;11` (excluding `MV4;11` AML comparator) (`PMID: 22496163`).
- **`GSE221273` (Included, n=24):** Bulk RNA-seq (`log2(CPM+1)`) across 12 human B-ALL lines (`BV173`, `HB11;19`, `HPB-NULL`, `KASUMI-2`, `KOPN8`, `NALM6`, `RCH-ACV`, `RS4;11`, `697`, `SMS-SB`, `TOM1`, `Z119`) comparing untreated vs pharmacologic MALT1 inhibitor `MI-2` (`PMID: 37767562`).
- **`GSE225754` (Included, n=12):** Bulk RNA-seq `shIKZF1` knockdown vs scramble control (72h) across `NALM6`, `REH`, and `SUP-B15` (`PMID: 40268897`).
- **`GSE176418` (Included with Single-Cell Caveat, n=728 cells):** SMART-seq2 `NALM-6` B-ALL cells after 24h co-culture with anti-CD19 CAR-T (`n=495`) vs control T-cells (`n=233`), library-normalized to `log2(CPM+1)` (`PMID: 35759797`).
- **`GSE302493` (Included, Paired Surfaceome, 42,999 cells):** Adult BCP-ALL PDX `PDLTC-CR` (`GSM9104967` Mouse 72, `n=21,706` cells; `GSM9104969` Mouse 73, `n=21,293` cells) BD Rhapsody WTA + AbSeq profiling intracellular RNA paired with cell-surface epitopes (`CD19:SJ25C1|AHS0030`, `CD22|AHS0195`, `CD81|AHS0021`).
- **`GSE304223` (Included, n=6):** NALM-6 `1 uM` Albendazole vs DMSO (`log2(CPM+1)`).
- **`GSE169152` (Audited & REJECTED):** `GSE169152_fpkm_genename.txt.gz` (`NALM6`/`SEM` 10 uM Ibrutinib + Asparaginase) was programmatically audited and rejected (`11,853/12,000 = 98.8%` values corrupted with unrecoverable European thousands-dot decimal strings such as `681.963.223.297.151`, causing irreversible `10x` magnitude ambiguities across replicates).
- **`GSE229617` (Excluded by Resource Guardrail):** `722.0 MB` `RAW.tar` exceeds the `550 MB` zero-budget single-file download ceiling.

---

## 6. CellGemma Methodology & Architecture Verification

Upstream inspection of Hugging Face `google/cellgemma-e4b` (pinned revision `6212145e0131d3744171739ea5232afc6aaa7c76`, Apache-2.0) established four strict technical requirements:
1. **Architecture:** Uses `Gemma4ForCausalLM` (`model_type = "gemma4_text"`, `hidden_size = 2560`, `42` layers, `vocab_size = 282,240`, `transformers >= 5.18.0` required; `15.46 GB` BF16 weights across 3 shards).
2. **Decoder Coverage & B-ALL Gap:** All `13` upstream `ExpressionDecoder` modules (`dong, emeraldbay, hepg2, jurkat, k562, l1000, norman, parse, rpe1, sciplex, tahoe, tisch, vcc`) were audited live; **zero B-ALL or BCP-ALL decoders exist** (`b_all_decoder_exists = False`). Closest non-B-ALL surrogates—`jurkat` (T-ALL CRISPRi, `18,238` genes) and `tahoe` (solid-tumor small-molecule scRNA, `19,720` genes)—are strictly tagged as out-of-context for B-ALL.
3. **Preprocessing Alignment:** Upstream decoders consume library-normalized `log1p` vectors (`controls_sample.json`). We implemented `convert_log2_baseline_to_log1p()` to align B-ALL baseline control profiles (`GSE191007 sgROSA` median) to total-10k `log1p` prior to `Source:` ranking (`top_k = 1000`).
4. **Hardware Feasibility Gate:** Because free 15 GB T4 GPUs cannot fit full BF16 weights plus 8,192-token KV cache (`~21.5 GB`), cloud notebooks (`phase6_colab.ipynb`, `phase6_kaggle.ipynb`) require `4-bit NF4` quantization (`~9.8 GB` footprint) + `transformers >= 5.18.0`. On this local CPU workstation (`CUDA = False`, `15.64 GB` RAM, `transformers = None`), automatic weight downloads were blocked cleanly (`skipped_hardware`, `0 / 13` executed, `cellgemma_inference_executed = False`).

---

## 7. Six-Pillar Framework & Drug Prioritisation Methodology

Candidates were evaluated across six pillars with explicit missing-data handling and a `<= 0.70` composite score ceiling whenever post-perturbation surface CD19 protein restoration is unproven (`config/scoring_config.yaml`): (1) Mechanism Layer & DepMap Absolute CN (`0.15`), (2) Regulator Perturbation & Essentiality (`0.25`), (3) Stratified Level 1/2/3 Protein Validation (`0.15`), (4) 20-Gene HPA Selectivity & Chronos Safety (`0.20`), (5) Secondary Antigen Escape across `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD276` (`0.10`), and (6) Independent Cohort Anti-Leakage Validation (`0.15`). Sensitivity analysis evaluated ranking stability across all 5 weight presets (`primary`, `equal_weights`, `experimental_perturbation_heavy`, `safety_and_selectivity_conservative`, `surface_protein_strict`).

Drug candidates (`82` total entries, fixing Phase 5's `"nan"` SMILES serialization bug so unmapped compounds accurately carry `smiles_valid = False`) were audited against an explicit 7-tier evidence hierarchy: Tier 1 (`Direct experimental CD19 surface restoration`), Tier 2 (`Direct experimental total-protein restoration`), Tier 3 (`Experimental CD19 RNA increase`, requiring `CD19 LFC > 0.25` and `BH FDR < 0.05` on `CD19` itself), Tier 4 (`Computational perturbation prediction`), Tier 5 (`Mechanistic hypothesis`), Tier 6 (`Unsupported target association`), and Tier 7 (`Disqualified safety concern`).

---

## 8. Results

### 8.1 Copy-Number & Genetic Integrity (DepMap 24Q4)
Across `220` lymphoid and `33` B-ALL models (`reports/phase5/phase5_copy_number_summary.csv`), `CD19` showed `0` deep deletions, `0` heterozygous losses, and `1` damaging lymphoid mutation, supporting non-deletional suppression in most diploid models (`CN vs RNA rho = -0.334`). Conversely, `PAX5` (`2` deep deletions, `6` het losses), `EBF1` (`1` deep deletion, `3` het losses, `3` mutations), and `IKZF1` (`1` deep deletion, `7` het losses, `4` mutations) exhibited recurrent focal loss across B-ALL lines (e.g., `TOM-1`, `Z-119`, `Z-181`).

### 8.2 Paired Single-Cell RNA vs. BD AbSeq Surface Epitope Concordance (`GSE302493`)
Across two biological PDX replicates of adult BCP-ALL `PDLTC-CR` (`GSM9104967` `n=21,706` cells; `GSM9104969` `n=21,293` cells; `reports/phase6/phase6_abseq_surface_concordance.csv`), **surface `CD19:SJ25C1` protein was near-ubiquitous (`98.5%` in M72, `99.0%` in M73)** even though `CD19` mRNA was captured in only `22.1%` / `16.3%` of single cells, yielding weak single-cell Spearman correlation (`rho = +0.134` in M72; `rho = +0.116` in M73; `mean = +0.125`). Surface `CD22` (`43.3%` / `45.8%` positive) showed near-zero single-cell mRNA correlation (`rho = +0.009`, `p = 0.162` in M72; `rho = +0.013`, `p = 0.057` in M73). Surface `CD81` was detected on `100%` of cells (`rho = +0.187` / `+0.165`). Direct regulator RNAs (`IKZF1 rho = +0.103 / +0.085`, `PAX5 rho = +0.074 / +0.066`, `EBF1 rho = +0.071 / +0.046`, `ZNF143 rho = +0.037 / +0.026`, `SPPL3 rho = +0.036 / +0.032`) explained only minor fractions of single-cell surface `CD19` variance.

### 8.3 Independent B-ALL Pharmacologic & Escape RNA Perturbations
Across `GSE212591`, `GSE78234`, `GSE34880`, `GSE221273`, `GSE304223`, `GSE225754`, and `GSE176418` (`reports/phase6/phase6_ball_expanded_contrasts.csv`, `phase6_secondary_tradeoffs.csv`):
- **Hypomethylating Agents (`GSE212591`, `n=54`):** Neither `Decitabine` (`CD19 LFC = +0.219`, `FDR = 1.000`) nor `5-Azacytidine` (`CD19 LFC = +0.082`, `FDR = 0.976`) significantly altered `CD19` RNA; however, **`Decitabine` significantly increased `MS4A1` (`CD20`) RNA (`LFC = +1.760`, `BH FDR = 0.0046`)** with concurrent `CD276` shift (`+1.302`, `FDR = 0.121`, n.s.).
- **HDAC Inhibitors (`GSE78234`, `GSE34880`):** `Panobinostat` (5 nM, `n=24` B-ALL excluding Jurkat) showed `CD19 LFC = -0.097` (`FDR = 0.890`, significant decrease only in `CD276` `-0.139`, `FDR = 0.0143`); `Vorinostat` showed `CD19 LFC = +0.291` (`FDR = 0.714`, n.s.) with divergent negative point shifts in `CD22` (`-0.428`) and `CD276` (`-0.659`, all n.s.).
- **MALT1 Inhibition (`GSE221273`, `MI-2` across 12 B-ALL lines):** No antigen increased (`CD19 LFC = -0.026`, `FDR = 0.997`; `CD22 -0.245`, `CD72 -0.507`).
- **Acute Anti-CD19 CAR-T Stress (`GSE176418`, `NALM-6` scRNA):** Revealed a statistically significant divergent RNA trade-off where **`CD22` decreased (`LFC = -0.608`, `FDR = 0.0145`)** while `CD19` (`+0.366`, `FDR = 0.0145`) and `MS4A1` (`+1.115`, `FDR = 2.34e-7`) rose acutely at 24h (`DIVERGENT_CD19_UP_SEC_DOWN`), alongside elevated `IKZF1` (`+1.14`) and `CUL1` (`+0.79`).

### 8.4 Drug Audit & Six-Pillar Sensitivity Consolidation
Under the strict 7-tier audit (`reports/phase6/phase6_drug_evidence_audit.csv`), **`0 / 82` compounds** reached Tiers 1–3. `Panobinostat` was downgraded to Tier 5 (`Mechanistic hypothesis`, `0.258`) due to non-significant/negative `GSE78234` `CD19` RNA; `Decitabine` (`0.333`), `5-Azacytidine` (`0.333`), and `TIRABRUTINIB` (`0.418`, BTK target untested due to `GSE169152` exclusion) also remained Tier 5 hypotheses. Across the `21` consolidated regulator candidates (`phase6_six_pillar_comparison.csv`), `PAX5` (`0.693`, Rank `1–1`) and `EBF1` (`0.625`, Rank `2–2`) remained Rank 1–2 across all 5 weight presets, `BTK` ranked `3–4` (`0.579`), while `ZNF143` (`0.549`) swung from Rank `3` to `7` under conservative safety weighting (`P4 = 0.25`, `30` non-lymphoid IHC high/med tissues) and `NUDT21`/`SRSF3` suffered severe `0.00` safety scores (`46` tissues `>= 10 nTPM`, pan-essential Chronos `-1.81` / `-2.64`). `SPPL3` (`0.411`, Rank `13`) remains distinct as an RNA-blind post-translational candidate.

---

## 9. Independent Validation & Prediction Comparison Status

Cross-context benchmarking (`reports/phase6/phase6_prediction_validation.csv`) currently marks all 5 planned benchmarks (`Panobinostat` vs `GSE78234`, `Decitabine` & `5-Azacytidine` vs `GSE212591`, `ZNF143` & `NUDT21` KDs vs `GSE191007`) as `not_executed` (`Spearman r`, `Pearson r`, `MAE`, `RMSE` = `NaN`) pending user cloud GPU execution of [notebooks/phase6_colab.ipynb](notebooks/phase6_colab.ipynb). Zero mocked or out-of-context numbers were substituted into scientific outputs.

---

## 10. Discussion, Limitations, and Future Experimental Validation

1. **No Computational Proof of Surface CD19 Restoration:** High transcriptional correlations (`PAX5`/`CD19` bulk DepMap `r = +0.814`) stand in sharp contrast to single-cell surface epitope reality (`GSE302493` AbSeq `CD19:SJ25C1` vs `CD19` RNA `rho = +0.125`, `CD22` `rho = +0.011`). Epigenetic and BCR pathway drugs that failed to raise bulk `CD19` RNA (`Panobinostat`, `Decitabine`, `5-Azacytidine`, `MI-2`) underscore the futility of assuming class-level chromatin agents restore CD19; notably, `Decitabine` selectively induced `MS4A1/CD20` (`+1.760`), motivating multi-target (`CD19`/`CD20`/`CD22`) strategies over single-antigen rescue alone.
2. **Primary Scientific Limitations:** (a) No B-ALL CellGemma decoder exists upstream and local GPU hardware was absent (`0/13` inference executed); (b) none of the 8 processed GEO B-ALL perturbation cohorts measured paired post-treatment surface CD19 flow/AbSeq protein; (c) `GSE169152` FPKM data contained unrecoverable European decimal corruption (`98.8%`); (d) DepMap autosomal `OmicsAbsoluteCNGene.csv` omitted chrX `BTK`; (e) all safety scores reflect computational normal-tissue screens, not clinical toxicology; and (f) **zero wet-lab experiments were performed**.
3. **Future Validation Readiness:** Collaborating leukemia laboratories can directly execute the controlled multi-assay blueprint in [docs/phase6_supplementary_methods.md](docs/phase6_supplementary_methods.md) (`NALM-6`/`REH`/`697`/`SUP-B15` + `CD19-/-` KO controls, Quantibrite PE surface `ABC` calibration, live/dead `>=70%` viability gating, FSC-A normalization, drug washout before FMC63 CAR-T co-culture).

---

## 11. Conclusion

Under strict zero-budget scientific guardrails, Phase 6 integrates public genomics, proteomics, single-cell BD AbSeq surfaceome, and drug-perturbation evidence to separate grounded hypotheses (`PAX5`, `EBF1`, post-translational `SPPL3`) from toxic essential genes (`SRSF3`, `NUDT21`, high-footprint `ZNF143`) and non-significant `CD19` bulk RNA drug responses (`Panobinostat`, `Decitabine`, `5-Azacytidine`, `Vorinostat`, `MI-2`). Genuine clinical-grade surface-antigen restoration claims will require paired flow-cytometric CAR-epitope assays and functional CAR-T co-cultures in genetically verified B-ALL models.

---

## 12. References

See [docs/phase6_references.md](docs/phase6_references.md) for all E-utilities-verified PMIDs, DOIs, and public repository accessions.
