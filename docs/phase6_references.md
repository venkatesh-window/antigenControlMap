# Phase 6 Verified Literature & Public Data References

All bibliographic identifiers below (`PMID`, `DOI`, GEO/DepMap/HPA/Hugging Face/PRIDE accessions) were programmatically verified via NCBI E-utilities (`pubmed` / `gds`), Figshare, HPA, PRIDE Archive, and Hugging Face Hub APIs during Phases 1–6. Citations matching generic unrelated keyword fallback queries were excluded.

## 1. Core Foundation Model & Perturbation Benchmarks

1. **Google DeepMind (2026).** *CellGemma (`google/cellgemma-e4b`)* — Gemma 4 E4B biological foundation model, `ExpressionDecoder` architecture, and benchmark documentation. Pinned Hub revision audited: `6212145e0131d3744171739ea5232afc6aaa7c76`. License: Apache-2.0. URL: https://huggingface.co/google/cellgemma-e4b
2. **Replogle JM, Saunders RA, Pogson AN, Hussmann JA, Lenail A, Guna A, *et al.* (2022).** Mapping information-rich genotype-phenotype landscapes with genome-scale Perturb-seq. *Cell*. PMID: `35688146` | DOI: `10.1016/j.cell.2022.05.013`
3. **Norman TM, Horlbeck MA, Replogle JM, Ge AY, Xu A, Jost M, *et al.* (2019).** Exploring genetic interaction manifolds constructed from rich single-cell phenotypes. *Science*. PMID: `31395745` | DOI: `10.1126/science.aax4438`
4. **Srivatsan SR, McFaline-Figueroa JL, Ramani V, Saunders L, Cao J, Packer J, *et al.* (2020).** Massively multiplex chemical transcriptomics at single-cell resolution (SciPlex 3). *Science* (GEO `GSE139944`). PMID: `31806696` | DOI: `10.1126/science.aax6234`
5. **Tsherniak A / Broad Institute Cancer Dependency Map (DepMap 24Q4 Public).** Gene expression, `OmicsAbsoluteCNGene.csv` (227.75 MB), somatic damaging/hotspot mutations, and Chronos CRISPR dependency release. Figshare DOI: `10.25452/figshare.plus.27993248.v1` | URL: https://depmap.org/portal/
6. **Uhlen M / Human Protein Atlas (HPA v24+).** Normal-tissue consensus RNA, blood/immune-cell RNA, and immunohistochemistry (`normal_ihc_data.tsv.zip`). URL: https://www.proteinatlas.org/

## 2. B-ALL CAR-T Resistance, CD19 Antigen Escape & Regulator Genetics

7. **Rabilloud T, Potier D, Pankaew S, Nozais M, Loosveld M, Payet-Bornet D (2021).** Single-cell profiling identifies pre-existing CD19-negative subclones in a B-ALL patient with CD19-negative relapse after CAR-T therapy. *Nature Communications* (`GSE153697`). PMID: `33558546` | DOI: `10.1038/s41467-021-21168-6`
8. **Singh N, Lee YG, Shestova O, Ravikumar P, Hayer KE, Hong SJ, *et al.* (2020).** Impaired Death Receptor Signaling in Leukemia Causes Antigen-Independent Resistance by Inducing CAR T-cell Dysfunction. *Cancer Discovery* (`GSE130819` / `GSE153670`). PMID: `32001516` | DOI: `10.1158/2159-8290.CD-19-0813`
9. **Heard A, Landmann JH, Hansen AR, Papadopolou A, Hsu YS, Selli ME, *et al.* (2022).** Antigen glycosylation regulates efficacy of CAR T cells targeting CD19 (*SPPL3* CRISPR screen / glycosylation control). *Nature Communications* (`GSE153670` / `GSE130819`). PMID: `35690611` | DOI: `10.1038/s41467-022-31035-7`
10. **Witkowski MT, Lee S, Wang E, Lee AK, Talbot A, Ma C, *et al.* (2022).** *NUDT21* limits *CD19* levels through alternative mRNA polyadenylation in B cell acute lymphoblastic leukemia (*NUDT21* and *ZNF143* perturbation RNA-seq). *Nature Immunology* (`GSE191007` / `GSE190844`). PMID: `36138187` | DOI: `10.1038/s41590-022-01314-y`
11. **Im NG, Guillaumet-Adkins A, Wal M, Rogers AJ, Frede J, Havig CC, *et al.* (2022).** Regulatory Programs of B-cell Activation and Germinal Center Reaction Allow B-ALL Escape from CD19 CAR T-cell Therapy (`NALM-6` anti-CD19 CAR-T co-culture scRNA-seq). *Cancer Immunology Research* (`GSE176418`). PMID: `35759797` | DOI: `10.1158/2326-6066.CIR-21-0626`
12. **Domizi P, Sarno J, Jager A, Merchant M, Pacheco KZB, Yamada-Hunter SA, *et al.* (2025).** IKAROS levels are associated with antigen escape in CD19- and CD22-targeted therapies for B-cell malignancies (`shIKZF1` in NALM6, REH, SUP-B15). *Nature Communications* (`GSE225754`). PMID: `40268897` | DOI: `10.1038/s41467-025-58868-2`
13. **Diorio C, Shraim R, Thadi A, Frank-Kamenetskii A, Uppuluri L, Klinghoffer H, *et al.* (2026).** Differential cytokine architecture in patients treated with CART19 versus CART22. *Journal for ImmunoTherapy of Cancer* (`GSE309375`). PMID: `42320984` | DOI: `10.1136/jitc-2026-015126`

## 3. B-ALL Pharmacologic Perturbation & Paired Surface Proteomics Cohorts

14. **Cheung LC, Aya-Bonilla C, Cruickshank MN, Chiu SK, Kuek V, Anderson D, *et al.* (2023).** Preclinical efficacy of azacitidine and venetoclax for infant *KMT2A*-rearranged acute lymphoblastic leukemia reveals a new therapeutic strategy (`5-Azacytidine` and `Decitabine` transcriptomics across 6 ALL cell lines). *Leukemia* (`GSE212591`). PMID: `36380143` | DOI: `10.1038/s41375-022-01746-3`
15. **Garrido Castro P, van Roon EHJ, Pinhanços SS, Trentin L, Schneider P, Kerstjens M, *et al.* (2018).** The HDAC inhibitor panobinostat (LBH589) exerts *in vivo* anti-leukaemic activity against *MLL*-rearranged acute lymphoblastic leukaemia (`SEM`, `KOPN8`, `REH`, `Jurkat`). *Leukemia* (`GSE78234`). PMID: `28690313` | DOI: `10.1038/leu.2017.216`
16. **Bhatla T, Wang J, Morrison DJ, Raetz EA, Burke MJ, Brown P, *et al.* (2012).** Epigenetic reprogramming reverses the relapse-specific gene expression signature and restores chemosensitivity in childhood B-lymphoblastic leukemia (`Vorinostat`). *Blood* (`GSE34880`). PMID: `22496163` | DOI: `10.1182/blood-2012-01-401687`
17. **Safa FM, Rasmussen T, Fontan L, Xia M, Melnick A, Wiestner A, *et al.* (2024).** Profiling the activity of the para-caspase MALT1 in B-cell acute lymphoblastic leukemia (`MI-2` across 12 human B-ALL lines). *Haematologica* (`GSE221273`). PMID: `37767562` | DOI: `10.3324/haematol.2023.283178`
18. **Meinhardt NJ, Veltri AJ, Gurski CJ, Valenti SM, Dittel BN (2026).** A method to unravel complexity in human peripheral blood B-cell subsets through multiomic CITE-seq analyses (`GSE283984`). *ImmunoHorizons*. PMID: `41679729` | DOI: `10.1093/immhor/vlaf088`
19. **NCBI GEO / PRIDE / Figshare Direct Dataset Accessions without Linked PMID in E-utilities Summary:**
    - `GSE302493` (Jolly A, Geßner A *et al.*, University Hospital Frankfurt, Adult BCP-ALL `PDLTC-CR`/`PDLTC-BV` paired scRNA + BD Rhapsody AbSeq surface `CD19:SJ25C1`, `CD22`, `CD81`).
    - `GSE169152` (Butler M, van der Meer LT, van Leeuwen FN, Princess Máxima Center — **audited and rejected from quantitative statistical scoring due to malformed European locale multiple-dot decimals in supplementary FPKM matrix**).
    - `GSE255306` (CD19/CD22 immunotherapy-resistant B-ALL vs parental bulk RNA-seq).
    - `GSE304223` (NALM-6 1 µM Albendazole vs DMSO bulk RNA-seq).
    - `PXD016800` (PRIDE Archive: N-glycosite cell-surfaceomics across human B-ALL and lymphoma lines).
    - `FIGSHARE_29498366` / `CCLE_PROTEOMICS_2020` (Nusinow DP *et al.*, quantitative CCLE TMT total-cell-lysate proteomics).
