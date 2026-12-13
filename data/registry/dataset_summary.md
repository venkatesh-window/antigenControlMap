# Verified Dataset Registry Summary

- **Total Verified/Cataloged Datasets:** 29
- **Verification Status Breakdown:** VERIFIED=29, PARTIALLY_VERIFIED=0, UNVERIFIED=0
- **Overall Suitability Breakdown:** HIGH=11, MEDIUM=14, LOW=2, UNSUITABLE=2

## Datasets by Original Source

| Source | Count |
| --- | ---: |
| CELLxGENE | 2 |
| DepMap | 2 |
| Figshare | 1 |
| Human Protein Atlas | 1 |
| LINCS | 2 |
| NCBI GEO | 15 |
| PRIDE | 3 |
| Published Literature | 1 |
| TISCH2 | 1 |
| Tahoe-100M | 1 |

## Explicit Measurement Distinction Breakdown

> RNA expression, total protein, surface protein, genetic alterations, drug-induced expression, and CRISPR perturbations are tracked separately and are not interchangeable.

| Measurement Category | Dataset Count |
| --- | ---: |
| CD19 RNA expression (single-cell) | 7 |
| CD19 RNA expression (bulk) | 9 |
| Total CD19 protein | 3 |
| Surface CD19 protein | 2 |
| CD19 genetic alterations | 1 |
| Drug-induced gene-expression changes | 4 |
| CRISPR perturbation evidence | 9 |
| Other antigen RNA expression | 14 |
| Total non-CD19 protein | 4 |
| Surface non-CD19 protein | 2 |
| Healthy tissue RNA and protein expression | 1 |
| Cytokine / clinical tumor context | 6 |
| Curated regulator-to-drug literature evidence | 1 |

## Pillar Suitability Overview

| Research Pillar | HIGH Count | MEDIUM Count | Best Candidates |
| --- | ---: | ---: | --- |
| Pillar 1: Mechanism Classification | 9 | 6 | DEPMAP_24Q4_PUBLIC, GSE153670, GSE153697, GSE190844, GSE191007 |
| Pillar 2: Regulator Discovery | 6 | 11 | DEPMAP_24Q4_PUBLIC, GSE130819, GSE190844, GSE191007, GSE139944 |
| Pillar 3: Protein Evidence | 4 | 3 | CCLE_PROTEOMICS_2020, PXD016800, GSE283984, PMC9188573 |
| Pillar 4: Drug Risk Assessment | 1 | 3 | HPA_ANTIGEN_PANEL |
| Pillar 5: Secondary Antigen Escape | 6 | 9 | DEPMAP_24Q4_PUBLIC, HPA_ANTIGEN_PANEL, GSE255306, GSE309375, PXD016800 |
| Pillar 6: Independent Validation | 8 | 12 | GSE130819, GSE153670, GSE153697, GSE190844, GSE191007 |

## Dataset Catalog Overview

| Accession | Source | Overall | Verification | Measurement Types | Cancer / Model Context |
| --- | --- | --- | --- | --- | --- |
| [CCLE_PROTEOMICS_2020](https://pubmed.ncbi.nlm.nih.gov/31978347/) | DepMap | HIGH | VERIFIED | Total CD19 protein, Total non-CD19 protein | Pan-cancer CCLE cell lines (including hematologic/lymphoid lines) |
| [DEPMAP_24Q4_PUBLIC](https://plus.figshare.com/articles/dataset/DepMap_24Q4_Public/27993248) | DepMap | HIGH | VERIFIED | CD19 RNA expression (bulk), CD19 genetic alterations (+2 more) | Pan-cancer human cell lines including B-ALL and B-cell lymphoma lineages |
| [HPA_ANTIGEN_PANEL](https://www.proteinatlas.org/ENSG00000177455-CD19) | Human Protein Atlas | HIGH | VERIFIED | Healthy tissue RNA and protein expression, Total CD19 protein (+1 more) | Healthy human normal tissues and immune blood subsets (selectivity safety reference) |
| [GSE130819](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130819) | NCBI GEO | HIGH | VERIFIED | CRISPR perturbation evidence | B-cell acute lymphoblastic leukemia (B-ALL) |
| [GSE153670](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153670) | NCBI GEO | HIGH | VERIFIED | CD19 RNA expression (bulk), Other antigen RNA expression (+1 more) | B-cell acute lymphoblastic leukemia (B-ALL) |
| [GSE153697](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153697) | NCBI GEO | HIGH | VERIFIED | CD19 RNA expression (single-cell), Other antigen RNA expression (+1 more) | B-cell acute lymphoblastic leukemia (B-ALL) |
| [GSE190844](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190844) | NCBI GEO | HIGH | VERIFIED | CD19 RNA expression (bulk), CRISPR perturbation evidence | B-cell acute lymphoblastic leukemia (BCP-ALL) and mature B-cell malignancies |
| [GSE191007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191007) | NCBI GEO | HIGH | VERIFIED | CD19 RNA expression (bulk), CRISPR perturbation evidence (+1 more) | B-cell progenitor acute lymphoblastic leukemia (BCP-ALL), CLL, and B-cell lymphoma |
| [GSE255306](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE255306) | NCBI GEO | HIGH | VERIFIED | CD19 RNA expression (bulk), Other antigen RNA expression | B-cell acute lymphoblastic leukemia (B-ALL) |
| [GSE309375](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309375) | NCBI GEO | HIGH | VERIFIED | CD19 RNA expression (single-cell), CD19 RNA expression (bulk) (+2 more) | B-cell acute lymphoblastic leukemia (B-ALL) |
| [PXD016800](https://www.ebi.ac.uk/pride/archive/projects/PXD016800) | PRIDE | HIGH | VERIFIED | Surface CD19 protein, Surface non-CD19 protein | KMT2A/MLL1-rearranged B-ALL and refractory B-cell malignancies |
| [CXG_10EC9198](https://cellxgene.cziscience.com/collections/10ec9198-584e-4a7e-8a24-4a332915a4ef) | CELLxGENE | MEDIUM | VERIFIED | CD19 RNA expression (single-cell), Other antigen RNA expression | KMT2A-rearranged B-cell acute lymphoblastic leukemia (B-ALL) |
| [CXG_26B5B4F6](https://cellxgene.cziscience.com/collections/26b5b4f6-828c-4791-b4a3-abb19e3b1952) | CELLxGENE | MEDIUM | VERIFIED | CD19 RNA expression (single-cell), Cytokine / clinical tumor context | B-cell non-Hodgkin lymphoma (plus healthy donor bone marrow) |
| [FIGSHARE_29498366](https://figshare.com/articles/dataset/Differential_Expression_Summary_Statistics_for_Perturb-Seq_datasets_analyzed_in_Nadig_et_al_2025_Nature_Genetics_/29498366) | Figshare | MEDIUM | VERIFIED | CRISPR perturbation evidence, Other antigen RNA expression | CML (K562), T-ALL (Jurkat), Hepatocellular (HepG2), Retinal epithelial (RPE1) |
| [GSE70138](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138) | LINCS | MEDIUM | VERIFIED | Drug-induced gene-expression changes, CD19 RNA expression (bulk) | Broad human cancer cell-line panel |
| [GSE92742](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742) | LINCS | MEDIUM | VERIFIED | Drug-induced gene-expression changes, CD19 RNA expression (bulk) | Broad human cancer and primary cell-line panel |
| [GSE133344](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344) | NCBI GEO | MEDIUM | VERIFIED | CRISPR perturbation evidence, Other antigen RNA expression | Chronic myelogenous leukemia (K562) |
| [GSE139944](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139944) | NCBI GEO | MEDIUM | VERIFIED | Drug-induced gene-expression changes, Other antigen RNA expression | Lung adenocarcinoma (A549), CML (K562), breast cancer (MCF7) |
| [GSE202083](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202083) | NCBI GEO | MEDIUM | VERIFIED | CRISPR perturbation evidence, Other antigen RNA expression | B-cell acute lymphoblastic leukemia (B-ALL) |
| [GSE283984](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283984) | NCBI GEO | MEDIUM | VERIFIED | CD19 RNA expression (single-cell), Surface CD19 protein (+1 more) | Non-malignant healthy donor human peripheral blood B cells |
| [GSE342250](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE342250) | NCBI GEO | MEDIUM | VERIFIED | CD19 RNA expression (single-cell), CRISPR perturbation evidence | Large B-cell lymphoma (murine A20 immunocompetent model) |
| [PXD078136](https://www.ebi.ac.uk/pride/archive/projects/PXD078136) | PRIDE | MEDIUM | VERIFIED | Total CD19 protein, Total non-CD19 protein | Acute lymphoblastic leukemia (ALL) |
| [PMC9188573](https://pmc.ncbi.nlm.nih.gov/articles/PMC9188573/) | Published Literature | MEDIUM | VERIFIED | Curated regulator-to-drug literature evidence, CRISPR perturbation evidence | B-cell acute lymphoblastic leukemia / B-cell malignancies |
| [TAHOE_100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M) | Tahoe-100M | MEDIUM | VERIFIED | Drug-induced gene-expression changes, Other antigen RNA expression | Pan-cancer solid tumor cell lines (102 lines across 15 solid organ groups; 0 B-ALL lines) |
| [TISCH2_PORTAL](http://tisch.comp-genomics.org/) | TISCH2 | MEDIUM | VERIFIED | CD19 RNA expression (single-cell), Other antigen RNA expression (+1 more) | Pan-cancer patient tumor microenvironment cohorts (includes ALL/AML/NHL cohorts) |
| [GSE201831](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201831) | NCBI GEO | LOW | VERIFIED | Other antigen RNA expression | B-ALL co-culture (sequenced cells are healthy human pan-T cells, NOT B-ALL blasts) |
| [GSE344578](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE344578) | NCBI GEO | LOW | VERIFIED | CD19 RNA expression (bulk) | Non-oncology (Multiple Sclerosis autoimmune peripheral CD19+ B cells) |
| [GSE298663](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298663) | NCBI GEO | UNSUITABLE | VERIFIED | Cytokine / clinical tumor context | B-ALL patient T-cell apheresis products (no tumor cells profiled) |
| [PXD069989](https://www.ebi.ac.uk/pride/archive/projects/PXD069989) | PRIDE | UNSUITABLE | VERIFIED | Total non-CD19 protein | Early T-cell precursor acute lymphoblastic leukemia (ETP-ALL, T-cell lineage) |
