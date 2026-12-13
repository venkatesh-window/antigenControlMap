# Dataset Discovery and Verification Methodology

## 1. Zero-Budget & Open-Access Principle

All dataset discovery and verification procedures operate at **INR 0** cost using publicly accessible repositories, open APIs, and standard open-source Python packages (`requests`, `pandas`, `GEOparse`, `xml.etree.ElementTree`, `pydantic`). No paid APIs, commercial data portals, or proprietary credentials are used.

## 2. Investigated Public Resources

1. **NCBI Gene Expression Omnibus (GEO)** (`https://www.ncbi.nlm.nih.gov/geo/`): Queried via official NCBI E-utilities (`esearch.fcgi`, `esummary.fcgi`, XML parsed via `xml.etree.ElementTree`) and series metadata retrieved via GEO SOFT quick endpoints (`acc.cgi`) / `GEOparse`.
2. **DepMap Portal & Public Releases** (`https://depmap.org/portal/` & Figshare releases): Evaluated for cell-line gene expression, *CD19*/*CD22*/*MS4A1*/*CD79A* copy number and somatic mutation status (reversibility filtering), CRISPR dependency, PRISM drug sensitivity, and CCLE quantitative proteomics. Automated scraping of `depmap.org/portal/api/*` encounters a browser verification gate and is never bypassed; official public Figshare release archives and documented browser exports are used instead.
3. **LINCS / Connectivity Map** (`https://lincsproject.org/`, GEO `GSE92742` & `GSE70138`): Verified for bulk L1000 drug-induced transcriptomic profiles.
4. **Human Protein Atlas (HPA)** (`https://www.proteinatlas.org/`): Queried via official per-gene JSON API (`ENSG*.json`) for healthy tissue RNA specificity, IHC reliability, and subcellular localization of `CD19`, `CD22`, `MS4A1`, `CD79A`, and `CD276`.
5. **Proteomics Resources (PRIDE, PDC/CPTAC, ProteomicsDB, CCLE Proteomics)**: Investigated to separate **total cell lysate mass-spectrometry proteomics** from **actual cell-surface proteomics (surfaceome enrichment, flow cytometry, or CITE-seq ADT)**.
6. **Additional Open Single-Cell & Pharmacology Repositories**: CZ CELLxGENE Discover REST API (`https://api.cellxgene.cziscience.com/curation/v1/collections`), Tahoe-100M (`tahoebio/Tahoe-100M` on Hugging Face, CC0-1.0), TISCH2, and primary peer-reviewed literature linked via PubMed/PMC E-utilities.

## 3. Verification Protocol (19 Required Criteria)

Every dataset entered into `data/registry/dataset_registry.json` and `dataset_registry.csv` is validated against 19 structured attributes in `src/data/metadata_validator.py`:

1. Dataset name
2. Accession or unique identifier
3. Original source
4. Direct source URL
5. Publication or study reference
6. Cancer type
7. Cell type or cell line
8. Antigen information
9. Experimental design
10. Measurement type
11. Data modality (RNA, total protein, surface protein, genomic, drug-response, CRISPR perturbation)
12. Sample count (when verified)
13. Presence of control and treated groups
14. Presence of perturbation information
15. Feasibility of independent validation
16. Access conditions and license
17. Download method
18. Overall and per-pillar suitability (`HIGH`, `MEDIUM`, `LOW`, `UNSUITABLE`)
19. Explicit limitations and missing information

## 4. Scientific Guardrails Enforced in Code

- **No Title-Only HIGH Classification:** `DatasetRecord` rejects `overall_suitability="HIGH"` unless `verification_status="VERIFIED"` and `inspected_metadata_fields` documents inspected series/study metadata.
- **Explicit Measurement Distinctions:** `MeasurementCategory` strictly separates:
  - `CD19 RNA expression (single-cell)` vs. `CD19 RNA expression (bulk)`
  - `Total CD19 protein` vs. `Surface CD19 protein` (with schema validation requiring flow/CITE-seq/ADT/surface evidence before claiming surface CD19 protein)
  - `CD19 genetic alterations`
  - `Drug-induced gene-expression changes`
  - `CRISPR perturbation evidence`
- **Idempotent Re-Discovery & Deduplication:** `DatasetRegistry` canonicalizes accessions (`strip().upper()`) so repeated runs update or skip without introducing duplicate records.
- **Synthetic Test Isolation:** Unit tests mark fixtures with `is_synthetic_test_fixture=True`, which `DatasetRegistry(allow_synthetic=False)` unconditionally blocks from entering `data/registry/`.
