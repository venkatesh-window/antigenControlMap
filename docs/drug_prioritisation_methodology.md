# Drug Discovery and Prioritisation Methodology

## 1. Zero-Budget Free Public Data Sources

1. **DGIdb GraphQL API v5 (`https://dgidb.org/api/graphql`):** Queries documented gene-drug interactions, approval flags, immunotherapy/antineoplastic tags, interaction types, and directionality across the panel (`ZNF143`, `NUDT21`, `PAX5`, `SRSF3`, `SPPL3`, `EBF1`, `IKZF1`, `TCF3`, `CUL1`, `CD81`, `RHOA`, `EZH2`, `BTK`, `SYK`, `CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD276`).
2. **PubChem PUG-REST:** Resolves CIDs, `CanonicalSMILES`, `MolecularFormula`, and `MolecularWeight`.
3. **ChEMBL REST API:** Resolves verified human `target_chembl_id` identifiers via UniProt accessions indexed in `data/processed/protein/HPA_ANTIGEN_PANEL/hpa_target_gene_annotations.csv`.
4. **Cached Tahoe-100M Drug Metadata (`data/raw/tahoe_100m/drug_metadata.parquet`, 379 compounds):** Identifies approved chromatin/kinase/proteostasis compounds with verified SMILES for downstream computational CellGemma testing.

## 2. Ten-Step Prioritisation Workflow (`src/drug_discovery/`)

1. Select regulators with quantitative evidence in Pillars 1–2 (`drug_registry.py`).
2. Query documented compound-target interactions; record `"0 interactions"` honestly when druggable ligands do not exist in DGIdb (e.g., `NUDT21`, `SRSF3`, `SPPL3`, `EBF1`, `CUL1`).
3. Verify canonical compound structure & target protein identity (`target_mapping.py`).
4. Audit mechanism of action (inhibitory vs activating vs binder) against Phase 3 genetic KO directionality.
5. Disqualify known hazards/toxicants (`TCDD` associated with `PAX5`) and separate direct surface antibodies/ADCs targeting `CD19`/`CD22`/`MS4A1` from intracellular antigen-restoration hypotheses.
6. Audit experimental B-ALL drug-induced RNA or surface CD19 expression evidence (`drug_gene_evidence.py`).
7. Audit Tahoe-100M cell-context mismatch (50 solid-tumor cell lines; no B-ALL models).
8. Apply Pillar 4 normal-tissue selectivity & DepMap essentiality penalties (`drug_safety.py`).
9. Assign explicit evidence tiers without inflating scores for missing assays (`drug_prioritisation.py`).
10. Sort and export auditable tables (`drug_candidate_registry.csv`, `drug_target_evidence.csv`, `drug_expression_evidence.csv`, `drug_safety_assessment.csv`, `drug_prioritised_candidates.csv`, `drug_prioritisation_report.md`).

## 3. Non-Negotiable Interpretation Guardrails

- **Target binding is NOT antigen restoration:** Physical interaction in DGIdb or ChEMBL never demonstrates transcriptional or surface CD19 upregulation.
- **KO != small-molecule pharmacology:** Loss-of-function CRISPR sensitivity does not automatically translate to safe or effective chemical inhibition/activation.
- **Evidence Cap (`<= 0.45`):** Compounds lacking direct experimental B-ALL drug-induced CD19 measurements are capped and explicitly categorized as `MECHANISTIC_HYPOTHESIS_ONLY`.
