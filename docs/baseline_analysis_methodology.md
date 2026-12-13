# Phase 3 Baseline Biological Analysis Methodology

## 1. Scope and Scientific Guardrails

Phase 3 conducts reproducible baseline statistical and biological analyses exclusively on validated Phase 2 outputs without invoking CellGemma inference.

- **Distinguish Evidence Types:** Observational associations (`Spearman`/`Pearson` correlations), differential expression (`Welch t-test + BH FDR`), genetic perturbations (`GSE191007`, `GSE130819`, DepMap Chronos), total-cell proteomics (`CCLE_PROTEOMICS_2020`), and cell-surface proteomics (`PXD016800`) are analyzed and reported separately.
- **No Correlation-as-Causation:** Co-expression with `CD19` is explicitly labeled associational; causal direction is restricted to verified experimental perturbations and still requires surface-protein validation.
- **No Cell-Level Pseudoreplication:** Differential analyses operate on bulk biological replicates or donor/hash pseudobulk profiles. Underpowered comparisons (`n=1` per group in `GSE255306`) report descriptive `log2_fc` with `p_value = NaN`.

## 2. Statistical Methods (`src/baseline/statistical_utils.py`)

- **Group Comparisons:** Two-sided Welch's t-test (`equal_var=False`, `nan_policy="omit"`), Mann-Whitney U test, bias-corrected Hedges' g effect size, and 95% Welch confidence intervals.
- **Multiple Testing Correction:** Benjamini-Hochberg False Discovery Rate (`fdr_bh` via `statsmodels`) applied across tested genes while preserving `NaN` p-values.
- **Correlation:** Spearman rank correlation with Fisher z-transformed 95% confidence intervals (`n >= 4`, non-zero variance).

## 3. Modules and Outputs (`src/baseline/` -> `reports/phase3/`)

1. `expression_analysis.py`: Assay-stratified CD19 distributions and group plots (`cd19_expression_report.md`, `cd19_expression_distributions.png`, `gse191007_cd19_cellline_heatmap.png`, `gse153670_cd19_cr_vs_nr_violin.png`).
2. `differential_expression.py`: Contrast-specific DE CSVs (`de_tables/*.csv`) and `differential_expression_report.md`.
3. `correlation_analysis.py`: Genome-wide CD19 correlations (`GSE153670`, `GSE191007`, DepMap lymphoid lines) and paired DepMap RNA vs. CCLE total-protein concordance (`rna_vs_total_protein_concordance.png`).
4. `pathway_analysis.py`: Over-representation analysis using `gseapy.enrich` against locally cached official Reactome and GO Biological Process libraries (`pathway_enrichment.csv`).
5. `perturbation_analysis.py`: Per-line and pooled CRISPR knockout effects (`GSE191007`), Nalm6 CART19 survival screen ranks (`GSE130819`), `CD19` 3'-UTR APA (`GSE190841`), and DepMap Chronos essentiality flags (`perturbation_analysis_report.md`).
6. `antigen_comparison.py`: Co-expression, co-loss, and missingness audit across `CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, and `CD276` (`multi_antigen_comparison.csv`).
7. `cross_dataset_validation.py`: Pairwise rank/directional replication across independent cohorts, CellGemma training-leakage audit, non-combined 6-category `evidence_classification.csv`, `regulator_candidates.csv`, and `baseline_summary.md`.
