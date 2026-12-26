# Phase 38 — PyDESeq2 Methodology & Statistical Identifiability

Implementation: [deseq2_adapter.py](file:///c:/Users/gsven/antigenControlMap/src/pipeline/phase38/deseq2_adapter.py) (`pydeseq2 0.7.0`, `anndata 0.13.5`, `scikit-learn 1.9.0`).

## 1. Input Eligibility & Raw-Count Enforcement
- Rejects matrices whose filenames suggest normalized expression (`tpm`, `fpkm`, `rpkm`, `vst`, `rlog`, `cpm`, `normalized`, `log2_norm`).
- Rejects non-numeric, non-finite (`NaN`/`Inf`), negative (`< 0`), and fractional counts (preserving integer counts only via `np.round(...).astype(np.int64)` after confirming `|x - round(x)| <= 1e-9`).
- Enforces unique non-empty gene IDs and unique sample IDs matching metadata exactly.
- Rejects duplicate `(condition, bio_rep_id)` rows so technical replicates can never masquerade as independent biological replicates.
- Requires `>= 2` conditions and `>= 3` independent biological replicates per group by default (`min_bio_reps_per_group = 3`).
- Rejects zero-total library samples.

## 2. Design Formula Selection & Confounding Detection
- Uses **`~batch + condition`** **only when** `batch` is present, non-null, and has `>= 2` distinct levels **AND** passes both checks:
  1. **Bipartite connectivity check:** verifies the batch-to-condition graph forms exactly `1` connected component (disconnected components mean batch and condition are confounded and unseparable).
  2. **Exact design-matrix rank check:** verifies `matrix_rank(X) == X.shape[1]` and `n_samples - rank > 0` (residual degrees of freedom > `0`).
- Otherwise uses **`~condition`** transparently with explicit warning when `batch` has `1` level or contains missing values.

## 3. PyDESeq2 Fitting, Outputs & Visualizations
- Filters low-count genes (`row sum < min_total_count`, default `10`); logs filtered count explicitly.
- Fits `DeseqDataSet` using `DefaultInference(n_cpus=1, backend="threading")` (avoids `loky` Windows worker spawn overhead); if `fit_type="parametric"` fails mathematically to converge, logs the exact failure and retries `fit_type="mean"` (never switches methods to chase significance). Uses explicit `contrast=["condition", treated_level, reference_level]` without deprecated `ref_level`.
- Runs `DeseqStats(..., cooks_filter=True, independent_filter=True, alpha=0.05)` and computes Wald 95% CIs (`LFC +/- 1.959964 * lfcSE`), BH-adjusted `padj`, normalized counts (`dds.layers["normed_counts"]`), mean normalized counts per condition, and target-antigen panel status (`CD19`, `CD22`, `MS4A1`, `CD33`, `CD276`, `CD79A`, `CD72` — explicit `NOT_MEASURED` / `LOW_COUNT_FILTERED`).
- Computes PCA (`sklearn.decomposition.PCA` on `log2(normed_counts + 1)`) and Euclidean sample-distance matrix; exports 3 watermarked Agg PNG figures (`fig1_bulk_rnaseq_pca.png`, `fig2_bulk_rnaseq_sample_distance_heatmap.png`, `fig3_bulk_rnaseq_volcano.png`).
