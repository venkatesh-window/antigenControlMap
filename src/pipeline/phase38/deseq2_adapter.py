"""Reproducible raw integer-count bulk RNA-seq PyDESeq2 adapter (Phase 38).

Safeguards:
- Rejects TPM/FPKM/RPKM/VST/rlog/normalized hints, fractional, negative, or non-finite counts.
- Rejects duplicate genes, duplicate samples, missing metadata, insufficient bio replicates.
- Detects batch-condition confounding and rank-deficient design matrices before fitting.
- Never merges bulk RNA-seq with RT-qPCR or alters historical Phase 29 scores.
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import logging
import platform
from collections import deque
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy import stats
from sklearn.decomposition import PCA

from src.pipeline.phase37.ingestion import verify_sha256_manifest

from .schemas import (
    ALLOWED_PROVENANCE_CLASSES,
    DEFAULT_ALPHA,
    DEFAULT_MIN_BIO_REPS_PER_GROUP,
    DEFAULT_MIN_TOTAL_COUNT,
    MANDATORY_METADATA_COLS,
    PHASE38_TARGET_ANTIGENS,
    SUSPECTED_NORMALIZED_TOKENS,
    SYNTHETIC_WATERMARK,
)

# Colorblind-safe Okabe-Ito palette
_PALETTE = ("#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9")


class BulkRNASeqValidationError(ValueError):
    """Raised when bulk RNA-seq raw counts, metadata, or design fail strict pre-DESeq2 checks."""

    def __init__(self, errors: list[str]) -> None:
        self.errors = list(errors)
        joined = "\n  - ".join(self.errors)
        super().__init__(f"Bulk RNA-seq validation failed ({len(self.errors)} error(s)):\n  - {joined}")


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _collect_software_versions() -> dict[str, str]:
    pkgs = ("pydeseq2", "anndata", "numpy", "pandas", "scipy", "statsmodels", "scikit-learn", "matplotlib", "streamlit")
    versions: dict[str, str] = {"python": platform.python_version(), "platform": platform.platform()}
    for name in pkgs:
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            versions[name] = "NOT_INSTALLED"
    return versions


def _banner(provenance_class: str) -> str:
    if provenance_class == "REAL_EXPERIMENTAL_DATA":
        return "PROVENANCE: REAL_EXPERIMENTAL_DATA (in vitro RNA only — NOT surface protein)"
    return SYNTHETIC_WATERMARK


def _check_batch_condition_confounding(meta: pd.DataFrame) -> tuple[bool, list[str]]:
    """Detect disconnected batch/condition bipartite components or rank deficiency."""
    issues: list[str] = []
    batches = meta["batch"].astype(str).tolist()
    conds = meta["condition"].astype(str).tolist()
    unique_b = sorted(set(batches))
    unique_c = sorted(set(conds))

    # Build bipartite graph between batch nodes ("B::<b") and condition nodes ("C::<c")
    adj: dict[str, set[str]] = {}
    for b, c in zip(batches, conds):
        bn, cn = f"B::{b}", f"C::{c}"
        adj.setdefault(bn, set()).add(cn)
        adj.setdefault(cn, set()).add(bn)

    all_nodes = {f"B::{b}" for b in unique_b} | {f"C::{c}" for c in unique_c}
    visited: set[str] = set()
    n_components = 0
    for node in sorted(all_nodes):
        if node in visited:
            continue
        n_components += 1
        q: deque[str] = deque([node])
        visited.add(node)
        while q:
            cur = q.popleft()
            for nb in adj.get(cur, ()):
                if nb not in visited:
                    visited.add(nb)
                    q.append(nb)

    if n_components > 1:
        issues.append(
            f"Confounded batch/condition design: bipartite graph has {n_components} disconnected components "
            "(batch and condition cannot be separated)."
        )

    # Check exact design matrix rank: intercept + (B-1) batch dummies + (C-1) condition dummies
    b_dum = pd.get_dummies(meta["batch"].astype(str), drop_first=True, dtype=float)
    c_dum = pd.get_dummies(meta["condition"].astype(str), drop_first=True, dtype=float)
    x_mat = np.column_stack([np.ones(len(meta)), b_dum.to_numpy(), c_dum.to_numpy()])
    rank = int(np.linalg.matrix_rank(x_mat))
    if rank < x_mat.shape[1]:
        issues.append(
            f"Design matrix '~ batch + condition' is rank-deficient (rank={rank} < cols={x_mat.shape[1]}); "
            "model is not statistically identifiable."
        )
    if len(meta) - rank <= 0:
        issues.append(
            f"Design matrix '~ batch + condition' has zero residual degrees of freedom "
            f"(n_samples={len(meta)}, rank={rank})."
        )
    return len(issues) == 0, issues


def validate_bulk_rnaseq_inputs(
    counts_raw: pd.DataFrame,
    meta_raw: pd.DataFrame,
    *,
    reference_level: str | None = None,
    treated_level: str | None = None,
    min_bio_reps_per_group: int = DEFAULT_MIN_BIO_REPS_PER_GROUP,
    filename_hint: str | None = None,
) -> dict[str, Any]:
    """Strictly validate raw gene-by-sample integer counts, sample metadata, and design identifiability."""
    errors: list[str] = []
    warnings: list[str] = []

    if filename_hint:
        low_name = Path(filename_hint).name.lower()
        for tok in SUSPECTED_NORMALIZED_TOKENS:
            if tok in low_name:
                errors.append(
                    f"Filename '{Path(filename_hint).name}' suggests normalized expression ('{tok}'). "
                    "DESeq2 requires raw unnormalized integer counts only (never TPM/FPKM/VST/rlog)."
                )
                break

    if counts_raw.empty or counts_raw.shape[1] < 2:
        errors.append("Counts matrix must contain a gene ID column plus at least 2 sample columns.")
        return {"valid": False, "errors": errors, "warnings": warnings}

    # First column holds gene identifiers
    gene_col = counts_raw.columns[0]
    raw_genes = counts_raw[gene_col].astype(str).str.strip()
    if (counts_raw[gene_col].isna() | (raw_genes == "")).any():
        errors.append(f"Counts matrix col '{gene_col}' contains empty/missing gene identifiers.")
    dup_genes = raw_genes[raw_genes.duplicated(keep=False)].unique().tolist()
    if dup_genes:
        errors.append(f"Counts matrix contains duplicate gene identifier(s): {dup_genes[:10]}")

    sample_cols = [str(c).strip() for c in counts_raw.columns[1:]]
    dup_sample_cols = [s for s in set(sample_cols) if sample_cols.count(s) > 1]
    if dup_sample_cols:
        errors.append(f"Counts matrix contains duplicate sample column(s): {sorted(dup_sample_cols)[:10]}")

    # Inspect metadata
    missing_meta = [c for c in MANDATORY_METADATA_COLS if c not in meta_raw.columns]
    if missing_meta:
        errors.append(f"Sample metadata is missing mandatory column(s): {missing_meta}")
        return {"valid": False, "errors": errors, "warnings": warnings}

    meta = meta_raw.copy()
    meta["sample_id"] = meta["sample_id"].astype(str).str.strip()
    meta["condition"] = meta["condition"].astype(str).str.strip()
    meta["bio_rep_id"] = meta["bio_rep_id"].astype(str).str.strip()

    for col in MANDATORY_METADATA_COLS:
        bad = meta_raw[col].isna() | (meta[col] == "")
        if bad.any():
            errors.append(f"Sample metadata col '{col}' contains empty/missing value(s) at row(s) {[int(i)+2 for i in meta_raw[bad].index[:5]]}.")

    dup_meta_sids = meta.loc[meta["sample_id"].duplicated(keep=False), "sample_id"].unique().tolist()
    if dup_meta_sids:
        errors.append(f"Sample metadata contains duplicate sample_id(s): {dup_meta_sids[:10]}")

    # Validate raw integer count values strictly
    num_df = counts_raw.iloc[:, 1:].copy()
    num_df.columns = sample_cols
    non_numeric_examples: list[str] = []
    non_finite_examples: list[str] = []
    negative_examples: list[str] = []
    fractional_examples: list[str] = []

    parsed_cols: dict[str, np.ndarray] = {}
    for col in sample_cols:
        ser = pd.to_numeric(num_df[col], errors="coerce")
        raw_ser = num_df[col]
        bad_nn = ser.isna() & raw_ser.notna() & (raw_ser.astype(str).str.strip() != "")
        if bad_nn.any() and len(non_numeric_examples) < 5:
            first_i = int(bad_nn[bad_nn].index[0])
            non_numeric_examples.append(f"({raw_genes.iloc[first_i]}, {col}, '{raw_ser.iloc[first_i]}')")
        arr = ser.to_numpy(dtype=np.float64)
        bad_nf = ~np.isfinite(arr)
        if bad_nf.any() and len(non_finite_examples) < 5:
            first_i = int(np.where(bad_nf)[0][0])
            non_finite_examples.append(f"({raw_genes.iloc[first_i]}, {col}, {arr[first_i]})")
        finite_mask = np.isfinite(arr)
        bad_neg = finite_mask & (arr < 0)
        if bad_neg.any() and len(negative_examples) < 5:
            first_i = int(np.where(bad_neg)[0][0])
            negative_examples.append(f"({raw_genes.iloc[first_i]}, {col}, {arr[first_i]})")
        bad_frac = finite_mask & (~np.isclose(arr, np.round(arr), atol=1e-9))
        if bad_frac.any() and len(fractional_examples) < 5:
            first_i = int(np.where(bad_frac)[0][0])
            fractional_examples.append(f"({raw_genes.iloc[first_i]}, {col}, {arr[first_i]})")
        parsed_cols[col] = arr

    if non_numeric_examples:
        errors.append(f"Non-numeric count value(s): {non_numeric_examples}")
    if non_finite_examples:
        errors.append(f"Non-finite (NaN/Inf) count value(s): {non_finite_examples}")
    if negative_examples:
        errors.append(f"Negative count value(s) rejected (DESeq2 requires >= 0 integers): {negative_examples}")
    if fractional_examples:
        errors.append(
            f"Fractional count value(s) rejected (likely TPM/FPKM/VST/normalized matrix): {fractional_examples}"
        )

    # Sample overlap between counts & metadata
    meta_sids = meta["sample_id"].tolist()
    missing_in_counts = sorted(set(meta_sids) - set(sample_cols))
    missing_in_meta = sorted(set(sample_cols) - set(meta_sids))
    if missing_in_counts:
        errors.append(f"Metadata sample_id(s) missing from count matrix columns: {missing_in_counts[:10]}")
    if missing_in_meta:
        errors.append(f"Count matrix sample column(s) missing from metadata: {missing_in_meta[:10]}")

    # Guard against technical replicates pretending to be independent biological replicates
    cond_bio_counts: dict[str, int] = {}
    if not errors:
        dup_tb = meta.duplicated(subset=["condition", "bio_rep_id"], keep=False)
        if dup_tb.any():
            warnings.append(
                "Multiple sample columns share the same (condition, bio_rep_id); "
                "DESeq2 must not treat technical replicates as independent biological replicates."
            )
            errors.append(
                "Duplicate (condition, bio_rep_id) rows detected: collapse technical replicates before DESeq2 "
                f"(rows={[int(i)+2 for i in meta[dup_tb].index[:10]]})."
            )
        for cond, grp in meta.groupby("condition"):
            cond_bio_counts[str(cond)] = int(grp["bio_rep_id"].nunique())

    # Condition groups & replicate counts
    conds_present = sorted(meta["condition"].dropna().unique().tolist())
    if len(conds_present) < 2:
        errors.append(
            f"Need at least 2 experimental condition groups for differential expression; found {conds_present}."
        )
    ref_lvl = reference_level
    trt_lvl = treated_level
    if len(conds_present) >= 2:
        if ref_lvl is None:
            veh_hits = [c for c in conds_present if c.lower().startswith(("veh", "ctrl", "control", "unt"))]
            ref_lvl = veh_hits[0] if veh_hits else conds_present[0]
        if trt_lvl is None:
            other = [c for c in conds_present if c != ref_lvl]
            trt_lvl = other[0]
        if ref_lvl not in conds_present:
            errors.append(f"reference_level '{ref_lvl}' not found in metadata conditions {conds_present}.")
        if trt_lvl not in conds_present:
            errors.append(f"treated_level '{trt_lvl}' not found in metadata conditions {conds_present}.")
        if ref_lvl == trt_lvl:
            errors.append("reference_level and treated_level must be distinct conditions.")

    for cond, n_br in cond_bio_counts.items():
        if n_br < min_bio_reps_per_group:
            errors.append(
                f"Insufficient biological replicates in condition '{cond}': n={n_br} "
                f"(minimum required={min_bio_reps_per_group})."
            )

    # Check optional batch column and design formula identifiability
    design_formula = "~condition"
    batch_levels: list[str] = []
    if "batch" in meta.columns and meta_raw["batch"].notna().all() and (meta["batch"].astype(str).str.strip() != "").all():
        meta["batch"] = meta["batch"].astype(str).str.strip()
        batch_levels = sorted(meta["batch"].unique().tolist())
        if len(batch_levels) >= 2:
            ok_design, design_issues = _check_batch_condition_confounding(meta)
            if not ok_design:
                errors.extend(design_issues)
            else:
                design_formula = "~batch + condition"
        else:
            warnings.append(f"Only 1 batch level ({batch_levels}) present; using design '~condition'.")
    elif "batch" in meta.columns:
        warnings.append("Column 'batch' contains missing values; omitting batch term and using '~condition'.")

    # Construct clean integer DataFrame (genes x samples aligned to meta.sample_id order) only if valid
    counts_clean: pd.DataFrame | None = None
    if not errors:
        ordered_sids = meta["sample_id"].tolist()
        counts_clean = pd.DataFrame(
            {s: np.round(parsed_cols[s]).astype(np.int64) for s in ordered_sids},
            index=raw_genes.tolist(),
        )
        counts_clean.index.name = "gene_id"
        lib_sizes = counts_clean.sum(axis=0)
        if (lib_sizes == 0).any():
            errors.append(f"One or more samples have zero total library counts: {lib_sizes[lib_sizes == 0].index.tolist()}")

    return {
        "valid": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
        "design_formula": design_formula,
        "reference_level": ref_lvl,
        "treated_level": trt_lvl,
        "conditions_present": conds_present,
        "bio_reps_per_condition": cond_bio_counts,
        "batch_levels": batch_levels,
        "n_genes_input": int(len(raw_genes)),
        "n_samples_input": int(len(sample_cols)),
        "counts_clean": counts_clean if len(errors) == 0 else None,
        "metadata_clean": meta if len(errors) == 0 else None,
    }


def _plot_pca(pca_df: pd.DataFrame, var_ratio: list[float], out_path: Path, prov: str) -> None:
    fig, ax = plt.subplots(figsize=(7, 5))
    conds = sorted(pca_df["condition"].unique().tolist())
    for idx, cond in enumerate(conds):
        sub = pca_df[pca_df["condition"] == cond]
        ax.scatter(sub["PC1"], sub["PC2"], s=70, color=_PALETTE[idx % len(_PALETTE)], label=cond, edgecolors="#222222", linewidth=0.6)
        for _, r in sub.iterrows():
            ax.annotate(str(r["sample_id"]), (r["PC1"], r["PC2"]), fontsize=7, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel(f"PC1 ({var_ratio[0] * 100:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({var_ratio[1] * 100:.1f}% variance)" if len(var_ratio) > 1 else "PC2 (N/A)")
    ax.legend(loc="best", fontsize=8)
    ax.set_title(f"Bulk RNA-seq Sample PCA (log2 norm counts + 1)\n{_banner(prov)}", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def _plot_dist_heatmap(dist_df: pd.DataFrame, out_path: Path, prov: str) -> None:
    fig, ax = plt.subplots(figsize=(6.8, 5.8))
    mat = dist_df.to_numpy(dtype=float)
    im = ax.imshow(mat, cmap="viridis", aspect="auto")
    ticks = np.arange(len(dist_df))
    ax.set_xticks(ticks)
    ax.set_xticklabels(dist_df.columns.tolist(), rotation=45, ha="right", fontsize=7)
    ax.set_yticks(ticks)
    ax.set_yticklabels(dist_df.index.tolist(), fontsize=7)
    fig.colorbar(im, ax=ax, label="Euclidean distance (log2 norm + 1)")
    ax.set_title(f"Bulk RNA-seq Sample-Distance Heatmap\n{_banner(prov)}", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def _plot_volcano(res_df: pd.DataFrame, out_path: Path, prov: str, alpha: float) -> None:
    fig, ax = plt.subplots(figsize=(7.5, 5))
    df = res_df.dropna(subset=["log2FoldChange", "pvalue"]).copy()
    if df.empty:
        ax.text(0.5, 0.5, "No finite DE statistics to plot", ha="center", va="center", transform=ax.transAxes)
        ax.axis("off")
    else:
        neg_log_p = -np.log10(np.clip(df["pvalue"].to_numpy(dtype=float), 1e-300, 1.0))
        lfc = df["log2FoldChange"].to_numpy(dtype=float)
        padj = df["padj"].to_numpy(dtype=float)
        sig_up = np.isfinite(padj) & (padj < alpha) & (lfc >= 0.585)
        sig_dn = np.isfinite(padj) & (padj < alpha) & (lfc <= -0.585)
        ns = ~(sig_up | sig_dn)
        ax.scatter(lfc[ns], neg_log_p[ns], s=14, alpha=0.55, color="#95A5A6", label="NS / |LFC|<0.585")
        if sig_up.any():
            ax.scatter(lfc[sig_up], neg_log_p[sig_up], s=20, color="#0072B2", label=f"UP (padj<{alpha}, LFC>=0.585)")
        if sig_dn.any():
            ax.scatter(lfc[sig_dn], neg_log_p[sig_dn], s=20, color="#D55E00", label=f"DOWN (padj<{alpha}, LFC<=-0.585)")
        ax.axvline(0.585, color="#009E73", linestyle="--", linewidth=0.9)
        ax.axvline(-0.585, color="#009E73", linestyle="--", linewidth=0.9)
        for _, r in df[df["gene_id"].str.upper().isin(PHASE38_TARGET_ANTIGENS)].iterrows():
            yp = -np.log10(max(float(r["pvalue"]), 1e-300))
            ax.annotate(str(r["gene_id"]), (float(r["log2FoldChange"]), yp), fontsize=7, fontweight="bold")
        ax.set_xlabel("log2 Fold Change (DESeq2 Wald)")
        ax.set_ylabel("-log10(nominal p-value)")
        ax.legend(loc="best", fontsize=7)
    ax.set_title(f"Bulk RNA-seq Differential Expression Volcano\n{_banner(prov)}", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def run_bulk_rnaseq_deseq2(
    counts_path: Path | str,
    metadata_path: Path | str,
    output_dir: Path | str,
    *,
    data_provenance_class: str,
    reference_level: str | None = None,
    treated_level: str | None = None,
    min_total_count: int = DEFAULT_MIN_TOTAL_COUNT,
    fit_type: str = "parametric",
    alpha: float = DEFAULT_ALPHA,
    min_bio_reps_per_group: int = DEFAULT_MIN_BIO_REPS_PER_GROUP,
    expected_sha256: dict[str, str] | None = None,
    sha256_file: Path | str | None = None,
    n_cpus: int = 1,
) -> dict[str, Any]:
    """Run reproducible PyDESeq2 on validated raw integer counts and write complete provenance bundle."""
    if data_provenance_class not in ALLOWED_PROVENANCE_CLASSES:
        raise BulkRNASeqValidationError([
            f"Invalid data_provenance_class '{data_provenance_class}'; must be one of {sorted(ALLOWED_PROVENANCE_CLASSES)}."
        ])

    c_path = Path(counts_path)
    m_path = Path(metadata_path)
    out_path = Path(output_dir)
    out_resolved = out_path.resolve()
    if data_provenance_class == "SYNTHETIC_TEST_FIXTURE" and "experimental" in out_resolved.parts and "tests" not in out_resolved.parts:
        raise BulkRNASeqValidationError([
            f"Refusing to write SYNTHETIC_TEST_FIXTURE outputs into experimental directory: {out_resolved}"
        ])

    if not c_path.exists():
        raise BulkRNASeqValidationError([f"Counts file not found: {c_path}"])
    if not m_path.exists():
        raise BulkRNASeqValidationError([f"Metadata file not found: {m_path}"])

    # Optional external SHA-256 verification before reading
    sha_verified = False
    if expected_sha256 or sha256_file is not None:
        ok, sha_errs, _ = verify_sha256_manifest(
            c_path.parent,
            expected_sha256=expected_sha256,
            sha256_file=Path(sha256_file) if sha256_file is not None else None,
        )
        if not ok:
            raise BulkRNASeqValidationError(sha_errs)
        sha_verified = True

    c_hash = _sha256_file(c_path)
    m_hash = _sha256_file(m_path)
    c_sep = "\t" if c_path.suffix.lower() == ".tsv" else ","
    m_sep = "\t" if m_path.suffix.lower() == ".tsv" else ","
    counts_raw = pd.read_csv(c_path, sep=c_sep)
    meta_raw = pd.read_csv(m_path, sep=m_sep)

    val = validate_bulk_rnaseq_inputs(
        counts_raw,
        meta_raw,
        reference_level=reference_level,
        treated_level=treated_level,
        min_bio_reps_per_group=min_bio_reps_per_group,
        filename_hint=c_path.name,
    )
    if not val["valid"]:
        raise BulkRNASeqValidationError(val["errors"])

    fig_dir = out_path / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    # Isolated file logger
    log_path = out_path / "execution.log"
    logger = logging.getLogger(f"phase38.deseq2.{id(out_path)}")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s | %(message)s"))
    logger.addHandler(fh)
    logger.info("Phase 38 PyDESeq2 started | provenance=%s | design=%s", data_provenance_class, val["design_formula"])

    counts_clean: pd.DataFrame = val["counts_clean"]
    meta_clean: pd.DataFrame = val["metadata_clean"].set_index("sample_id", drop=False)
    ref_lvl = str(val["reference_level"])
    trt_lvl = str(val["treated_level"])
    design_formula = str(val["design_formula"])

    # Filter low-count genes explicitly
    totals = counts_clean.sum(axis=1)
    keep_mask = totals >= min_total_count
    filtered_counts = counts_clean.loc[keep_mask]
    n_filtered = int((~keep_mask).sum())
    if filtered_counts.shape[0] < 2:
        fh.close()
        raise BulkRNASeqValidationError([
            f"Fewer than 2 genes passed min_total_count={min_total_count} (kept={filtered_counts.shape[0]})."
        ])

    meta_fit = meta_clean[["condition"]].copy()
    meta_fit["condition"] = pd.Categorical(
        meta_fit["condition"], categories=[ref_lvl, trt_lvl] + [c for c in val["conditions_present"] if c not in {ref_lvl, trt_lvl}], ordered=False
    )
    if design_formula == "~batch + condition":
        meta_fit["batch"] = pd.Categorical(meta_clean["batch"].astype(str), categories=val["batch_levels"], ordered=False)

    # PyDESeq2 expects samples x genes
    counts_t = filtered_counts.T.copy()
    fit_used = fit_type
    inference = DefaultInference(n_cpus=n_cpus, backend="threading" if n_cpus == 1 else "loky")
    try:
        dds = DeseqDataSet(
            counts=counts_t,
            metadata=meta_fit,
            design=design_formula,
            fit_type=fit_type,
            inference=inference,
            quiet=True,
        )
        dds.deseq2()
    except Exception as exc:
        if fit_type == "parametric":
            logger.warning("Parametric dispersion fit failed (%s); retrying with fit_type='mean'.", exc)
            fit_used = "mean"
            dds = DeseqDataSet(
                counts=counts_t,
                metadata=meta_fit,
                design=design_formula,
                fit_type="mean",
                inference=inference,
                quiet=True,
            )
            dds.deseq2()
        else:
            fh.close()
            raise

    ds = DeseqStats(
        dds,
        contrast=["condition", trt_lvl, ref_lvl],
        alpha=alpha,
        cooks_filter=True,
        independent_filter=True,
        inference=inference,
        quiet=True,
    )
    ds.summary()

    res = ds.results_df.copy()
    res.index.name = "gene_id"
    res = res.reset_index()
    res["gene_id"] = res["gene_id"].astype(str)

    # Normalized counts (samples x genes -> transpose to genes x samples)
    norm_sxg = pd.DataFrame(dds.layers["normed_counts"], index=dds.obs_names, columns=dds.var_names)
    norm_gxs = norm_sxg.T.copy()
    norm_gxs.index.name = "gene_id"
    ref_ids = meta_fit.index[meta_fit["condition"] == ref_lvl].tolist()
    trt_ids = meta_fit.index[meta_fit["condition"] == trt_lvl].tolist()
    res["mean_norm_count_ref"] = res["gene_id"].map(norm_sxg.loc[ref_ids].mean(axis=0))
    res["mean_norm_count_treated"] = res["gene_id"].map(norm_sxg.loc[trt_ids].mean(axis=0))
    res["raw_total_count"] = res["gene_id"].map(totals.astype(int))
    res["ci95_low_wald"] = res["log2FoldChange"] - 1.959964 * res["lfcSE"]
    res["ci95_high_wald"] = res["log2FoldChange"] + 1.959964 * res["lfcSE"]
    res["n_bio_reps_ref"] = int(val["bio_reps_per_condition"][ref_lvl])
    res["n_bio_reps_treated"] = int(val["bio_reps_per_condition"][trt_lvl])
    res["reference_level"] = ref_lvl
    res["treated_level"] = trt_lvl
    res["design_formula"] = design_formula
    res["data_provenance_class"] = data_provenance_class
    res["surface_protein_status"] = "NOT_MEASURED_BY_RNASEQ"

    def _ev_label(r: pd.Series) -> str:
        if pd.isna(r["padj"]) or pd.isna(r["log2FoldChange"]):
            return "INSUFFICIENT_EVIDENCE"
        if float(r["padj"]) < alpha:
            return "RNA_UP" if float(r["log2FoldChange"]) > 0 else "RNA_DOWN"
        return "RNA_NO_SIGNIFICANT_CHANGE"

    res["evidence_label"] = res.apply(_ev_label, axis=1)
    res = res.sort_values(["padj", "pvalue", "gene_id"], na_position="last").reset_index(drop=True)

    # Target antigen summary (explicit NOT_MEASURED / LOW_COUNT_FILTERED!)
    ag_rows: list[dict[str, Any]] = []
    upper_map = {str(g).upper(): str(g) for g in counts_clean.index}
    res_idx = res.set_index("gene_id")
    for ag in PHASE38_TARGET_ANTIGENS:
        if ag not in upper_map:
            ag_rows.append({
                "target_antigen": ag,
                "gene_id_present": False,
                "raw_total_count": None,
                "baseMean": None,
                "mean_norm_count_ref": None,
                "mean_norm_count_treated": None,
                "log2FoldChange": None,
                "lfcSE": None,
                "pvalue": None,
                "padj": None,
                "n_bio_reps_ref": int(val["bio_reps_per_condition"][ref_lvl]),
                "n_bio_reps_treated": int(val["bio_reps_per_condition"][trt_lvl]),
                "evidence_label": "NOT_MEASURED",
                "surface_protein_status": "NOT_MEASURED_BY_RNASEQ",
                "data_provenance_class": data_provenance_class,
            })
        elif upper_map[ag] not in res_idx.index:
            orig = upper_map[ag]
            ag_rows.append({
                "target_antigen": ag,
                "gene_id_present": True,
                "raw_total_count": int(totals.loc[orig]),
                "baseMean": None,
                "mean_norm_count_ref": None,
                "mean_norm_count_treated": None,
                "log2FoldChange": None,
                "lfcSE": None,
                "pvalue": None,
                "padj": None,
                "n_bio_reps_ref": int(val["bio_reps_per_condition"][ref_lvl]),
                "n_bio_reps_treated": int(val["bio_reps_per_condition"][trt_lvl]),
                "evidence_label": "LOW_COUNT_FILTERED",
                "surface_protein_status": "NOT_MEASURED_BY_RNASEQ",
                "data_provenance_class": data_provenance_class,
            })
        else:
            orig = upper_map[ag]
            r0 = res_idx.loc[orig]
            ag_rows.append({
                "target_antigen": ag,
                "gene_id_present": True,
                "raw_total_count": int(r0["raw_total_count"]),
                "baseMean": float(r0["baseMean"]),
                "mean_norm_count_ref": float(r0["mean_norm_count_ref"]),
                "mean_norm_count_treated": float(r0["mean_norm_count_treated"]),
                "log2FoldChange": float(r0["log2FoldChange"]),
                "lfcSE": float(r0["lfcSE"]),
                "pvalue": float(r0["pvalue"]) if pd.notna(r0["pvalue"]) else None,
                "padj": float(r0["padj"]) if pd.notna(r0["padj"]) else None,
                "n_bio_reps_ref": int(r0["n_bio_reps_ref"]),
                "n_bio_reps_treated": int(r0["n_bio_reps_treated"]),
                "evidence_label": str(r0["evidence_label"]),
                "surface_protein_status": "NOT_MEASURED_BY_RNASEQ",
                "data_provenance_class": data_provenance_class,
            })
    ag_df = pd.DataFrame(ag_rows)

    # PCA & sample-distance matrix on log2(normalized_counts + 1)
    log_norm = np.log2(norm_sxg.to_numpy(dtype=np.float64) + 1.0)
    n_comp = min(2, log_norm.shape[0], log_norm.shape[1])
    pca = PCA(n_components=n_comp)
    coords = pca.fit_transform(log_norm)
    pca_df = meta_clean.reset_index(drop=True).copy()
    pca_df["PC1"] = coords[:, 0]
    pca_df["PC2"] = coords[:, 1] if n_comp >= 2 else 0.0
    var_ratio = [float(v) for v in pca.explained_variance_ratio_]

    diffs = log_norm[:, None, :] - log_norm[None, :, :]
    dist_mat = np.sqrt(np.sum(diffs ** 2, axis=2))
    dist_df = pd.DataFrame(dist_mat, index=norm_sxg.index.tolist(), columns=norm_sxg.index.tolist())

    # Write CSV outputs & figures
    res.to_csv(out_path / "deseq2_results_full.csv", index=False)
    norm_gxs.to_csv(out_path / "deseq2_normalized_counts.csv")
    ag_df.to_csv(out_path / "deseq2_target_antigens_summary.csv", index=False)
    meta_clean.reset_index(drop=True).to_csv(out_path / "deseq2_sample_metadata.csv", index=False)
    pca_df.to_csv(out_path / "pca_coordinates.csv", index=False)
    dist_df.to_csv(out_path / "sample_distance_matrix.csv")

    _plot_pca(pca_df, var_ratio, fig_dir / "fig1_bulk_rnaseq_pca.png", data_provenance_class)
    _plot_dist_heatmap(dist_df, fig_dir / "fig2_bulk_rnaseq_sample_distance_heatmap.png", data_provenance_class)
    _plot_volcano(res, fig_dir / "fig3_bulk_rnaseq_volcano.png", data_provenance_class, alpha)

    # Reproducibility artifacts
    sw_versions = _collect_software_versions()
    (out_path / "software_versions.json").write_text(json.dumps(sw_versions, indent=2) + "\n", encoding="utf-8")

    cfg = {
        "generated_utc": ts,
        "data_provenance_class": data_provenance_class,
        "is_real_experimental_data": data_provenance_class == "REAL_EXPERIMENTAL_DATA",
        "sha256_verified": sha_verified,
        "design_formula": design_formula,
        "reference_level": ref_lvl,
        "treated_level": trt_lvl,
        "min_total_count": min_total_count,
        "fit_type_requested": fit_type,
        "fit_type_used": fit_used,
        "alpha": alpha,
        "min_bio_reps_per_group": min_bio_reps_per_group,
        "bio_reps_per_condition": val["bio_reps_per_condition"],
        "batch_levels": val["batch_levels"],
        "n_genes_input": val["n_genes_input"],
        "n_genes_tested": int(len(res)),
        "n_genes_filtered_out": n_filtered,
        "n_sig_padj_alpha": int((res["padj"] < alpha).sum()),
        "pca_explained_variance_ratio": var_ratio,
        "size_factors": {str(k): round(float(v), 6) for k, v in zip(dds.obs_names, dds.obs["size_factors"])},
        "warnings": val["warnings"],
        "phase29_scores_modified": False,
        "surface_protein_inferred_from_rna": False,
    }
    (out_path / "analysis_config.json").write_text(json.dumps(cfg, indent=2) + "\n", encoding="utf-8")

    in_manifest = {
        "generated_utc": ts,
        "data_provenance_class": data_provenance_class,
        "sha256_verified": sha_verified,
        "inputs": [
            {"role": "bulk_rnaseq_counts", "filename": c_path.name, "bytes": int(c_path.stat().st_size), "sha256": c_hash},
            {"role": "bulk_rnaseq_metadata", "filename": m_path.name, "bytes": int(m_path.stat().st_size), "sha256": m_hash},
        ],
    }
    (out_path / "input_sha256_manifest.json").write_text(json.dumps(in_manifest, indent=2) + "\n", encoding="utf-8")

    summary_md = [
        "# Phase 38 — Bulk RNA-seq PyDESeq2 Reproducibility Summary",
        "",
        f"**{_banner(data_provenance_class)}**  ",
        f"**Generated UTC:** `{ts}`  ",
        f"**Design Formula:** `{design_formula}` (`{trt_lvl}` vs `{ref_lvl}`) | **Fit Type:** `{fit_used}`  ",
        f"**Genes Tested:** `{len(res)}` (filtered `< {min_total_count}`: `{n_filtered}`) | **Sig (`padj < {alpha}`):** `{cfg['n_sig_padj_alpha']}`",
        "",
        "> Bulk RNA-seq measures RNA abundance only. It is **never** pooled with RT-qPCR and **never** implies surface-antigen restoration or CAR-T efficacy.",
        "",
    ]
    (out_path / "phase38_reproducibility_summary.md").write_text("\n".join(summary_md), encoding="utf-8")

    payload: dict[str, Any] = {
        "pipeline": "phase38_bulk_rnaseq_pydeseq2",
        "generated_utc": ts,
        "data_provenance_class": data_provenance_class,
        "is_real_experimental_data": data_provenance_class == "REAL_EXPERIMENTAL_DATA",
        "config": cfg,
        "software_versions": sw_versions,
        "input_manifest": in_manifest,
        "target_antigens": json.loads(ag_df.to_json(orient="records")),
        "top_de_genes": json.loads(res.head(50).to_json(orient="records")),
        "sample_metadata": json.loads(meta_clean.reset_index(drop=True).to_json(orient="records")),
        "pca_coordinates": json.loads(pca_df.to_json(orient="records")),
        "sample_distance_matrix": json.loads(dist_df.reset_index(names="sample_id").to_json(orient="records")),
        "phase29_scores_modified": False,
        "clinical_efficacy_claimed": False,
    }
    (out_path / "phase38_deseq2_results.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    logger.info(
        "Completed PyDESeq2: tested=%d filtered=%d sig=%d fit_used=%s",
        len(res), n_filtered, cfg["n_sig_padj_alpha"], fit_used,
    )
    fh.close()
    logger.handlers.clear()

    out_entries: list[dict[str, Any]] = []
    for fp in sorted(out_path.rglob("*")):
        if fp.is_file() and fp.name != "output_sha256_manifest.json":
            out_entries.append({
                "path": fp.relative_to(out_path).as_posix(),
                "bytes": int(fp.stat().st_size),
                "sha256": _sha256_file(fp),
            })
    out_manifest = {
        "pipeline": "phase38_bulk_rnaseq_pydeseq2",
        "generated_utc": ts,
        "data_provenance_class": data_provenance_class,
        "output_files_count": len(out_entries),
        "output_files": out_entries,
    }
    (out_path / "output_sha256_manifest.json").write_text(json.dumps(out_manifest, indent=2) + "\n", encoding="utf-8")
    return payload
