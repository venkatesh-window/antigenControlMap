"""Phase 25: Leakage-free NALM6 noNK Stage 2 ExpressionDecoder proof-of-concept.

Uses ONLY CROPseq_NALM6_noNK monoculture cells from data/raw/cropseq_nalm6.rds
(reusing Phase 24's streaming XDR reader — never modifies the source RDS, never uses
NK co-culture cells, never touches decoder_registry.py, inference_engine.py, or any
eligibility gate, and never claims CellGemma Stage 1 fine-tuning or surface restoration).

Evaluates a compact PyTorch ExpressionDecoder (12+1 -> [32,32,32] -> 1, 2,699 state
elements) under strict perturbation-gene-grouped leave-one-target-out CV (17 folds):
  - Control-only features come strictly from the 1,706 sgCtrl NT cells (disjoint from KOs).
  - Fold-training gene responsiveness stats use ONLY the 16 training targets (and
    leave-one-out across the remaining 15 training targets for each training row to
    prevent in-fold target memorization).
  - Held-out target p is NEVER accessed during feature construction, mean_delta_global
    computation, standardization, or model fitting.
"""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
import random
import time
from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse, stats
import torch
from torch import nn

from config.settings import AppSettings, get_settings
from src.models.phase25_expression_decoder import PHASE25_FEATURE_NAMES, Phase25ExpressionDecoder
from src.validation.phase24_nalm6_rds_audit import (
    EXPECTED_LIBRARY_GENES,
    PRIORITY_ANTIGENS_REGULATORS,
    _parse_seurat_rds,
)

MONOCULTURE_CONDITION = "CROPseq_NALM6_noNK"
CONTROL_LABEL = "Control"
KIAA0922_ALIAS = "TMEM131L"
AUTHOR_ACTIVE_5DEG_TARGETS: frozenset[str] = frozenset({"KLF16", "RFXAP", "KIAA0922", "CMIP", "CHD7"})


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _set_deterministic_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.use_deterministic_algorithms(True, warn_only=True)


def _safe_pearson(y_true: np.ndarray, y_pred: np.ndarray) -> float | None:
    """Return Pearson r only when both vectors are finite with non-zero variance."""
    fin = np.isfinite(y_true) & np.isfinite(y_pred)
    if int(fin.sum()) < 3:
        return None
    a = y_true[fin]
    b = y_pred[fin]
    if float(np.std(a)) < 1e-12 or float(np.std(b)) < 1e-12:
        return None
    r, _ = stats.pearsonr(a, b)
    return float(r) if math.isfinite(float(r)) else None


def _compute_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    mean_global: np.ndarray,
) -> dict[str, float | None]:
    diff = y_pred - y_true
    mae = float(np.mean(np.abs(diff)))
    rmse = float(np.sqrt(np.mean(diff * diff)))
    raw_r = _safe_pearson(y_true, y_pred)
    res_r = _safe_pearson(y_true - mean_global, y_pred - mean_global)
    return {
        "mae": round(mae, 6),
        "rmse": round(rmse, 6),
        "pearson_r_raw_delta": None if raw_r is None else round(raw_r, 6),
        "pearson_r_residual_delta": None if res_r is None else round(res_r, 6),
    }


def _extract_or_load_nonk_cache(settings: AppSettings) -> dict[str, Any]:
    """Extract CROPseq_NALM6_noNK-only pseudobulk statistics (cached in gitignored data/processed/phase25/)."""
    rds_path = settings.raw_data_dir / "cropseq_nalm6.rds"
    if not rds_path.exists():
        raise FileNotFoundError(f"Source RDS not found: {rds_path}")

    cache_dir = settings.processed_data_dir / "phase25"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_npz = cache_dir / "nalm6_noNK_pseudobulk_cache.npz"
    cache_meta = cache_dir / "nalm6_noNK_pseudobulk_meta.json"

    if cache_npz.exists() and cache_meta.exists():
        meta = json.loads(cache_meta.read_text(encoding="utf-8"))
        if meta.get("source_rds_bytes") == int(rds_path.stat().st_size):
            arrs = np.load(cache_npz, allow_pickle=False)
            return {"meta": meta, **{k: arrs[k] for k in arrs.files}}

    t0 = time.time()
    src_sha = _sha256_file(rds_path)
    rdr = _parse_seurat_rds(rds_path)
    if rdr.meta_data is None or rdr.rna_counts is None:
        raise RuntimeError("Failed to read @meta.data or @assays$RNA@counts from RDS.")

    meta_df = pd.DataFrame(rdr.meta_data, index=rdr.meta_row_names)
    orig = meta_df["orig.ident"].astype(str).values
    genes_col = meta_df["gene"].fillna("MISSING_NA").astype(str).values
    sgs_col = meta_df["sgrna_name"].fillna("MISSING_NA").astype(str).values

    # HARD SAFEGUARD: Keep ONLY CROPseq_NALM6_noNK monoculture cells!
    nonk_mask = (orig == MONOCULTURE_CONDITION)
    nonk_idx = np.flatnonzero(nonk_mask)
    if len(nonk_idx) == 0:
        raise RuntimeError("No CROPseq_NALM6_noNK cells found.")
    if not np.all(orig[nonk_idx] == MONOCULTURE_CONDITION):
        raise RuntimeError("Non-monoculture cell leaked into noNK selection.")

    counts_ad = rdr.rna_counts
    n_genes, n_cells_all = [int(v) for v in counts_ad["Dim"].tolist()]
    gene_names = np.asarray(counts_ad["Dimnames"][0], dtype=str)
    csc_all = sparse.csc_matrix(
        (counts_ad["x"], counts_ad["i"], counts_ad["p"]),
        shape=(n_genes, n_cells_all),
    )
    # Subset strictly to noNK monoculture columns
    csc_nonk = csc_all[:, nonk_idx].tocsc()
    del csc_all

    # Free memory from reader arrays
    rdr.rna_counts = None
    rdr.meta_data = None

    genes_nonk = genes_col[nonk_idx]
    sgs_nonk = sgs_col[nonk_idx]
    orig_nonk = orig[nonk_idx]
    assert np.all(orig_nonk == MONOCULTURE_CONDITION)
    assert int((genes_nonk == "MISSING_NA").sum()) == 0
    assert int((sgs_nonk == "MISSING_NA").sum()) == 0

    # Per-cell 10k + log1p normalization (matching Seurat LogNormalize / CellGemma convention)
    lib_sizes = np.asarray(csc_nonk.sum(axis=0)).ravel().astype(np.float64)
    if np.any(lib_sizes <= 0):
        raise ValueError("Zero-count cell found in noNK subset.")
    scale_factors = 10000.0 / lib_sizes

    # Build sparse log1p(10k * umi / lib) efficiently in-place on a CSC copy
    log_data = np.log1p(csc_nonk.data * np.repeat(scale_factors, np.diff(csc_nonk.indptr)))
    csc_log = sparse.csc_matrix((log_data, csc_nonk.indices, csc_nonk.indptr), shape=csc_nonk.shape)

    # Control-only statistics (STRICTLY from 1,706 sgCtrl.1-6 NT cells!)
    ctrl_mask = (genes_nonk == CONTROL_LABEL)
    n_ctrl = int(ctrl_mask.sum())
    if n_ctrl < 50:
        raise ValueError(f"Insufficient noNK NT control cells: {n_ctrl}")

    ctrl_log = csc_log[:, ctrl_mask].tocsr()
    ctrl_raw = csc_nonk[:, ctrl_mask].tocsr()
    ctrl_mean = np.asarray(ctrl_log.mean(axis=1)).ravel().astype(np.float64)
    # Variance: E[X^2] - E[X]^2 computed sparsely without densifying
    ctrl_sq = ctrl_log.copy()
    ctrl_sq.data = ctrl_sq.data ** 2
    ctrl_var = np.maximum(0.0, np.asarray(ctrl_sq.mean(axis=1)).ravel() - ctrl_mean ** 2)
    ctrl_std = np.sqrt(ctrl_var)
    ctrl_det = np.asarray(ctrl_raw.getnnz(axis=1)).ravel().astype(np.float64) / float(n_ctrl)
    ctrl_cv = ctrl_std / (ctrl_mean + 1e-6)
    ctrl_raw_umi_log1p = np.log1p(np.asarray(ctrl_raw.mean(axis=1)).ravel().astype(np.float64))
    ctrl_rank_pct = stats.rankdata(ctrl_mean, method="average") / float(n_genes)
    ctrl_is_zero_var = (ctrl_std < 1e-12).astype(np.float64)

    # Between-guide SD across the 6 non-targeting sgCtrl guides (technical noise floor, ctrl-only!)
    ctrl_sgs = sorted(set(sgs_nonk[ctrl_mask]))
    ctrl_sg_means = []
    for sg in ctrl_sgs:
        sm = ctrl_mask & (sgs_nonk == sg)
        ctrl_sg_means.append(np.asarray(csc_log[:, sm].mean(axis=1)).ravel().astype(np.float64))
    ctrl_sg_between_sd = np.std(np.vstack(ctrl_sg_means), axis=0, ddof=1) if len(ctrl_sg_means) >= 2 else np.zeros(n_genes)

    # Perturbation targets (17 genes strictly inside noNK)
    targets = sorted(set(genes_nonk) - {CONTROL_LABEL})
    if len(targets) != len(EXPECTED_LIBRARY_GENES) or set(targets) != set(EXPECTED_LIBRARY_GENES):
        raise ValueError(f"Unexpected target gene set: {targets}")

    delta_mat = np.zeros((len(targets), n_genes), dtype=np.float64)
    target_cell_counts = np.zeros(len(targets), dtype=np.int32)
    target_sgrna_counts = np.zeros(len(targets), dtype=np.int32)
    for ti, tgt in enumerate(targets):
        tm = (genes_nonk == tgt)
        n_t = int(tm.sum())
        if n_t < 30:
            raise ValueError(f"Insufficient cells for target {tgt}: {n_t}")
        t_mean = np.asarray(csc_log[:, tm].mean(axis=1)).ravel().astype(np.float64)
        delta_mat[ti] = t_mean - ctrl_mean
        target_cell_counts[ti] = n_t
        target_sgrna_counts[ti] = int(len(set(sgs_nonk[tm])))

    elapsed = round(time.time() - t0, 2)
    meta = {
        "source_rds_path": "data/raw/cropseq_nalm6.rds",
        "source_rds_bytes": int(rds_path.stat().st_size),
        "source_rds_sha256": src_sha,
        "condition_used": MONOCULTURE_CONDITION,
        "nk_coculture_cells_included": 0,
        "n_nonk_cells_total": int(len(nonk_idx)),
        "n_control_nt_cells": n_ctrl,
        "n_control_sgrnas": len(ctrl_sgs),
        "control_sgrnas": ctrl_sgs,
        "n_perturbed_cells": int(len(nonk_idx) - n_ctrl),
        "n_genes": n_genes,
        "normalization": "mean over cells of log1p(10000 * raw_umi / cell_total_umi)",
        "targets": targets,
        "target_cell_counts": {t: int(c) for t, c in zip(targets, target_cell_counts)},
        "target_sgrna_counts": {t: int(c) for t, c in zip(targets, target_sgrna_counts)},
        "extraction_seconds": elapsed,
    }
    np.savez_compressed(
        cache_npz,
        gene_names=gene_names,
        targets=np.asarray(targets, dtype=str),
        target_cell_counts=target_cell_counts,
        target_sgrna_counts=target_sgrna_counts,
        ctrl_mean=ctrl_mean.astype(np.float32),
        ctrl_std=ctrl_std.astype(np.float32),
        ctrl_det=ctrl_det.astype(np.float32),
        ctrl_cv=ctrl_cv.astype(np.float32),
        ctrl_raw_umi_log1p=ctrl_raw_umi_log1p.astype(np.float32),
        ctrl_rank_pct=ctrl_rank_pct.astype(np.float32),
        ctrl_is_zero_var=ctrl_is_zero_var.astype(np.float32),
        ctrl_sg_between_sd=ctrl_sg_between_sd.astype(np.float32),
        delta_mat=delta_mat.astype(np.float32),
    )
    cache_meta.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return {
        "meta": meta,
        "gene_names": gene_names,
        "targets": np.asarray(targets, dtype=str),
        "target_cell_counts": target_cell_counts,
        "target_sgrna_counts": target_sgrna_counts,
        "ctrl_mean": ctrl_mean.astype(np.float32),
        "ctrl_std": ctrl_std.astype(np.float32),
        "ctrl_det": ctrl_det.astype(np.float32),
        "ctrl_cv": ctrl_cv.astype(np.float32),
        "ctrl_raw_umi_log1p": ctrl_raw_umi_log1p.astype(np.float32),
        "ctrl_rank_pct": ctrl_rank_pct.astype(np.float32),
        "ctrl_is_zero_var": ctrl_is_zero_var.astype(np.float32),
        "ctrl_sg_between_sd": ctrl_sg_between_sd.astype(np.float32),
        "delta_mat": delta_mat.astype(np.float32),
    }


def build_fold_features_and_targets(
    *,
    ctrl_stats: dict[str, np.ndarray],
    gene_names: np.ndarray,
    targets: list[str],
    delta_mat: np.ndarray,
    held_out_idx: int,
) -> dict[str, Any]:
    """Build strictly leakage-free training/test arrays for one LOTO fold.

    CRITICAL: delta_mat[held_out_idx] is NEVER read when computing X_train, y_train,
    X_test, train_mean_delta_global, or any gene-responsiveness statistic.
    Furthermore, for each training target t != held_out, its responsiveness stats
    are computed from the remaining 15 training targets (inner leave-one-out) to
    prevent in-fold target memorization.
    """
    n_targets, n_genes = delta_mat.shape
    train_indices = [i for i in range(n_targets) if i != held_out_idx]
    assert held_out_idx not in train_indices

    # Only read training rows of delta_mat!
    d_train = delta_mat[train_indices].astype(np.float64)  # (16, G)
    fold_mean_global = d_train.mean(axis=0)  # (G,)

    ctrl_static = np.column_stack([
        ctrl_stats["ctrl_std"],
        ctrl_stats["ctrl_det"],
        ctrl_stats["ctrl_cv"],
        ctrl_stats["ctrl_raw_umi_log1p"],
        ctrl_stats["ctrl_rank_pct"],
        ctrl_stats["ctrl_is_zero_var"],
        ctrl_stats["ctrl_sg_between_sd"],
    ]).astype(np.float32)  # (G, 7)
    ctrl_scalar = ctrl_stats["ctrl_mean"].astype(np.float32)  # (G,)

    gene_to_idx = {str(g): idx for idx, g in enumerate(gene_names)}

    def _self_flag(target_gene: str) -> np.ndarray:
        arr = np.zeros(n_genes, dtype=np.float32)
        if target_gene in gene_to_idx:
            arr[gene_to_idx[target_gene]] = 1.0
        elif target_gene == "KIAA0922" and KIAA0922_ALIAS in gene_to_idx:
            arr[gene_to_idx[KIAA0922_ALIAS]] = 1.0
        return arr

    # Test features: responsiveness from all 16 training targets (zero test info!)
    test_mean = d_train.mean(axis=0).astype(np.float32)
    test_sd = d_train.std(axis=0, ddof=1).astype(np.float32)
    test_abs = np.abs(d_train).mean(axis=0).astype(np.float32)
    test_pos = (d_train > 0).mean(axis=0).astype(np.float32)
    x_test = np.column_stack([
        ctrl_static, test_mean, test_sd, test_abs, test_pos, _self_flag(targets[held_out_idx]),
    ]).astype(np.float32)

    # Training rows: inner leave-one-out responsiveness over the other 15 training targets!
    sum_d = d_train.sum(axis=0)
    sum_d2 = (d_train ** 2).sum(axis=0)
    sum_abs = np.abs(d_train).sum(axis=0)
    sum_pos = (d_train > 0).astype(np.float64).sum(axis=0)
    k = float(len(train_indices) - 1)  # 15

    x_tr_list = []
    c_tr_list = []
    y_res_list = []
    for pos, ti in enumerate(train_indices):
        row = d_train[pos]
        mu_i = (sum_d - row) / k
        var_i = np.maximum(0.0, ((sum_d2 - row ** 2) - k * (mu_i ** 2)) / max(k - 1.0, 1.0))
        sd_i = np.sqrt(var_i)
        abs_i = (sum_abs - np.abs(row)) / k
        frac_i = (sum_pos - (row > 0).astype(np.float64)) / k
        x_i = np.column_stack([
            ctrl_static,
            mu_i.astype(np.float32),
            sd_i.astype(np.float32),
            abs_i.astype(np.float32),
            frac_i.astype(np.float32),
            _self_flag(targets[ti]),
        ]).astype(np.float32)
        x_tr_list.append(x_i)
        c_tr_list.append(ctrl_scalar)
        # Residual target relative to inner-LOO mean_delta (matches test target formulation)
        y_res_list.append((row - mu_i).astype(np.float32))

    return {
        "train_targets": [targets[i] for i in train_indices],
        "test_target": targets[held_out_idx],
        "fold_mean_global": fold_mean_global.astype(np.float32),
        "x_train": np.vstack(x_tr_list),
        "ctrl_train": np.concatenate(c_tr_list),
        "y_res_train": np.concatenate(y_res_list),
        "x_test": x_test,
        "ctrl_test": ctrl_scalar,
    }


def run_phase25_stage2_poc(
    *,
    settings: AppSettings | None = None,
    seed: int = 42,
    epochs: int = 8,
    batch_size: int = 8192,
    lr: float = 1e-3,
    weight_decay: float = 1e-2,
) -> dict[str, Any]:
    """Run strict 17-fold LOTO CV for the isolated NALM6 noNK Stage 2 ExpressionDecoder POC."""
    cfg = settings or get_settings()
    _set_deterministic_seed(seed)
    t_start = time.time()

    bundle = _extract_or_load_nonk_cache(cfg)
    meta = bundle["meta"]
    gene_names = bundle["gene_names"]
    targets = [str(t) for t in bundle["targets"].tolist()]
    delta_mat = bundle["delta_mat"]
    ctrl_stats = {k: bundle[k] for k in ("ctrl_mean", "ctrl_std", "ctrl_det", "ctrl_cv", "ctrl_raw_umi_log1p", "ctrl_rank_pct", "ctrl_is_zero_var", "ctrl_sg_between_sd")}

    n_genes = len(gene_names)
    expressed_mask = (bundle["ctrl_mean"] >= 0.05)
    prio_mask = np.isin(gene_names, list(PRIORITY_ANTIGENS_REGULATORS))
    n_expressed = int(expressed_mask.sum())
    n_prio = int(prio_mask.sum())

    # Sanity check group sizes before modeling
    if meta["n_control_nt_cells"] < 50 or min(meta["target_cell_counts"].values()) < 30:
        raise RuntimeError("Insufficient control or target group size.")

    per_target_rows: list[dict[str, Any]] = []
    param_count = None
    gene_to_idx = {str(g): i for i, g in enumerate(gene_names)}

    for fold_idx, tgt in enumerate(targets):
        fold_seed = seed + fold_idx
        _set_deterministic_seed(fold_seed)

        fold_data = build_fold_features_and_targets(
            ctrl_stats=ctrl_stats,
            gene_names=gene_names,
            targets=targets,
            delta_mat=delta_mat,
            held_out_idx=fold_idx,
        )
        # Held-out target ground truth accessed ONLY for evaluation below!
        y_true = delta_mat[fold_idx].astype(np.float64)
        mean_glob = fold_data["fold_mean_global"].astype(np.float64)

        x_tr = torch.from_numpy(fold_data["x_train"])
        c_tr = torch.from_numpy(fold_data["ctrl_train"])
        y_tr = torch.from_numpy(fold_data["y_res_train"])

        model = Phase25ExpressionDecoder(input_dim=len(PHASE25_FEATURE_NAMES), hidden_dims=(32, 32, 32))
        if param_count is None:
            param_count = model.state_element_count()
        opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
        loss_fn = nn.MSELoss()

        n_samples = x_tr.shape[0]
        gen = torch.Generator().manual_seed(fold_seed)
        final_loss = float("nan")
        model.train()
        for _ep in range(epochs):
            perm = torch.randperm(n_samples, generator=gen)
            ep_loss_sum = 0.0
            ep_batches = 0
            for s in range(0, n_samples, batch_size):
                idx = perm[s : s + batch_size]
                if len(idx) < 2:
                    continue
                opt.zero_grad()
                pred_res = model(x_tr[idx], c_tr[idx])
                loss = loss_fn(pred_res, y_tr[idx])
                loss.backward()
                opt.step()
                ep_loss_sum += float(loss.item())
                ep_batches += 1
            final_loss = ep_loss_sum / max(ep_batches, 1)

        model.eval()
        with torch.no_grad():
            res_pred = model(
                torch.from_numpy(fold_data["x_test"]),
                torch.from_numpy(fold_data["ctrl_test"]),
            ).numpy().astype(np.float64)

        if not np.all(np.isfinite(res_pred)):
            raise RuntimeError(f"Non-finite predictions in fold {tgt}")

        pred_zero = np.zeros(n_genes, dtype=np.float64)
        pred_glob = mean_glob
        pred_dec = mean_glob + res_pred

        # Self-target index check
        self_sym = KIAA0922_ALIAS if tgt == "KIAA0922" else tgt
        s_idx = gene_to_idx.get(self_sym)

        m_zero_all = _compute_metrics(y_true, pred_zero, mean_glob)
        m_glob_all = _compute_metrics(y_true, pred_glob, mean_glob)
        m_dec_all = _compute_metrics(y_true, pred_dec, mean_glob)

        m_zero_exp = _compute_metrics(y_true[expressed_mask], pred_zero[expressed_mask], mean_glob[expressed_mask])
        m_glob_exp = _compute_metrics(y_true[expressed_mask], pred_glob[expressed_mask], mean_glob[expressed_mask])
        m_dec_exp = _compute_metrics(y_true[expressed_mask], pred_dec[expressed_mask], mean_glob[expressed_mask])

        m_zero_prio = _compute_metrics(y_true[prio_mask], pred_zero[prio_mask], mean_glob[prio_mask])
        m_glob_prio = _compute_metrics(y_true[prio_mask], pred_glob[prio_mask], mean_glob[prio_mask])
        m_dec_prio = _compute_metrics(y_true[prio_mask], pred_dec[prio_mask], mean_glob[prio_mask])

        beats_zero_rmse = m_dec_all["rmse"] < m_zero_all["rmse"]
        beats_glob_rmse = m_dec_all["rmse"] < m_glob_all["rmse"]
        beats_glob_mae = m_dec_all["mae"] < m_glob_all["mae"]

        per_target_rows.append({
            "fold": fold_idx + 1,
            "held_out_target": tgt,
            "n_target_cells_noNK": int(meta["target_cell_counts"][tgt]),
            "n_sgrnas": int(meta["target_sgrna_counts"][tgt]),
            "author_ge5_deg_phenotype": tgt in AUTHOR_ACTIVE_5DEG_TARGETS,
            "final_train_mse": round(final_loss, 8),
            "true_delta_sd_all": round(float(np.std(y_true)), 6),
            "zero_mae_all": m_zero_all["mae"],
            "zero_rmse_all": m_zero_all["rmse"],
            "global_mean_mae_all": m_glob_all["mae"],
            "global_mean_rmse_all": m_glob_all["rmse"],
            "global_mean_pearson_r_raw_all": m_glob_all["pearson_r_raw_delta"],
            "decoder_mae_all": m_dec_all["mae"],
            "decoder_rmse_all": m_dec_all["rmse"],
            "decoder_pearson_r_raw_all": m_dec_all["pearson_r_raw_delta"],
            "decoder_pearson_r_residual_all": m_dec_all["pearson_r_residual_delta"],
            "delta_rmse_dec_minus_global_all": round(float(m_dec_all["rmse"] - m_glob_all["rmse"]), 6),
            "delta_mae_dec_minus_global_all": round(float(m_dec_all["mae"] - m_glob_all["mae"]), 6),
            "zero_rmse_expressed": m_zero_exp["rmse"],
            "global_mean_rmse_expressed": m_glob_exp["rmse"],
            "decoder_rmse_expressed": m_dec_exp["rmse"],
            "global_mean_pearson_r_raw_expressed": m_glob_exp["pearson_r_raw_delta"],
            "decoder_pearson_r_raw_expressed": m_dec_exp["pearson_r_raw_delta"],
            "decoder_pearson_r_residual_expressed": m_dec_exp["pearson_r_residual_delta"],
            "zero_rmse_priority17": m_zero_prio["rmse"],
            "global_mean_rmse_priority17": m_glob_prio["rmse"],
            "decoder_rmse_priority17": m_dec_prio["rmse"],
            "beats_zero_rmse_all": beats_zero_rmse,
            "beats_global_rmse_all": beats_glob_rmse,
            "beats_global_mae_all": beats_glob_mae,
            "self_gene_true_delta": None if s_idx is None else round(float(y_true[s_idx]), 6),
            "self_gene_global_mean_pred": None if s_idx is None else round(float(mean_glob[s_idx]), 6),
            "self_gene_decoder_pred": None if s_idx is None else round(float(pred_dec[s_idx]), 6),
        })

    df = pd.DataFrame(per_target_rows)
    out_dir = cfg.reports_dir / "phase25"
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / "phase25_per_target_results.csv"
    df.to_csv(csv_path, index=False)

    def _agg(col: str) -> float | None:
        s = pd.to_numeric(df[col], errors="coerce").dropna()
        return None if s.empty else round(float(s.mean()), 6)

    def _paired_wilcox(a_col: str, b_col: str) -> dict[str, Any]:
        a = df[a_col].astype(float).values
        b = df[b_col].astype(float).values
        diff = a - b
        if np.allclose(diff, 0.0):
            return {"n_pairs": len(diff), "median_diff": 0.0, "wilcoxon_p": 1.0}
        res = stats.wilcoxon(diff, zero_method="wilcox", alternative="two-sided")
        return {"n_pairs": len(diff), "mean_diff": round(float(diff.mean()), 6), "median_diff": round(float(np.median(diff)), 6), "wilcoxon_p": float(res.pvalue)}

    summary_metrics = {
        "n_folds": len(df),
        "n_genes_all": n_genes,
        "n_genes_expressed_ctrl_ge_0_05": n_expressed,
        "n_genes_priority_panel": n_prio,
        "model_state_elements": param_count,
        "all_genes_mean": {
            "zero_mae": _agg("zero_mae_all"),
            "zero_rmse": _agg("zero_rmse_all"),
            "global_mean_mae": _agg("global_mean_mae_all"),
            "global_mean_rmse": _agg("global_mean_rmse_all"),
            "global_mean_pearson_r_raw": _agg("global_mean_pearson_r_raw_all"),
            "decoder_mae": _agg("decoder_mae_all"),
            "decoder_rmse": _agg("decoder_rmse_all"),
            "decoder_pearson_r_raw": _agg("decoder_pearson_r_raw_all"),
            "decoder_pearson_r_residual": _agg("decoder_pearson_r_residual_all"),
            "folds_decoder_beats_zero_rmse": int(df["beats_zero_rmse_all"].sum()),
            "folds_decoder_beats_global_rmse": int(df["beats_global_rmse_all"].sum()),
            "folds_decoder_beats_global_mae": int(df["beats_global_mae_all"].sum()),
        },
        "expressed_genes_mean": {
            "zero_rmse": _agg("zero_rmse_expressed"),
            "global_mean_rmse": _agg("global_mean_rmse_expressed"),
            "global_mean_pearson_r_raw": _agg("global_mean_pearson_r_raw_expressed"),
            "decoder_rmse": _agg("decoder_rmse_expressed"),
            "decoder_pearson_r_raw": _agg("decoder_pearson_r_raw_expressed"),
            "decoder_pearson_r_residual": _agg("decoder_pearson_r_residual_expressed"),
        },
        "priority17_mean": {
            "zero_rmse": _agg("zero_rmse_priority17"),
            "global_mean_rmse": _agg("global_mean_rmse_priority17"),
            "decoder_rmse": _agg("decoder_rmse_priority17"),
        },
        "paired_tests_all_genes": {
            "decoder_minus_zero_rmse": _paired_wilcox("decoder_rmse_all", "zero_rmse_all"),
            "decoder_minus_global_rmse": _paired_wilcox("decoder_rmse_all", "global_mean_rmse_all"),
            "decoder_minus_global_mae": _paired_wilcox("decoder_mae_all", "global_mean_mae_all"),
        },
        "active5_vs_other12_decoder_rmse_diff": {
            "active5_mean_dec_minus_glob_rmse": round(float(df[df["author_ge5_deg_phenotype"]]["delta_rmse_dec_minus_global_all"].mean()), 6),
            "other12_mean_dec_minus_glob_rmse": round(float(df[~df["author_ge5_deg_phenotype"]]["delta_rmse_dec_minus_global_all"].mean()), 6),
            "active5_mean_res_r": _agg("decoder_pearson_r_residual_all") if df[df["author_ge5_deg_phenotype"]].empty else (
                None if df[df["author_ge5_deg_phenotype"]]["decoder_pearson_r_residual_all"].dropna().empty
                else round(float(df[df["author_ge5_deg_phenotype"]]["decoder_pearson_r_residual_all"].dropna().mean()), 6)
            ),
        },
        "best_3_targets_by_decoder_minus_global_rmse": df.sort_values("delta_rmse_dec_minus_global_all")[["held_out_target", "delta_rmse_dec_minus_global_all", "decoder_pearson_r_raw_all", "decoder_pearson_r_residual_all"]].head(3).to_dict(orient="records"),
        "worst_3_targets_by_decoder_minus_global_rmse": df.sort_values("delta_rmse_dec_minus_global_all", ascending=False)[["held_out_target", "delta_rmse_dec_minus_global_all", "decoder_pearson_r_raw_all", "decoder_pearson_r_residual_all"]].head(3).to_dict(orient="records"),
        "outperforms_zero_baseline_mean_rmse": bool(_agg("decoder_rmse_all") < _agg("zero_rmse_all")),
        "outperforms_global_mean_baseline_mean_rmse": bool(_agg("decoder_rmse_all") < _agg("global_mean_rmse_all")),
        "outperforms_global_mean_baseline_mean_mae": bool(_agg("decoder_mae_all") < _agg("global_mean_mae_all")),
        "runtime_seconds": round(time.time() - t_start, 2),
    }

    metrics_path = out_dir / "phase25_metrics.json"
    metrics_path.write_text(json.dumps(summary_metrics, indent=2) + "\n", encoding="utf-8")

    # Build phase25_methodology.md
    a_m = summary_metrics["all_genes_mean"]
    e_m = summary_metrics["expressed_genes_mean"]
    p_m = summary_metrics["priority17_mean"]
    pt = summary_metrics["paired_tests_all_genes"]

    tbl_lines = [
        "| Fold | Target | `n` cells | `>=5 DEG` | Zero RMSE | Global-Mean RMSE | Decoder RMSE | `Dec - Glob` RMSE | Glob `r_raw` | Dec `r_raw` | Dec `r_res` |",
        "| ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for _, r in df.iterrows():
        fmt = lambda v: "NaN" if (v is None or (isinstance(v, float) and not math.isfinite(v))) else f"{v:.4f}"
        tbl_lines.append(
            f"| {int(r['fold'])} | `{r['held_out_target']}` | {int(r['n_target_cells_noNK'])} | {r['author_ge5_deg_phenotype']} "
            f"| {fmt(r['zero_rmse_all'])} | {fmt(r['global_mean_rmse_all'])} | {fmt(r['decoder_rmse_all'])} "
            f"| {r['delta_rmse_dec_minus_global_all']:+.5f} | {fmt(r['global_mean_pearson_r_raw_all'])} "
            f"| {fmt(r['decoder_pearson_r_raw_all'])} | {fmt(r['decoder_pearson_r_residual_all'])} |"
        )

    meth_md = f"""# Phase 25: Leakage-Free `NALM6` `noNK` Stage 2 `ExpressionDecoder` POC

> [!IMPORTANT]
> **STRICT SCIENTIFIC SCOPE:** Isolated CPU proof-of-concept using **`CROPseq_NALM6_noNK` monoculture cells ONLY** (`13,881` cells: `1,706` `Control` NT + `12,175` perturbed across `17` NK-evasion target genes; **`0` NK co-culture cells**). **NOT** generalizable B-ALL performance, **NOT** surface antigen restoration, **NOT** CellGemma Stage 1 fine-tuning, and **zero** changes to `decoder_registry.py`, `inference_engine.py`, or eligibility gates.

- **Generated UTC:** `{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}`
- **Source RDS (unmodified):** `data/raw/cropseq_nalm6.rds` (`SHA-256: {meta['source_rds_sha256']}`)
- **Model:** [phase25_expression_decoder.py](file:///c:/Users/gsven/antigenControlMap/src/models/phase25_expression_decoder.py) (`12` features + `1` `ctrl` scalar = `13` inputs → `bn0` + `bn` → `[32, 32, 32]` ReLU → `1`; **`{param_count}`** total state elements)
- **Hyperparameters:** `seed={seed}` (per fold `seed + fold_idx`), `epochs={epochs}`, `batch_size={batch_size}`, `AdamW(lr={lr}, weight_decay={weight_decay})`, `MSELoss` on residual `y - mean_delta_global`, CPU PyTorch `{torch.__version__}` (`{summary_metrics['runtime_seconds']}s`)
- **Normalization:** `mean over cells of log1p(10,000 * raw_umi / cell_total_umi)`

---

## 1. Feature Representation (`12` Leakage-Free Features + `1` Control Scalar)

Because live Stage 1 CellGemma (`Gemma4ForCausalLM`) `+GENE`/`-GENE` residual tokens are unavailable locally without GPU/fine-tuning, this POC deliberately uses **only strictly perturbation-agnostic, control-only, or fold-training-only features** (zero held-out target information!):

1. **NT Control-only (`sgCtrl.1–6`, `n=1,706`, disjoint from all `17` KO targets):** `ctrl_std_10k_log1p`, `ctrl_det_rate`, `ctrl_cv`, `ctrl_log1p_raw_umi_mean`, `ctrl_rank_pct`, `ctrl_is_zero_var`, `ctrl_sg_between_guide_sd` (+ separate `ctrl_mean_10k_log1p` scalar as input #13).
2. **Fold-training-only gene responsiveness (inner leave-one-out over `15` other training genes for each training row; all `16` training genes for the held-out test target):** `train_mean_delta_g`, `train_sd_delta_g`, `train_mean_abs_delta_g`, `train_frac_pos_g`.
3. **Known intervention indicator:** `is_self_target_gene` (`1.0` if gene equals knocked-out target symbol, mapping `KIAA0922 -> TMEM131L`).

---

## 2. Aggregate 17-Fold Gene-Grouped LOTO CV Results

| Subset | Zero-Delta RMSE | Global-Mean RMSE | Decoder RMSE | Zero MAE | Global-Mean MAE | Decoder MAE | Glob `r_raw` | Dec `r_raw` | Dec `r_res` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **All `21,501` genes** | `{a_m['zero_rmse']}` | `{a_m['global_mean_rmse']}` | `{a_m['decoder_rmse']}` | `{a_m['zero_mae']}` | `{a_m['global_mean_mae']}` | `{a_m['decoder_mae']}` | `{a_m['global_mean_pearson_r_raw']}` | `{a_m['decoder_pearson_r_raw']}` | `{a_m['decoder_pearson_r_residual']}` |
| **Expressed (`ctrl>=0.05`, `{n_expressed}` genes)** | `{e_m['zero_rmse']}` | `{e_m['global_mean_rmse']}` | `{e_m['decoder_rmse']}` | — | — | — | `{e_m['global_mean_pearson_r_raw']}` | `{e_m['decoder_pearson_r_raw']}` | `{e_m['decoder_pearson_r_residual']}` |
| **Priority panel (`{n_prio}` genes)** | `{p_m['zero_rmse']}` | `{p_m['global_mean_rmse']}` | `{p_m['decoder_rmse']}` | — | — | — | — | — | — |

- **Folds where Decoder beats Zero-Delta RMSE:** **`{a_m['folds_decoder_beats_zero_rmse']} / 17`** (paired Wilcoxon `p={pt['decoder_minus_zero_rmse']['wilcoxon_p']:.4g}`, mean diff `{pt['decoder_minus_zero_rmse']['mean_diff']:+.6f}`)
- **Folds where Decoder beats Global-Mean RMSE:** **`{a_m['folds_decoder_beats_global_rmse']} / 17`** (paired Wilcoxon `p={pt['decoder_minus_global_rmse']['wilcoxon_p']:.4g}`, mean diff `{pt['decoder_minus_global_rmse']['mean_diff']:+.6f}`)
- **Folds where Decoder beats Global-Mean MAE:** **`{a_m['folds_decoder_beats_global_mae']} / 17`** (paired Wilcoxon `p={pt['decoder_minus_global_mae']['wilcoxon_p']:.4g}`, mean diff `{pt['decoder_minus_global_mae']['mean_diff']:+.6f}`)
- *Note on undefined correlations:* Zero-delta raw Pearson `r` and Global-Mean residual Pearson `r` are mathematically undefined (`NaN`/`None`) because those predictions are constant vectors; never replaced with `0`.

---

## 3. Per-Target Leave-One-Target-Out Results (`17` Folds)

{chr(10).join(tbl_lines)}

---

## 4. Honest Scientific Interpretation & Limitations

1. **Lack of biological replication:** `CROPseq_NALM6_noNK` comes from **one single pooled 10x lane** (`n = 1` biological replicate). Neither individual cells (`13,881`) nor multiple sgRNAs (`3` guides/gene) constitute independent biological replicates.
2. **Stage 2 without Stage 1 perturbation signals:** Without genuine Stage 1 `+GENE`/`-GENE` residual tokens (or rich perturbation embeddings), the residual `ExpressionDecoder` can only learn generic shrinkage / `is_self_target_gene` depletion effects — so residual Pearson `r_res` honestly diagnoses whether perturbation-specific generalization occurred beyond the shared global mean shift.
3. **Narrow target universe:** `17` NK-evasion genes only (`SPPL3` present; `PAX5`, `EBF1`, `ZNF143`, `NUDT21`, `SRSF3`, `ZNF217` absent as perturbations); only `5 / 17` (`KLF16`, `RFXAP`, `KIAA0922`, `CMIP`, `CHD7`) showed `>=5` DEGs in the original study.
4. **RNA-only:** No protein or cell-surface flow-cytometry validation; RNA predictions never prove surface-antigen restoration.
5. **Next minimum step toward genuine CellGemma integration:** Generate genuine Stage 1 `+GENE`/`-GENE` predictions on the `17` `NALM6` KOs (in a free Kaggle GPU `T4 x2` run of `google/cellgemma-e4b`) and test whether adding **Stage 1 tokens** lifts `r_res` above the Stage 2-only baseline here — keeping `decoder_registry.py` and the B-ALL eligibility gate unchanged until a much larger, biologically replicated B-ALL perturbation screen is available.
"""
    md_path = out_dir / "phase25_methodology.md"
    md_path.write_text(meth_md, encoding="utf-8")

    prov = {
        "phase": "phase25_stage2_expression_decoder_poc",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "python_version": platform.python_version(),
        "torch_version": torch.__version__,
        "os": platform.platform(),
        "device": "cpu",
        "seed": seed,
        "hyperparameters": {"epochs": epochs, "batch_size": batch_size, "lr": lr, "weight_decay": weight_decay, "loss": "MSELoss_on_residual", "hidden_dims": [32, 32, 32], "input_dim": 12},
        "feature_names": list(PHASE25_FEATURE_NAMES),
        "data_source_meta": meta,
        "leakage_safeguards": {
            "only_condition_used": MONOCULTURE_CONDITION,
            "nk_coculture_cells_included": 0,
            "held_out_target_excluded_from_mean_delta_global": True,
            "held_out_target_excluded_from_responsiveness_features": True,
            "inner_loo_used_for_training_responsiveness_features": True,
            "control_nt_cells_disjoint_from_targets": True,
        },
        "scientific_boundaries": {
            "decoder_registry_modified": False,
            "inference_engine_modified": False,
            "eligibility_gates_modified": False,
            "source_rds_modified": False,
            "cellgemma_finetuned": False,
            "surface_restoration_claimed": False,
            "generalizable_ball_performance_claimed": False,
            "biological_replication_claimed": False,
        },
        "outputs_sha256": {
            "phase25_methodology.md": hashlib.sha256(md_path.read_bytes()).hexdigest(),
            "phase25_metrics.json": hashlib.sha256(metrics_path.read_bytes()).hexdigest(),
            "phase25_per_target_results.csv": hashlib.sha256(csv_path.read_bytes()).hexdigest(),
        },
    }
    prov_path = out_dir / "phase25_provenance.json"
    prov_path.write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")

    return {
        "metrics": summary_metrics,
        "per_target_df": df,
        "methodology_md": str(md_path),
        "metrics_json": str(metrics_path),
        "per_target_csv": str(csv_path),
        "provenance_json": str(prov_path),
    }


def main() -> int:
    res = run_phase25_stage2_poc()
    print(json.dumps(res["metrics"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
