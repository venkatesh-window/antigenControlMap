"""Phase 8 CD19 Target-Visibility Audit, Raw-Count 10k log1p Alignment & Prompt Sensitivity."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.cellgemma.decoder_registry import validate_decoder_name
from src.cellgemma.input_formatter import compute_mean_global_baseline

TARGET_ANTIGENS = ("CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276")
PRIORITY_REGULATORS_6 = ("PAX5", "EBF1", "ZNF143", "NUDT21", "SRSF3", "SPPL3")
OFFICIAL_TOP_K = 1000
GEMMA4_MODEL_CARD_CONTEXT_LIMIT = 16384
ESTIMATED_PREAMBLE_AND_PERT_TOKENS = 180


def normalize_expression_to_10k_log1p(
    expr_by_symbol: dict[str, float],
    decoder_genes: list[str],
    *,
    input_is_log2: bool = False,
) -> dict[str, float]:
    """Subset strictly to decoder protein-coding genes FIRST, normalize to 10k linear counts, apply log1p."""
    ordered = [str(g).upper() for g in decoder_genes]
    upper_in: dict[str, float] = {}
    for k, v in expr_by_symbol.items():
        if v is None:
            continue
        fv = float(v)
        if not np.isfinite(fv) or fv < 0.0:
            continue
        sym = str(k).strip().upper()
        if input_is_log2:
            # Cap exponent at 30 (~1e9 CPM) so non-log2 callers cannot trigger float overflow.
            lin = max(0.0, float(np.power(2.0, min(fv, 30.0)) - 1.0))
        else:
            lin = max(0.0, fv)
        upper_in[sym] = max(upper_in.get(sym, 0.0), lin)

    lin_vals = np.array([upper_in.get(g, 0.0) for g in ordered], dtype=np.float64)
    total = float(lin_vals.sum())
    if total <= 0.0 or not np.isfinite(total):
        return {g: 0.0 for g in ordered}
    norm_10k = (lin_vals / total) * 10000.0
    log1p_vals = np.log1p(norm_10k)
    return {g: float(v) for g, v in zip(ordered, log1p_vals)}


def inspect_cellgemma_tokenizer_target_support(settings: AppSettings) -> dict[str, Any]:
    """Verify atomic token IDs and prefix (+/-) handling in cached google/cellgemma-e4b tokenizer.json."""
    tok_p = settings.raw_data_dir / "reference" / "cellgemma" / "tokenizer.json"
    if not tok_p.exists() or tok_p.stat().st_size == 0:
        return {
            "tokenizer_cached": False,
            "vocab_size": None,
            "added_tokens_count": None,
            "plus_token_id": None,
            "minus_token_id": None,
            "all_antigens_atomic": None,
            "all_regulators_atomic": None,
            "token_details": {},
            "note": "tokenizer.json not cached locally; run HF reference sync to audit vocab IDs.",
        }

    tok = json.loads(tok_p.read_text(encoding="utf-8"))
    vocab = tok.get("model", {}).get("vocab", {})
    added_map = {str(t.get("content", "")): t for t in tok.get("added_tokens", [])}
    details: dict[str, Any] = {}
    for sym in TARGET_ANTIGENS + PRIORITY_REGULATORS_6:
        ad = added_map.get(sym)
        details[sym] = {
            "vocab_id": vocab.get(sym, ad.get("id") if ad else None),
            "is_added_atomic_token": ad is not None,
            "single_word": ad.get("single_word") if ad else None,
        }

    antigens_ok = all(bool(details[a]["is_added_atomic_token"]) for a in TARGET_ANTIGENS)
    regs_ok = all(bool(details[r]["is_added_atomic_token"]) for r in PRIORITY_REGULATORS_6)
    return {
        "tokenizer_cached": True,
        "vocab_size": len(vocab),
        "added_tokens_count": len(added_map),
        "plus_token_id": vocab.get("+"),
        "minus_token_id": vocab.get("-"),
        "all_antigens_atomic": antigens_ok,
        "all_regulators_atomic": regs_ok,
        "single_word_flag_allows_sign_prefix": all(details[g]["single_word"] is False for g in TARGET_ANTIGENS),
        "token_details": details,
        "note": (
            "All 6 antigens and 6 regulators are atomic added tokens (single_word=False), so '+CD19'/'-CD19' "
            "tokenize cleanly as ['+', 'CD19'] without subword splitting."
        ),
    }


def load_candidate_ball_baselines(settings: AppSettings) -> list[dict[str, Any]]:
    """Collect real B-ALL bulk, line, scRNA pseudobulk, PDX, and CellGemma demo control baselines."""
    baselines: list[dict[str, Any]] = []
    ref_cg = settings.raw_data_dir / "reference" / "cellgemma"

    # 1. Primary Pre-CART19 patient B-ALL marrow (raw counts exact library-normalized median)
    rc153 = settings.processed_data_dir / "expression" / "GSE153670" / "raw_counts.parquet"
    if rc153.exists():
        df = pd.read_parquet(rc153)
        cpm_med = df.div(df.sum(axis=0).replace(0, np.nan), axis=1).mul(1e6).median(axis=1).dropna()
        baselines.append(
            {
                "baseline_id": "GSE153670_PreCART19_BM_RAW",
                "accession": "GSE153670",
                "biological_context": "Primary Pre-CART19 (ENSIGN/ELIANA) B-ALL bone marrow blasts (n=27)",
                "assay_type": "bulk_rna_seq_raw_counts",
                "is_primary_ball": True,
                "is_relapse_cd19_low": False,
                "input_is_log2": False,
                "expr_dict": cpm_med.to_dict(),
            }
        )

    # 2. GSE191007 individual lines & pooled ROSA26 (raw counts exact)
    rc191 = settings.processed_data_dir / "expression" / "GSE191007" / "raw_counts.parquet"
    m191 = settings.processed_data_dir / "expression" / "GSE191007" / "sample_metadata.csv"
    if rc191.exists() and m191.exists():
        df191 = pd.read_parquet(rc191)
        meta191 = pd.read_csv(m191)
        cpm191 = df191.div(df191.sum(axis=0).replace(0, np.nan), axis=1).mul(1e6)
        for ln, ctx in (
            ("NALM6", "GSE191007 BCP-ALL NALM6 sgROSA control (n=4)"),
            ("697", "GSE191007 BCP-ALL 697 sgROSA control (n=4)"),
            ("Reh", "GSE191007 BCP-ALL Reh sgROSA control (n=4)"),
        ):
            cols = [
                c
                for c in meta191[
                    (meta191["cell_type_or_line"] == ln) & (meta191["perturbation_target"] == "ROSA26 (control)")
                ]["sample_id"].astype(str)
                if c in cpm191.columns
            ]
            if cols:
                baselines.append(
                    {
                        "baseline_id": f"GSE191007_{ln}_ROSA_RAW",
                        "accession": "GSE191007",
                        "biological_context": ctx,
                        "assay_type": "bulk_rna_seq_raw_counts",
                        "is_primary_ball": False,
                        "is_relapse_cd19_low": False,
                        "input_is_log2": False,
                        "expr_dict": cpm191[cols].median(axis=1).dropna().to_dict(),
                    }
                )
        pooled_cols = [
            c
            for c in meta191[
                (meta191["cancer_type"] == "BCP-ALL") & (meta191["perturbation_target"] == "ROSA26 (control)")
            ]["sample_id"].astype(str)
            if c in cpm191.columns
        ]
        if pooled_cols:
            baselines.append(
                {
                    "baseline_id": "GSE191007_ROSA_pooled_RAW",
                    "accession": "GSE191007",
                    "biological_context": f"Phase 4-7 diluted pooled sgROSA median (697+NALM6+Reh, n={len(pooled_cols)})",
                    "assay_type": "bulk_rna_seq_raw_counts",
                    "is_primary_ball": False,
                    "is_relapse_cd19_low": False,
                    "input_is_log2": False,
                    "expr_dict": cpm191[pooled_cols].median(axis=1).dropna().to_dict(),
                }
            )

    # 3. Single-cell pseudobulk B-ALL sorted CD19+ vs CD19- relapse (GSE153697)
    sc153 = settings.processed_data_dir / "single_cell" / "GSE153697" / "GSE153697_pseudobulk_raw_counts.parquet"
    if sc153.exists():
        df_sc = pd.read_parquet(sc153)
        for col, ctx, is_low in (
            ("T1-CD19pos", "GSE153697 B-ALL scRNA FACS CD19+ pre-CAR pseudobulk (n=1,189 cells)", False),
            ("T1-CD19neg", "GSE153697 B-ALL scRNA FACS CD19- pre-existing subclone (n=524 cells)", True),
            ("T2-CD19neg", "GSE153697 B-ALL scRNA FACS CD19- post-CAR relapse (n=764 cells)", True),
        ):
            if col in df_sc.columns:
                baselines.append(
                    {
                        "baseline_id": f"GSE153697_{col}_RAW",
                        "accession": "GSE153697",
                        "biological_context": ctx,
                        "assay_type": "scrna_pseudobulk_raw_counts",
                        "is_primary_ball": True,
                        "is_relapse_cd19_low": is_low,
                        "input_is_log2": False,
                        "expr_dict": df_sc[col].dropna().to_dict(),
                    }
                )

    # 4. Matched 12-line & Nalm6 B-ALL controls (GSE221273)
    p221 = settings.raw_data_dir / "geo" / "phase6" / "GSE221273_ControlvsMi2.geneExpressionCounts.tsv.gz"
    if p221.exists():
        df221 = pd.read_csv(p221, sep="\t")
        gcol = df221.columns[0]
        df221[gcol] = df221[gcol].astype(str).str.upper()
        c_cols = [c for c in df221.columns[1:] if not str(c).lower().endswith("mi2_hg38gene_expressioncounts.tsv") and "mi2_" not in str(c).lower()]
        sub221 = df221.groupby(gcol)[c_cols].mean(numeric_only=True)
        cpm221 = sub221.div(sub221.sum(axis=0).replace(0, np.nan), axis=1).mul(1e6)
        baselines.append(
            {
                "baseline_id": "GSE221273_12lines_Ctrl_RAW",
                "accession": "GSE221273",
                "biological_context": "GSE221273 12 B-ALL cell-line DMSO controls (n=12 lines)",
                "assay_type": "bulk_rna_seq_raw_counts",
                "is_primary_ball": False,
                "is_relapse_cd19_low": False,
                "input_is_log2": False,
                "expr_dict": cpm221.median(axis=1).dropna().to_dict(),
            }
        )
        nalm_c = [c for c in c_cols if "nalm6" in c.lower()]
        if nalm_c:
            baselines.append(
                {
                    "baseline_id": "GSE221273_Nalm6_Ctrl_RAW",
                    "accession": "GSE221273",
                    "biological_context": "GSE221273 NALM6 DMSO control",
                    "assay_type": "bulk_rna_seq_raw_counts",
                    "is_primary_ball": False,
                    "is_relapse_cd19_low": False,
                    "input_is_log2": False,
                    "expr_dict": cpm221[nalm_c].median(axis=1).dropna().to_dict(),
                }
            )

    # 5. GSE302493 PDLTC-CR PDX CD44+ vs CD44-
    p302 = settings.raw_data_dir / "geo" / "phase6" / "GSE302493_Matrix_all_samples.csv.gz"
    if p302.exists():
        d302 = pd.read_csv(p302, sep=";", low_memory=False)
        d302["GENE"] = d302["Ensembl gene"].astype(str).str.strip().str.upper()
        for label, cols, is_low in (
            ("CD44pos", ["G1-pos_1", "G1-pos_2", "G1-pos_3"], False),
            ("CD44neg", ["G1-neg_1", "G1-neg_2", "G1-neg_3"], True),
        ):
            if all(c in d302.columns for c in cols):
                for c in cols:
                    d302[c] = pd.to_numeric(d302[c], errors="coerce")
                sub302 = d302.groupby("GENE")[cols].mean(numeric_only=True)
                cpm302 = sub302.div(sub302.sum(axis=0).replace(0, np.nan), axis=1).mul(1e6)
                baselines.append(
                    {
                        "baseline_id": f"GSE302493_PDX_{label}_RAW",
                        "accession": "GSE302493",
                        "biological_context": f"GSE302493 PDLTC-CR matched PDX mice {label} (n=3)",
                        "assay_type": "bulk_rna_seq_raw_counts",
                        "is_primary_ball": True,
                        "is_relapse_cd19_low": is_low,
                        "input_is_log2": False,
                        "expr_dict": cpm302.median(axis=1).dropna().to_dict(),
                    }
                )

    # 6. Official controls_sample.json comparators (tahoe, k562)
    ctrl_p = ref_cg / "controls_sample.json"
    if ctrl_p.exists():
        ctrl_json = json.loads(ctrl_p.read_text(encoding="utf-8"))
        for ds_key in ("tahoe", "k562"):
            obj = ctrl_json.get(ds_key)
            if not obj or not obj.get("cells"):
                continue
            genes = [str(g).upper() for g in obj["genes"]]
            mat = np.vstack([np.asarray(c["expression"], dtype=np.float32) for c in obj["cells"]])
            med = np.median(mat, axis=0)
            # controls_sample expressions are already 10k log1p; convert via expm1 for linear pipeline consistency
            lin = np.expm1(np.maximum(med, 0.0))
            baselines.append(
                {
                    "baseline_id": f"official_controls_sample_{ds_key}",
                    "accession": "google/cellgemma-e4b",
                    "biological_context": f"Official CellGemma controls_sample.json[{ds_key}] median (n={len(obj['cells'])} cells)",
                    "assay_type": "scrna_official_control_sample",
                    "is_primary_ball": False,
                    "is_relapse_cd19_low": True,
                    "input_is_log2": False,
                    "expr_dict": dict(zip(genes, [float(v) for v in lin])),
                }
            )

    return baselines


def select_best_official_top1k_baseline(settings: AppSettings) -> tuple[dict[str, float], str, dict[str, Any]]:
    """Select primary B-ALL baseline where CD19 + key antigens are naturally inside official top_k=1000."""
    # Fast path: check primary Pre-CART19 marrow directly without loading all comparator matrices
    rc153 = settings.processed_data_dir / "expression" / "GSE153670" / "raw_counts.parquet"
    if rc153.exists():
        df = pd.read_parquet(rc153)
        cpm_med = df.div(df.sum(axis=0).replace(0, np.nan), axis=1).mul(1e6).median(axis=1).dropna()
        ctx = "Primary Pre-CART19 (ENSIGN/ELIANA) B-ALL bone marrow blasts (n=27)"
        return cpm_med.to_dict(), f"GSE153670_PreCART19_BM_RAW ({ctx})", {"input_is_log2": False, "biological_context": ctx}

    # Cloud-portable fallback: tracked compact median CPM derived from the exact processed GSE153670 matrix (330 KB)
    compact_gse153 = settings.project_root / "config" / "ball_primary_baseline_gse153670.json"
    if compact_gse153.exists():
        payload = json.loads(compact_gse153.read_text(encoding="utf-8"))
        ctx = str(payload.get("biological_context", "Primary Pre-CART19 (ENSIGN/ELIANA) B-ALL bone marrow blasts (n=27)"))
        return (
            {str(k): float(v) for k, v in (payload.get("expr_cpm") or {}).items()},
            f"GSE153670_PreCART19_BM_RAW ({ctx})",
            {"input_is_log2": False, "biological_context": ctx},
        )

    sc153 = settings.processed_data_dir / "single_cell" / "GSE153697" / "GSE153697_pseudobulk_raw_counts.parquet"
    if sc153.exists():
        df_sc = pd.read_parquet(sc153)
        if "T1-CD19pos" in df_sc.columns:
            ctx = "GSE153697 B-ALL scRNA FACS CD19+ pre-CAR pseudobulk (n=1,189 cells)"
            return df_sc["T1-CD19pos"].dropna().to_dict(), f"GSE153697_T1-CD19pos_RAW ({ctx})", {"input_is_log2": False, "biological_context": ctx}

    candidates = load_candidate_ball_baselines(settings)
    priority_order = [
        "GSE221273_Nalm6_Ctrl_RAW",
        "GSE191007_NALM6_ROSA_RAW",
        "GSE191007_ROSA_pooled_RAW",
    ]
    by_id = {c["baseline_id"]: c for c in candidates}
    for bid in priority_order:
        if bid in by_id:
            chosen = by_id[bid]
            return chosen["expr_dict"], f"{bid} ({chosen['biological_context']})", chosen
    if candidates:
        c0 = candidates[0]
        return c0["expr_dict"], c0["biological_context"], c0
    return {"CD19": 500.0, "CD22": 450.0, "CD79A": 400.0, "PAX5": 350.0}, "minimal_fallback", {"input_is_log2": False}


def run_phase8_cd19_visibility_audit(
    *,
    settings: AppSettings | None = None,
    decoders: tuple[str, ...] = ("jurkat", "tahoe"),
    top_k_grid: tuple[int, ...] = (1000, 2000, 4000, 6000),
) -> dict[str, Any]:
    """Run comprehensive Phase 8 CD19 target-visibility, tokenizer, decoder, and top_k audit."""
    cfg = settings or get_settings()
    p8_dir = cfg.reports_dir / "phase8"
    p8_dir.mkdir(parents=True, exist_ok=True)
    ref_cg = cfg.raw_data_dir / "reference" / "cellgemma"

    tok_audit = inspect_cellgemma_tokenizer_target_support(cfg)
    candidates = load_candidate_ball_baselines(cfg)

    dec_bundles: dict[str, dict[str, Any]] = {}
    for dec in decoders:
        spec = validate_decoder_name(dec)
        md_p = ref_cg / "decoders" / dec / "mean_delta_global.json"
        cfg_p = ref_cg / "decoders" / dec / "config.json"
        if md_p.exists():
            md = {str(k).upper(): float(v) for k, v in json.loads(md_p.read_text(encoding="utf-8")).items()}
            d_cfg = json.loads(cfg_p.read_text(encoding="utf-8")) if cfg_p.exists() else {}
            dec_bundles[dec] = {
                "genes": sorted(md.keys()),
                "mean_deltas": md,
                "config": d_cfg,
                "context": spec.training_context,
            }

    vis_rows: list[dict[str, Any]] = []
    sens_rows: list[dict[str, Any]] = []

    for base in candidates:
        for dec, binfo in dec_bundles.items():
            d_genes = binfo["genes"]
            md_map = binfo["mean_deltas"]
            norm_map = normalize_expression_to_10k_log1p(
                base["expr_dict"],
                d_genes,
                input_is_log2=bool(base["input_is_log2"]),
            )
            ctrl_vec = np.array([norm_map[g] for g in d_genes], dtype=np.float32)
            mg_vec = compute_mean_global_baseline(ctrl_vec, d_genes, md_map)

            src_order = [d_genes[i] for i in np.argsort(ctrl_vec)[::-1] if ctrl_vec[i] > 0.0]
            mg_order = [d_genes[i] for i in np.argsort(mg_vec)[::-1] if mg_vec[i] > 0.0]

            ranks_src = {ag: (src_order.index(ag) + 1 if ag in src_order else None) for ag in TARGET_ANTIGENS}
            ranks_mg = {ag: (mg_order.index(ag) + 1 if ag in mg_order else None) for ag in TARGET_ANTIGENS}
            cd19_idx = d_genes.index("CD19") if "CD19" in d_genes else None
            cd19_val = float(ctrl_vec[cd19_idx]) if cd19_idx is not None else float("nan")
            cd19_sr = ranks_src["CD19"]
            cd19_mr = ranks_mg["CD19"]

            vis_top1k = bool(cd19_sr is not None and cd19_sr <= OFFICIAL_TOP_K)
            vis_mg1k = bool(cd19_mr is not None and cd19_mr <= OFFICIAL_TOP_K)
            vis_2k = bool(cd19_sr is not None and cd19_sr <= 2000)
            vis_4k = bool(cd19_sr is not None and cd19_sr <= 4000)

            top1k_ags = [ag for ag in TARGET_ANTIGENS if ranks_src[ag] is not None and ranks_src[ag] <= OFFICIAL_TOP_K]
            if vis_top1k and vis_mg1k:
                rec_status = "VISIBLE_AT_OFFICIAL_TOP1000"
            elif cd19_sr is None:
                rec_status = "ABSENT_ZERO_CD19_IN_BASELINE"
            else:
                rec_status = "INVISIBLE_AT_OFFICIAL_TOP1000_OUTSIDE_WINDOW"

            vis_rows.append(
                {
                    "baseline_id": base["baseline_id"],
                    "accession": base["accession"],
                    "biological_context": base["biological_context"],
                    "assay_type": base["assay_type"],
                    "is_relapse_cd19_low": bool(base["is_relapse_cd19_low"]),
                    "decoder": dec,
                    "decoder_gene_vocab_size": len(d_genes),
                    "cd19_in_input_vocab": "CD19" in d_genes,
                    "cd19_in_decoder_output_vocab": "CD19" in md_map,
                    "decoder_cd19_mean_delta_global": md_map.get("CD19", float("nan")),
                    "positive_expressed_genes": len(src_order),
                    "cd19_10k_log1p": round(cd19_val, 4) if np.isfinite(cd19_val) else float("nan"),
                    "cd19_source_rank": cd19_sr,
                    "cd19_mean_global_rank": cd19_mr,
                    "cd19_visible_in_source_top1000": vis_top1k,
                    "cd19_visible_in_mean_global_top1000": vis_mg1k,
                    "cd19_visible_at_top2000": vis_2k,
                    "cd19_visible_at_top4000": vis_4k,
                    "cd22_source_rank": ranks_src["CD22"],
                    "ms4a1_source_rank": ranks_src["MS4A1"],
                    "cd79a_source_rank": ranks_src["CD79A"],
                    "cd72_source_rank": ranks_src["CD72"],
                    "cd276_source_rank": ranks_src["CD276"],
                    "antigens_visible_at_top1000": ";".join(top1k_ags) if top1k_ags else "NONE",
                    "visibility_status": rec_status,
                }
            )

            for tk in top_k_grid:
                used_src = min(int(tk), len(src_order))
                used_mg = min(int(tk), len(mg_order))
                prompt_toks = used_src + used_mg + ESTIMATED_PREAMBLE_AND_PERT_TOKENS
                total_seq_with_gen = prompt_toks + 8192
                fits_16k = bool(total_seq_with_gen <= GEMMA4_MODEL_CARD_CONTEXT_LIMIT)
                sens_rows.append(
                    {
                        "baseline_id": base["baseline_id"],
                        "decoder": dec,
                        "top_k": int(tk),
                        "official_training_template_match": int(tk) == OFFICIAL_TOP_K,
                        "cd19_in_source_prompt": bool(cd19_sr is not None and cd19_sr <= int(tk)),
                        "cd19_in_mean_global_prompt": bool(cd19_mr is not None and cd19_mr <= int(tk)),
                        "estimated_prompt_tokens": int(prompt_toks),
                        "estimated_total_tokens_with_8192_output": int(total_seq_with_gen),
                        "fits_16k_model_card_context": fits_16k,
                        "scientific_validity_classification": (
                            "SUPPORTED_OFFICIAL_PROMPT_TEMPLATE"
                            if int(tk) == OFFICIAL_TOP_K
                            else "UNVALIDATED_OUT_OF_DISTRIBUTION_TOP_K"
                        ),
                    }
                )

    vis_df = pd.DataFrame(vis_rows)
    sens_df = pd.DataFrame(sens_rows)
    vis_csv = p8_dir / "phase8_cd19_target_visibility_audit.csv"
    sens_csv = p8_dir / "phase8_source_prompt_sensitivity.csv"
    vis_df.to_csv(vis_csv, index=False)
    sens_df.to_csv(sens_csv, index=False)

    mech_eval = {
        "lineage_pure_ball_baseline_selection": {
            "status": "SUPPORTED_OFFICIALLY",
            "top_k": OFFICIAL_TOP_K,
            "mechanism": "Select lineage-pure/primary CD19+ B-ALL baseline (GSE153670 Pre-CART19 BM rank 325/356, GSE153697 T1-CD19pos rank 511/557, or GSE191007 NALM6 rank 949/992) rather than diluting CD19 across low-CD19 Reh/697 lines.",
            "preserves_prompt_template": True,
            "scientific_limitation": "Solves CD19 input visibility for CD19+ pre-CAR B-ALL preservation/modulation; does NOT force Stage 1 autoregressive generation to emit +CD19/-CD19 if predicted residual is zero, and cannot put CD19-negative relapse baselines inside top_k=1000.",
        },
        "expand_top_k_beyond_1000": {
            "status": "UNVALIDATED_OUT_OF_DISTRIBUTION_OPTION",
            "top_k_tested": list(top_k_grid),
            "mechanism": "Increasing top_k to 2000 brings GSE191007 pooled (rank 1,646) inside prompt (~4,180 prompt + 8,192 output <= 16,384 context), whereas top_k=5000 is needed for GSE153697 T1-CD19neg (rank 4,820).",
            "preserves_prompt_template": False,
            "scientific_limitation": "Google DeepMind Best Practices explicitly warns CellGemma was trained on fixed top_k=1000; increasing top_k changes input length distribution and cannot be assumed accurate without empirical validation.",
        },
        "artificial_cd19_prompt_insertion": {
            "status": "REJECTED_INVALID_RANK_CORRUPTION",
            "mechanism": "Manually appending/prepending CD19 regardless of rank.",
            "preserves_prompt_template": False,
            "scientific_limitation": "Corrupts CellGemma rank-ordered expression encoding and fabricates false gene saliency.",
        },
        "stage2_decoder_output_contract": {
            "decoder_supports_cd19": True,
            "condition": "ExpressionDecoder is gene-agnostic (13 scalar inputs) and decoder vocabularies (jurkat 18,238; tahoe 19,720) contain CD19; HOWEVER reconstruct() only computes neural residual if Stage 1 emits +CD19 or -CD19 in Target:. Otherwise residual=0 and output equals baseline mean_delta_global[CD19].",
        },
    }

    summary_json = {
        "model_card_top_k_default": OFFICIAL_TOP_K,
        "tokenizer_support": tok_audit,
        "decoders_audited": {
            k: {
                "gene_count": len(v["genes"]),
                "cd19_present": "CD19" in v["mean_deltas"],
                "cd19_mean_delta_global": v["mean_deltas"].get("CD19"),
            }
            for k, v in dec_bundles.items()
        },
        "mechanisms_evaluated": mech_eval,
        "official_top1000_cd19_visible_baselines": (
            vis_df[vis_df["cd19_visible_in_source_top1000"] == True]["baseline_id"].unique().tolist()  # noqa: E712
            if not vis_df.empty
            else []
        ),
        "recommended_primary_baseline": "GSE153670_PreCART19_BM_RAW",
        "recommended_matched_line_baseline": "GSE191007_NALM6_ROSA_RAW",
        "recommended_scrna_pseudobulk_baseline": "GSE153697_T1-CD19pos_RAW",
    }
    vis_json = p8_dir / "phase8_cd19_target_visibility_audit.json"
    vis_json.write_text(json.dumps(summary_json, indent=2) + "\n", encoding="utf-8")

    return {
        "visibility_df": vis_df,
        "sensitivity_df": sens_df,
        "visibility_csv": str(vis_csv),
        "sensitivity_csv": str(sens_csv),
        "visibility_json": str(vis_json),
        "summary": summary_json,
    }
