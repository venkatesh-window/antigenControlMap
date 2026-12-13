"""End-to-end CellGemma perturbation runner with graceful CPU/low-VRAM fallback."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.cellgemma.baseline_comparison import compare_predictions_with_phase3_baselines
from src.cellgemma.compatibility_audit import run_compatibility_audit
from src.cellgemma.decoder_registry import validate_decoder_name
from src.cellgemma.gene_mapping import align_expression_to_decoder_genes
from src.cellgemma.input_formatter import (
    build_cellgemma_prompt,
    compute_mean_global_baseline,
    wrap_gemma4_non_conversational_turn,
)
from src.cellgemma.model_loader import load_cellgemma_stage1_model, load_expression_decoder
from src.cellgemma.output_parser import reconstruct_continuous_expression
from src.cellgemma.perturbation_adapter import build_perturbation_spec, load_or_fetch_kg_sentences
from src.cellgemma.uncertainty import summarize_repeated_predictions

PRIORITY_REGULATORS = ["ZNF143", "NUDT21", "PAX5", "SRSF3", "SPPL3"]
ANTIGEN_GENES = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]


def _load_ball_baseline_expression_dict(settings: AppSettings) -> tuple[dict[str, float], str]:
    """Load real median pre-CART19 B-ALL baseline expression from GSE153670 or GSE191007 ROSA controls."""
    g191 = settings.processed_data_dir / "expression" / "GSE191007" / "normalized_expression.parquet"
    m191 = settings.processed_data_dir / "expression" / "GSE191007" / "sample_metadata.csv"
    if g191.exists() and m191.exists():
        expr = pd.read_parquet(g191)
        meta = pd.read_csv(m191)
        ball_ctrl = meta[
            (meta["cancer_type"] == "BCP-ALL") & (meta["perturbation_target"] == "ROSA26 (control)")
        ]["sample_id"].astype(str).tolist()
        cols = [c for c in ball_ctrl if c in expr.columns]
        if cols:
            med = expr[cols].median(axis=1).dropna()
            return med.to_dict(), f"GSE191007 BCP-ALL sgROSA control median (n={len(cols)})"

    g153 = settings.processed_data_dir / "expression" / "GSE153670" / "normalized_expression.parquet"
    if g153.exists():
        expr = pd.read_parquet(g153)
        med = expr.median(axis=1).dropna()
        return med.to_dict(), f"GSE153670 B-ALL bone marrow median (n={expr.shape[1]})"

    return {"CD19": 7.0, "PAX5": 6.0, "CD22": 6.5}, "minimal_placeholder_absent_processed_matrix"


def build_planned_perturbation_tasks(
    *,
    drug_candidates_df: pd.DataFrame | None = None,
    genetic_decoder: str = "jurkat",
    drug_decoder: str = "tahoe",
) -> list[dict[str, Any]]:
    """Construct the prioritized genetic + small-molecule perturbation matrix for CellGemma."""
    tasks: list[dict[str, Any]] = []
    for reg in PRIORITY_REGULATORS:
        tasks.append(
            {
                "perturbation_id": f"CRISPR_KD_{reg}_{genetic_decoder}",
                "perturbation_type": "crispr_kd",
                "perturbation_target": reg,
                "decoder": genetic_decoder,
                "smiles": None,
                "concentration": "",
            }
        )

    if drug_candidates_df is not None and not drug_candidates_df.empty:
        sub = drug_candidates_df[
            drug_candidates_df.get("canonical_smiles", pd.Series(dtype=str)).notna()
            & (drug_candidates_df.get("canonical_smiles", pd.Series(dtype=str)).astype(str).str.strip() != "")
        ].head(8)
        for _, row in sub.iterrows():
            dname = str(row["drug_name"]).strip()
            tasks.append(
                {
                    "perturbation_id": f"DRUG_{dname.replace(' ', '_')}_{drug_decoder}",
                    "perturbation_type": "small_molecule",
                    "perturbation_target": str(row.get("target_gene", "")),
                    "drug_name": dname,
                    "decoder": drug_decoder,
                    "smiles": str(row["canonical_smiles"]).strip(),
                    "concentration": str(row.get("default_concentration", "0.5 uM")),
                }
            )
    return tasks


def run_cellgemma_perturbation_suite(
    *,
    settings: AppSettings | None = None,
    execute_model: bool = False,
    allow_model_download: bool = False,
    drug_candidates_df: pd.DataFrame | None = None,
    genetic_decoder: str = "jurkat",
    drug_decoder: str = "tahoe",
    n_repeats: int = 3,
    random_seed: int = 42,
    models_cache_dir: Path | None = None,
    query_live_hf: bool = False,
) -> dict[str, Any]:
    """Run CellGemma inference if hardware and permissions permit; otherwise record honest skipped status."""
    cfg = settings or get_settings()
    rep_dir = cfg.reports_dir / "phase4"
    rep_dir.mkdir(parents=True, exist_ok=True)

    np.random.seed(random_seed)
    audit_path = rep_dir / "cellgemma_compatibility_audit.json"
    audit = run_compatibility_audit(
        settings=cfg,
        query_live_hf=query_live_hf,
        save_report=query_live_hf or (not audit_path.exists()),
    )
    hw = audit["hardware_report"]
    feas = hw["cellgemma_feasibility"]
    tasks = build_planned_perturbation_tasks(
        drug_candidates_df=drug_candidates_df,
        genetic_decoder=genetic_decoder,
        drug_decoder=drug_decoder,
    )

    baseline_dict, baseline_source = _load_ball_baseline_expression_dict(cfg)
    can_attempt = bool(
        execute_model
        and allow_model_download
        and (feas["bf16_supported"] or feas["quantized_4bit_supported"])
    )

    pred_rows: list[dict[str, Any]] = []
    executed_count = 0
    failure_or_skip_reason = ""
    load_info: dict[str, Any] = {}
    inference_executed = False

    if not can_attempt:
        if not execute_model:
            failure_or_skip_reason = (
                "execute_model=False; CellGemma Stage 1 inference deferred cleanly per cloud-execution policy."
            )
        elif not allow_model_download:
            failure_or_skip_reason = "allow_model_download=False; 15.46 GB weights were not downloaded."
        else:
            failure_or_skip_reason = f"Hardware threshold unmet ({feas['feasibility_note']})."

        for t in tasks:
            dec_spec = validate_decoder_name(t["decoder"])
            for ag in ANTIGEN_GENES:
                pred_rows.append(
                    {
                        "perturbation_id": t["perturbation_id"],
                        "perturbation_type": t["perturbation_type"],
                        "perturbation_target": t.get("perturbation_target"),
                        "drug_name": t.get("drug_name", ""),
                        "decoder": t["decoder"],
                        "decoder_context": dec_spec.training_context,
                        "b_all_context_match": dec_spec.is_b_all_matched,
                        "target_antigen": ag,
                        "execution_status": "skipped_hardware_or_policy",
                        "predicted_log2_fc": float("nan"),
                        "mean_global_baseline_lfc": float("nan"),
                        "uncertainty_std": float("nan"),
                        "sign_agreement_fraction": float("nan"),
                        "n_repeats": 0,
                        "status_note": failure_or_skip_reason,
                    }
                )
    else:
        import torch

        torch.manual_seed(random_seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(random_seed)

        try:
            model, tokenizer, load_info = load_cellgemma_stage1_model(
                settings=cfg,
                allow_download=True,
                models_cache_dir=models_cache_dir,
            )
            kg_cache = (models_cache_dir or (cfg.raw_data_dir / "reference" / "cellgemma")) / "kg_sentences.json"
            kg_map = load_or_fetch_kg_sentences(kg_cache, allow_download=True)
            dec_cache: dict[str, Any] = {}
            decoder_dir = (models_cache_dir or (cfg.raw_data_dir / "reference" / "cellgemma")) / "decoders"

            for t in tasks:
                dec_name = t["decoder"]
                dec_spec = validate_decoder_name(dec_name)
                if dec_name not in dec_cache:
                    dec_cache[dec_name] = load_expression_decoder(
                        dec_name, cache_dir=decoder_dir, allow_download=True
                    )
                bundle = dec_cache[dec_name]

                spec = build_perturbation_spec(
                    perturbation_type=t["perturbation_type"],
                    target_or_name=t.get("drug_name") or t["perturbation_target"],
                    smiles=t.get("smiles"),
                    concentration=t.get("concentration") or "0.5 uM",
                    kg_sentences=kg_map,
                )
                if not spec["supported"]:
                    for ag in ANTIGEN_GENES:
                        pred_rows.append(
                            {
                                "perturbation_id": t["perturbation_id"],
                                "perturbation_type": t["perturbation_type"],
                                "perturbation_target": t.get("perturbation_target"),
                                "drug_name": t.get("drug_name", ""),
                                "decoder": dec_name,
                                "decoder_context": dec_spec.training_context,
                                "b_all_context_match": dec_spec.is_b_all_matched,
                                "target_antigen": ag,
                                "execution_status": "unsupported_perturbation",
                                "predicted_log2_fc": float("nan"),
                                "mean_global_baseline_lfc": float("nan"),
                                "uncertainty_std": float("nan"),
                                "sign_agreement_fraction": float("nan"),
                                "n_repeats": 0,
                                "status_note": spec["unsupported_reason"],
                            }
                        )
                    continue

                ctrl_vec, map_stats = align_expression_to_decoder_genes(baseline_dict, bundle.genes)
                mean_base = compute_mean_global_baseline(ctrl_vec, bundle.genes, bundle.mean_deltas)
                prompt = build_cellgemma_prompt(
                    perturbation_text=spec["prompt_fragment"],
                    genes=bundle.genes,
                    ctrl_expr=ctrl_vec,
                    baseline_expr=mean_base,
                )
                wrapped = wrap_gemma4_non_conversational_turn(prompt)
                inputs = tokenizer(wrapped, return_tensors="pt", add_special_tokens=False).to(model.device)
                eot_id = tokenizer.convert_tokens_to_ids("<turn|>")

                lfc_runs: list[np.ndarray] = []
                try:
                    for _ in range(max(1, n_repeats)):
                        with torch.no_grad():
                            out_ids = model.generate(
                                **inputs,
                                max_new_tokens=8192,
                                do_sample=True,
                                temperature=0.7,
                                pad_token_id=tokenizer.pad_token_id,
                                eos_token_id=[tokenizer.eos_token_id, eot_id],
                            )
                        gen_txt = tokenizer.decode(
                            out_ids[0, inputs["input_ids"].shape[1] :], skip_special_tokens=True
                        ).strip()
                        _, lfc_vec, _ = reconstruct_continuous_expression(
                            generated_text=gen_txt,
                            genes=bundle.genes,
                            ctrl_expr=ctrl_vec,
                            baseline_expr=mean_base,
                            decoder=bundle.decoder,
                        )
                        lfc_runs.append(lfc_vec)
                except RuntimeError as oom_exc:
                    if "out of memory" in str(oom_exc).lower() and torch.cuda.is_available():
                        torch.cuda.empty_cache()
                    for ag in ANTIGEN_GENES:
                        pred_rows.append(
                            {
                                "perturbation_id": t["perturbation_id"],
                                "perturbation_type": t["perturbation_type"],
                                "perturbation_target": t.get("perturbation_target"),
                                "drug_name": t.get("drug_name", ""),
                                "decoder": dec_name,
                                "decoder_context": dec_spec.training_context,
                                "b_all_context_match": dec_spec.is_b_all_matched,
                                "target_antigen": ag,
                                "execution_status": "failed_oom_or_runtime",
                                "predicted_log2_fc": float("nan"),
                                "mean_global_baseline_lfc": float("nan"),
                                "uncertainty_std": float("nan"),
                                "sign_agreement_fraction": float("nan"),
                                "n_repeats": len(lfc_runs),
                                "status_note": f"RuntimeError: {oom_exc}",
                            }
                        )
                    continue

                executed_count += 1
                inference_executed = True
                unc = summarize_repeated_predictions(lfc_runs, bundle.genes, ANTIGEN_GENES)
                mean_delta_vec = mean_base - ctrl_vec
                g2i = {g: i for i, g in enumerate(bundle.genes)}
                for ag in ANTIGEN_GENES:
                    u = unc[ag]
                    mg_lfc = float(mean_delta_vec[g2i[ag]]) if ag in g2i else float("nan")
                    pred_rows.append(
                        {
                            "perturbation_id": t["perturbation_id"],
                            "perturbation_type": t["perturbation_type"],
                            "perturbation_target": t.get("perturbation_target"),
                            "drug_name": t.get("drug_name", ""),
                            "decoder": dec_name,
                            "decoder_context": dec_spec.training_context,
                            "b_all_context_match": dec_spec.is_b_all_matched,
                            "target_antigen": ag,
                            "execution_status": "executed",
                            "predicted_log2_fc": u["mean_lfc"],
                            "mean_global_baseline_lfc": mg_lfc,
                            "uncertainty_std": u["std_lfc"],
                            "sign_agreement_fraction": u["sign_agreement_fraction"],
                            "n_repeats": u["n_repeats"],
                            "status_note": f"OUT_OF_CONTEXT_FOR_B_ALL ({dec_name}); gene_coverage={map_stats['coverage_fraction']}",
                        }
                    )
        except Exception as exc:
            failure_or_skip_reason = f"{type(exc).__name__}: {exc}"
            if not pred_rows:
                for t in tasks:
                    dec_spec = validate_decoder_name(t["decoder"])
                    for ag in ANTIGEN_GENES:
                        pred_rows.append(
                            {
                                "perturbation_id": t["perturbation_id"],
                                "perturbation_type": t["perturbation_type"],
                                "perturbation_target": t.get("perturbation_target"),
                                "drug_name": t.get("drug_name", ""),
                                "decoder": t["decoder"],
                                "decoder_context": dec_spec.training_context,
                                "b_all_context_match": dec_spec.is_b_all_matched,
                                "target_antigen": ag,
                                "execution_status": "failed_model_load",
                                "predicted_log2_fc": float("nan"),
                                "mean_global_baseline_lfc": float("nan"),
                                "uncertainty_std": float("nan"),
                                "sign_agreement_fraction": float("nan"),
                                "n_repeats": 0,
                                "status_note": failure_or_skip_reason,
                            }
                        )

    pred_df = pd.DataFrame(pred_rows)
    pred_csv = rep_dir / "cellgemma_predictions.csv"
    pred_df.to_csv(pred_csv, index=False)

    comp_df = compare_predictions_with_phase3_baselines(pred_df, settings=cfg)
    comp_csv = rep_dir / "perturbation_comparison.csv"
    comp_df.to_csv(comp_csv, index=False)

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    md_lines = [
        "# Phase 4: CellGemma Perturbation Execution Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **cellgemma_inference_executed:** `{inference_executed}`",
        f"- **Baseline Expression Context:** {baseline_source}",
        f"- **Weights Downloaded Locally:** `{bool(load_info)}`",
        f"- **Executed Perturbations:** {executed_count}/{len(tasks)}",
        f"- **Status / Fallback Rationale:** {failure_or_skip_reason or 'Executed successfully under cloud GPU constraints (labeled out-of-context for B-ALL).'}",
        "",
        "## Planned / Attempted Perturbation Status",
        "",
        f"- Total perturbation-antigen rows recorded: `{len(pred_df)}` across genetic targets (`{', '.join(PRIORITY_REGULATORS)}`) and compatible SMILES compounds.",
        "- Out-of-context notice: All current pretrained CellGemma decoders (`jurkat` T-ALL, `k562` CML, `tahoe` pan-cancer) are non-B-ALL contexts; RNA shifts do not prove cell-surface protein restoration.",
    ]
    md_path = rep_dir / "cellgemma_prediction_report.md"
    md_path.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {
        "cellgemma_inference_executed": inference_executed,
        "weights_downloaded": bool(load_info),
        "load_info": load_info,
        "executed_perturbations": executed_count,
        "total_planned_perturbations": len(tasks),
        "status_note": failure_or_skip_reason or "Completed",
        "predictions_csv": str(pred_csv),
        "comparison_csv": str(comp_csv),
        "report_md": str(md_path),
    }
