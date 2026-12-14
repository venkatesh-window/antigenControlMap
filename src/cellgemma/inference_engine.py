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
from src.cellgemma.decoder_registry import (
    MODEL_ID,
    build_phase5_decoder_compatibility,
    validate_decoder_name,
)
from src.cellgemma.gene_mapping import align_expression_to_decoder_genes
from src.cellgemma.input_formatter import (
    build_cellgemma_prompt,
    compute_mean_global_baseline,
    wrap_gemma4_non_conversational_turn,
)
from src.cellgemma.model_loader import load_cellgemma_stage1_model, load_expression_decoder
from src.cellgemma.output_parser import (
    inspect_stage1_target_emissions,
    reconstruct_continuous_expression,
    validate_stage1_stage2_outputs,
)
from src.cellgemma.perturbation_adapter import build_perturbation_spec, load_or_fetch_kg_sentences
from src.cellgemma.target_visibility import (
    OFFICIAL_TOP_K,
    normalize_expression_to_10k_log1p,
    run_phase8_cd19_visibility_audit,
    select_best_official_top1k_baseline,
)
from src.cellgemma.uncertainty import summarize_repeated_predictions
from src.cloud.cloud_checkpoint import CheckpointManager
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION, audit_phase5_runtime, audit_phase6_runtime, audit_phase7_runtime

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


PHASE5_GENETIC_TARGETS = ["ZNF143", "NUDT21", "PAX5", "SRSF3", "SPPL3", "EBF1"]
PHASE5_DRUG_TARGETS = [
    "Panobinostat",
    "Decitabine",
    "5-Azacytidine",
    "Tucidinostat",
    "Belinostat",
    "Tirabrutinib",
    "Fostamatinib",
]
PHASE5_VALID_STATUSES = {
    "executed",
    "skipped_hardware",
    "skipped_incompatible_model",
    "skipped_missing_input",
    "failed_runtime",
    "not_executed",
}


def _resolve_verified_smiles_lookup(settings: AppSettings) -> dict[str, str]:
    """Read verified canonical SMILES only from cached Tahoe parquet, Phase 4 registry, or PubChem cache."""
    smiles_map: dict[str, str] = {}
    p4_reg = settings.reports_dir / "phase4" / "drug_candidate_registry.csv"
    if p4_reg.exists():
        df = pd.read_csv(p4_reg)
        for _, r in df.iterrows():
            nm = str(r.get("compound_name", "")).strip().upper()
            sm = str(r.get("canonical_smiles", "") or "").strip()
            if nm and sm and sm.lower() != "nan":
                smiles_map[nm] = sm

    pub_cache = settings.raw_data_dir / "reference" / "drug_apis" / "pubchem_compounds_cache.json"
    if pub_cache.exists():
        try:
            pc = json.loads(pub_cache.read_text(encoding="utf-8"))
            for k, v in pc.items():
                sm = str((v or {}).get("canonical_smiles") or "").strip()
                if sm and str(k).upper() not in smiles_map:
                    smiles_map[str(k).upper()] = sm
        except Exception:
            pass

    tahoe_p = settings.raw_data_dir / "tahoe_100m" / "drug_metadata.parquet"
    if tahoe_p.exists():
        try:
            tdf = pd.read_parquet(tahoe_p, columns=["drug", "canonical_smiles"])
            for _, r in tdf.iterrows():
                nm = str(r.get("drug", "")).strip().upper()
                sm = str(r.get("canonical_smiles") or "").strip()
                if nm and sm and sm.lower() != "nan" and nm not in smiles_map:
                    smiles_map[nm] = sm
        except Exception:
            pass

    return smiles_map


def build_phase5_perturbation_tasks(
    *,
    settings: AppSettings,
    genetic_decoder: str = "jurkat",
    drug_decoder: str = "tahoe",
) -> list[dict[str, Any]]:
    """Construct the exact 13 Phase 5 perturbations (6 genetic + 7 drugs) using verified SMILES only."""
    smiles_lookup = _resolve_verified_smiles_lookup(settings)
    tasks: list[dict[str, Any]] = []
    for reg in PHASE5_GENETIC_TARGETS:
        tasks.append(
            {
                "perturbation_id": f"CRISPR_KD_{reg}_{genetic_decoder}",
                "perturbation_type": "crispr_kd",
                "perturbation_target": reg,
                "drug_name": "",
                "decoder": genetic_decoder,
                "smiles": None,
                "concentration": "",
            }
        )
    for drug in PHASE5_DRUG_TARGETS:
        sm = smiles_lookup.get(drug.upper())
        tasks.append(
            {
                "perturbation_id": f"DRUG_{drug.replace('-', '_').replace(' ', '_')}_{drug_decoder}",
                "perturbation_type": "small_molecule",
                "perturbation_target": drug,
                "drug_name": drug,
                "decoder": drug_decoder,
                "smiles": sm,
                "concentration": "0.5 uM",
            }
        )
    return tasks


def run_phase5_cellgemma_inference(
    *,
    settings: AppSettings | None = None,
    execute_model: bool = False,
    allow_model_download: bool = False,
    query_live_hf: bool = True,
    fetch_decoder_jsons: bool = True,
    genetic_decoder: str = "jurkat",
    drug_decoder: str = "tahoe",
    n_repeats: int = 3,
    random_seed: int = 42,
    models_cache_dir: Path | None = None,
    checkpoint_dir: Path | None = None,
    resume_from_checkpoint: bool = True,
) -> dict[str, Any]:
    """Execute Phase 5 hardware/decoder audit + resumable Stage 1/2 inference with honest status codes."""
    cfg = settings or get_settings()
    p5_dir = cfg.reports_dir / "phase5"
    p5_dir.mkdir(parents=True, exist_ok=True)
    ref_cg_dir = cfg.raw_data_dir / "reference" / "cellgemma"
    dec_cache_dir = (models_cache_dir / "decoders") if models_cache_dir else (ref_cg_dir / "decoders")

    np.random.seed(random_seed)
    hw = audit_phase5_runtime(settings=cfg, save_report=True)
    feas = hw["cellgemma_feasibility"]

    kg_cache = (models_cache_dir or ref_cg_dir) / "kg_sentences.json"
    kg_map = load_or_fetch_kg_sentences(kg_cache, allow_download=bool(allow_model_download))

    dec_compat = build_phase5_decoder_compatibility(
        cache_dir=dec_cache_dir,
        output_path=p5_dir / "phase5_decoder_compatibility.json",
        query_live_hf=query_live_hf,
        fetch_decoder_jsons=fetch_decoder_jsons,
        kg_sentences_map=kg_map if kg_map else None,
    )

    tasks = build_phase5_perturbation_tasks(
        settings=cfg,
        genetic_decoder=genetic_decoder,
        drug_decoder=drug_decoder,
    )
    baseline_dict, baseline_source = _load_ball_baseline_expression_dict(cfg)
    ckpt = CheckpointManager(checkpoint_dir or (cfg.project_root / "checkpoints" / "phase5_cellgemma"), random_seed=random_seed)

    can_run_hardware = bool(feas["bf16_supported"] or feas["quantized_4bit_supported"])
    can_attempt = bool(execute_model and allow_model_download and can_run_hardware)

    rows: list[dict[str, Any]] = []
    executed_count = 0
    inference_executed = False
    load_info: dict[str, Any] = {}
    status_reason = ""

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    if not can_attempt:
        if not can_run_hardware:
            row_status = "skipped_hardware"
            status_reason = f"Hardware gate blocked GPU inference: {feas['feasibility_note']}"
        elif not execute_model:
            row_status = "not_executed"
            status_reason = "execute_model=False; CellGemma inference deferred to cloud GPU runtime."
        else:
            row_status = "skipped_hardware"
            status_reason = "allow_model_download=False; 15.46 GB weights were not downloaded."

        for t in tasks:
            dec_spec = validate_decoder_name(t["decoder"])
            smiles_ok = True if t["perturbation_type"] != "small_molecule" else bool(t.get("smiles"))
            t_status = "skipped_missing_input" if not smiles_ok else row_status
            for ag in ANTIGEN_GENES:
                rows.append(
                    {
                        "perturbation_id": t["perturbation_id"],
                        "perturbation_type": t["perturbation_type"],
                        "perturbation_target": t["perturbation_target"],
                        "drug_name": t["drug_name"],
                        "smiles_verified": t.get("smiles") or "",
                        "decoder": t["decoder"],
                        "decoder_context": dec_spec.training_context,
                        "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                        "target_antigen": ag,
                        "execution_status": t_status,
                        "predicted_expression": float("nan"),
                        "predicted_log2_fc": float("nan"),
                        "mean_global_baseline_lfc": float("nan"),
                        "uncertainty_std": float("nan"),
                        "sign_agreement_fraction": float("nan"),
                        "n_repeats": 0,
                        "input_data_id": baseline_source,
                        "model_id": MODEL_ID,
                        "executed_at_utc": now_utc,
                        "status_note": status_reason,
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
            dec_cache: dict[str, Any] = {}

            for t in tasks:
                pid = t["perturbation_id"]
                per_task_cache = ckpt.checkpoint_dir / f"{pid}.json"
                if resume_from_checkpoint and ckpt.is_stage_valid(pid, verify_checksums=True) and per_task_cache.exists():
                    cached_rows = json.loads(per_task_cache.read_text(encoding="utf-8"))
                    rows.extend(cached_rows)
                    if any(r.get("execution_status") == "executed" for r in cached_rows):
                        executed_count += 1
                        inference_executed = True
                    continue

                dec_name = t["decoder"]
                dec_spec = validate_decoder_name(dec_name)
                if dec_name not in dec_cache:
                    dec_cache[dec_name] = load_expression_decoder(
                        dec_name,
                        cache_dir=dec_cache_dir,
                        allow_download=True,
                    )
                bundle = dec_cache[dec_name]

                spec = build_perturbation_spec(
                    perturbation_type=t["perturbation_type"],
                    target_or_name=t.get("drug_name") or t["perturbation_target"],
                    smiles=t.get("smiles"),
                    concentration=t.get("concentration") or "0.5 uM",
                    kg_sentences=kg_map,
                )
                task_rows: list[dict[str, Any]] = []
                if not spec["supported"]:
                    for ag in ANTIGEN_GENES:
                        task_rows.append(
                            {
                                "perturbation_id": pid,
                                "perturbation_type": t["perturbation_type"],
                                "perturbation_target": t["perturbation_target"],
                                "drug_name": t["drug_name"],
                                "smiles_verified": t.get("smiles") or "",
                                "decoder": dec_name,
                                "decoder_context": dec_spec.training_context,
                                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                                "target_antigen": ag,
                                "execution_status": "skipped_missing_input",
                                "predicted_expression": float("nan"),
                                "predicted_log2_fc": float("nan"),
                                "mean_global_baseline_lfc": float("nan"),
                                "uncertainty_std": float("nan"),
                                "sign_agreement_fraction": float("nan"),
                                "n_repeats": 0,
                                "input_data_id": baseline_source,
                                "model_id": MODEL_ID,
                                "executed_at_utc": now_utc,
                                "status_note": str(spec["unsupported_reason"]),
                            }
                        )
                    rows.extend(task_rows)
                    per_task_cache.write_text(json.dumps(task_rows, indent=2), encoding="utf-8")
                    ckpt.save_stage(pid, status="completed", outputs=[per_task_cache], notes="skipped_missing_input")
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
                expr_runs: list[np.ndarray] = []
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
                        p_expr, lfc_vec, _ = reconstruct_continuous_expression(
                            generated_text=gen_txt,
                            genes=bundle.genes,
                            ctrl_expr=ctrl_vec,
                            baseline_expr=mean_base,
                            decoder=bundle.decoder,
                        )
                        validate_stage1_stage2_outputs(
                            predicted_expr=p_expr,
                            predicted_lfc=lfc_vec,
                            genes=bundle.genes,
                            decoder_input_dim=bundle.decoder.input_dim,
                            required_targets=ANTIGEN_GENES,
                        )
                        expr_runs.append(p_expr)
                        lfc_runs.append(lfc_vec)
                except Exception as run_exc:
                    if "out of memory" in str(run_exc).lower() and torch.cuda.is_available():
                        torch.cuda.empty_cache()
                    for ag in ANTIGEN_GENES:
                        task_rows.append(
                            {
                                "perturbation_id": pid,
                                "perturbation_type": t["perturbation_type"],
                                "perturbation_target": t["perturbation_target"],
                                "drug_name": t["drug_name"],
                                "smiles_verified": t.get("smiles") or "",
                                "decoder": dec_name,
                                "decoder_context": dec_spec.training_context,
                                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                                "target_antigen": ag,
                                "execution_status": "failed_runtime",
                                "predicted_expression": float("nan"),
                                "predicted_log2_fc": float("nan"),
                                "mean_global_baseline_lfc": float("nan"),
                                "uncertainty_std": float("nan"),
                                "sign_agreement_fraction": float("nan"),
                                "n_repeats": len(lfc_runs),
                                "input_data_id": baseline_source,
                                "model_id": MODEL_ID,
                                "executed_at_utc": now_utc,
                                "status_note": f"{type(run_exc).__name__}: {run_exc}",
                            }
                        )
                    rows.extend(task_rows)
                    continue

                executed_count += 1
                inference_executed = True
                unc = summarize_repeated_predictions(lfc_runs, bundle.genes, ANTIGEN_GENES)
                mean_expr_mat = np.mean(np.vstack(expr_runs), axis=0)
                mean_delta_vec = mean_base - ctrl_vec
                g2i = {g: i for i, g in enumerate(bundle.genes)}
                for ag in ANTIGEN_GENES:
                    u = unc[ag]
                    pred_ex = float(mean_expr_mat[g2i[ag]]) if ag in g2i else float("nan")
                    mg_lfc = float(mean_delta_vec[g2i[ag]]) if ag in g2i else float("nan")
                    task_rows.append(
                        {
                            "perturbation_id": pid,
                            "perturbation_type": t["perturbation_type"],
                            "perturbation_target": t["perturbation_target"],
                            "drug_name": t["drug_name"],
                            "smiles_verified": t.get("smiles") or "",
                            "decoder": dec_name,
                            "decoder_context": dec_spec.training_context,
                            "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                            "target_antigen": ag,
                            "execution_status": "executed" if u["in_decoder_vocab"] else "skipped_missing_input",
                            "predicted_expression": pred_ex,
                            "predicted_log2_fc": u["mean_lfc"],
                            "mean_global_baseline_lfc": mg_lfc,
                            "uncertainty_std": u["std_lfc"],
                            "sign_agreement_fraction": u["sign_agreement_fraction"],
                            "n_repeats": u["n_repeats"],
                            "input_data_id": baseline_source,
                            "model_id": MODEL_ID,
                            "executed_at_utc": now_utc,
                            "status_note": f"OUT_OF_CONTEXT_FOR_B_ALL ({dec_name}); gene_coverage={map_stats['coverage_fraction']}",
                        }
                    )
                rows.extend(task_rows)
                per_task_cache.write_text(json.dumps(task_rows, indent=2), encoding="utf-8")
                ckpt.save_stage(pid, status="completed", outputs=[per_task_cache], notes="executed")

        except Exception as load_exc:
            status_reason = f"{type(load_exc).__name__}: {load_exc}"
            err_code = "skipped_incompatible_model" if "config" in status_reason.lower() or "decoder" in status_reason.lower() else "failed_runtime"
            if not rows:
                for t in tasks:
                    dec_spec = validate_decoder_name(t["decoder"])
                    for ag in ANTIGEN_GENES:
                        rows.append(
                            {
                                "perturbation_id": t["perturbation_id"],
                                "perturbation_type": t["perturbation_type"],
                                "perturbation_target": t["perturbation_target"],
                                "drug_name": t["drug_name"],
                                "smiles_verified": t.get("smiles") or "",
                                "decoder": t["decoder"],
                                "decoder_context": dec_spec.training_context,
                                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                                "target_antigen": ag,
                                "execution_status": err_code,
                                "predicted_expression": float("nan"),
                                "predicted_log2_fc": float("nan"),
                                "mean_global_baseline_lfc": float("nan"),
                                "uncertainty_std": float("nan"),
                                "sign_agreement_fraction": float("nan"),
                                "n_repeats": 0,
                                "input_data_id": baseline_source,
                                "model_id": MODEL_ID,
                                "executed_at_utc": now_utc,
                                "status_note": status_reason,
                            }
                        )

    pred_df = pd.DataFrame(rows)
    assert set(pred_df["execution_status"].unique()).issubset(PHASE5_VALID_STATUSES)
    pred_csv = p5_dir / "phase5_cellgemma_predictions.csv"
    pred_df.to_csv(pred_csv, index=False)

    inf_manifest = {
        "generated_at_utc": now_utc,
        "model_id": MODEL_ID,
        "weights_downloaded": bool(load_info),
        "cellgemma_inference_executed": inference_executed,
        "executed_perturbations": executed_count,
        "planned_perturbations": len(tasks),
        "genetic_decoder": genetic_decoder,
        "drug_decoder": drug_decoder,
        "b_all_decoder_exists": False,
        "baseline_input_id": baseline_source,
        "hardware_feasibility": feas,
        "load_info": load_info,
        "status_note": status_reason or "Completed Phase 5 inference run.",
    }
    manifest_p = p5_dir / "phase5_cellgemma_manifest.json"
    manifest_p.write_text(json.dumps(inf_manifest, indent=2) + "\n", encoding="utf-8")

    md_lines = [
        "# Phase 5 CellGemma Inference Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Model:** `{MODEL_ID}`",
        f"- **Platform:** `{hw['platform_detected']}` | **CUDA GPU:** `{hw['cuda_available']}` ({hw.get('gpu_name') or 'None'}) | **RAM:** `{hw.get('system_ram_total_gb')} GB`",
        f"- **Weights Downloaded:** `{bool(load_info)}` | **Inference Executed:** `{inference_executed}`",
        f"- **Perturbations Executed / Planned:** `{executed_count} / {len(tasks)}` (`6` genetic KDs, `7` SMILES drugs)",
        f"- **Selected Out-of-Context Decoders:** genetic=`{genetic_decoder}` (T-ALL CRISPRi), drug=`{drug_decoder}` (solid tumors); `b_all_decoder_exists=False`",
        f"- **Rationale / Status:** {inf_manifest['status_note']}",
        "",
        "## Planned vs. Executed Perturbations & Verified Inputs",
        "",
        "| Perturbation ID | Type | Target | Decoder (Out-of-Context) | Verified SMILES Present | Execution Status |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for t in tasks:
        sub_s = pred_df[pred_df["perturbation_id"] == t["perturbation_id"]]["execution_status"].iloc[0]
        sm_flag = "N/A (KG genetic)" if t["perturbation_type"] != "small_molecule" else str(bool(t.get("smiles")))
        md_lines.append(
            f"| `{t['perturbation_id']}` | {t['perturbation_type']} | `{t['perturbation_target']}` | `{t['decoder']}` | {sm_flag} | `{sub_s}` |"
        )
    rep_md = p5_dir / "phase5_cellgemma_inference_report.md"
    rep_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {
        "cellgemma_inference_executed": inference_executed,
        "weights_downloaded": bool(load_info),
        "executed_perturbations": executed_count,
        "planned_perturbations": len(tasks),
        "predictions_df": pred_df,
        "predictions_csv": str(pred_csv),
        "manifest": inf_manifest,
        "manifest_json": str(manifest_p),
        "decoder_compatibility": dec_compat,
        "report_md": str(rep_md),
    }


PHASE6_VALID_STATUSES = {
    "executed",
    "skipped_hardware",
    "skipped_model_incompatible",
    "skipped_missing_input",
    "failed_runtime",
    "not_executed",
}


def convert_log2_baseline_to_log1p(baseline_log2: dict[str, float]) -> dict[str, float]:
    """Convert log2(CPM/TPM+1) values to library-size-10k log1p scale matching CellGemma training."""
    if not baseline_log2:
        return {}
    syms = [str(k).upper() for k in baseline_log2.keys()]
    vals = np.array([max(0.0, float(v)) for v in baseline_log2.values()], dtype=np.float64)
    linear = np.maximum(0.0, np.power(2.0, vals) - 1.0)
    total = float(linear.sum())
    if total <= 0.0 or not np.isfinite(total):
        return {s: 0.0 for s in syms}
    norm_10k = (linear / total) * 10000.0
    log1p_vals = np.log1p(norm_10k)
    return {s: float(v) for s, v in zip(syms, log1p_vals)}


def run_phase6_cellgemma_inference(
    *,
    settings: AppSettings | None = None,
    execute_model: bool = False,
    allow_model_download: bool = False,
    query_live_hf: bool = True,
    fetch_decoder_jsons: bool = True,
    genetic_decoder: str = "jurkat",
    drug_decoder: str = "tahoe",
    n_repeats: int = 3,
    random_seed: int = 42,
    models_cache_dir: Path | None = None,
    checkpoint_dir: Path | None = None,
    resume_from_checkpoint: bool = True,
    model_revision: str = PINNED_CELLGEMMA_REVISION,
) -> dict[str, Any]:
    """Execute Phase 6 resource-gated & architecture-checked CellGemma inference with SHA-256 resume."""
    cfg = settings or get_settings()
    p6_dir = cfg.reports_dir / "phase6"
    p6_dir.mkdir(parents=True, exist_ok=True)
    ref_cg_dir = cfg.raw_data_dir / "reference" / "cellgemma"
    dec_cache_dir = (models_cache_dir / "decoders") if models_cache_dir else (ref_cg_dir / "decoders")

    np.random.seed(random_seed)
    hw = audit_phase6_runtime(settings=cfg, save_report=True)
    feas = hw["cellgemma_feasibility"]
    p6_model_chk = hw.get("phase6_model_compatibility", {})

    kg_cache = (models_cache_dir or ref_cg_dir) / "kg_sentences.json"
    kg_map = load_or_fetch_kg_sentences(kg_cache, allow_download=bool(allow_model_download))

    dec_compat = build_phase5_decoder_compatibility(
        cache_dir=dec_cache_dir,
        output_path=p6_dir / "phase6_decoder_compatibility.json",
        query_live_hf=query_live_hf,
        fetch_decoder_jsons=fetch_decoder_jsons,
        kg_sentences_map=kg_map if kg_map else None,
    )

    tasks = build_phase5_perturbation_tasks(
        settings=cfg,
        genetic_decoder=genetic_decoder,
        drug_decoder=drug_decoder,
    )
    raw_baseline_dict, baseline_source = _load_ball_baseline_expression_dict(cfg)
    baseline_dict = convert_log2_baseline_to_log1p(raw_baseline_dict)
    norm_mode = "log2_to_10k_log1p_aligned"

    ckpt = CheckpointManager(
        checkpoint_dir or (cfg.project_root / "checkpoints" / "phase6_cellgemma"),
        random_seed=random_seed,
    )

    gemma4_ok = bool(p6_model_chk.get("gemma4_transformers_compatible", False))
    raw_gpu_ok = bool(feas["bf16_supported"] or feas["quantized_4bit_supported"])
    can_attempt = bool(execute_model and allow_model_download and raw_gpu_ok and gemma4_ok)

    rows: list[dict[str, Any]] = []
    executed_count = 0
    inference_executed = False
    load_info: dict[str, Any] = {}
    status_reason = ""
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    if not can_attempt:
        if feas.get("recommended_execution_mode") == "skipped_model_incompatible" or (hw.get("cuda_available") and not gemma4_ok):
            row_status = "skipped_model_incompatible"
            status_reason = str(p6_model_chk.get("gemma4_compatibility_note") or "Incompatible transformers for gemma4_text.")
        elif not raw_gpu_ok and execute_model:
            row_status = "skipped_hardware"
            status_reason = f"Hardware gate blocked GPU inference: {feas['feasibility_note']}"
        elif not raw_gpu_ok:
            row_status = "skipped_hardware"
            status_reason = f"Hardware gate blocked GPU inference: {feas['feasibility_note']}"
        elif not execute_model:
            row_status = "not_executed"
            status_reason = "execute_model=False; CellGemma Stage 1+2 inference deferred to cloud GPU runtime."
        else:
            row_status = "skipped_hardware"
            status_reason = "allow_model_download=False; 15.46 GB weights were not downloaded."

        for t in tasks:
            dec_spec = validate_decoder_name(t["decoder"])
            smiles_ok = True if t["perturbation_type"] != "small_molecule" else bool(t.get("smiles"))
            t_status = "skipped_missing_input" if not smiles_ok else row_status
            for ag in ANTIGEN_GENES:
                rows.append(
                    {
                        "perturbation_id": t["perturbation_id"],
                        "perturbation_type": t["perturbation_type"],
                        "perturbation_target": t["perturbation_target"],
                        "drug_name": t["drug_name"],
                        "smiles_verified": t.get("smiles") or "",
                        "decoder": t["decoder"],
                        "decoder_context": dec_spec.training_context,
                        "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                        "target_antigen": ag,
                        "execution_status": t_status,
                        "predicted_expression": float("nan"),
                        "predicted_log2_fc": float("nan"),
                        "mean_global_baseline_lfc": float("nan"),
                        "uncertainty_std": float("nan"),
                        "sign_agreement_fraction": float("nan"),
                        "n_repeats": 0,
                        "input_data_id": baseline_source,
                        "input_normalization_mode": norm_mode,
                        "model_id": MODEL_ID,
                        "model_revision": model_revision,
                        "checkpoint_sha256": "",
                        "executed_at_utc": now_utc,
                        "status_note": status_reason,
                    }
                )
    else:
        import hashlib
        import torch

        torch.manual_seed(random_seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(random_seed)

        try:
            model, tokenizer, load_info = load_cellgemma_stage1_model(
                settings=cfg,
                allow_download=True,
                models_cache_dir=models_cache_dir,
                model_revision=model_revision,
            )
            dec_cache: dict[str, Any] = {}

            for t in tasks:
                pid = t["perturbation_id"]
                per_task_cache = ckpt.checkpoint_dir / f"{pid}.json"
                if resume_from_checkpoint and ckpt.is_stage_valid(pid, verify_checksums=True) and per_task_cache.exists():
                    cached_rows = json.loads(per_task_cache.read_text(encoding="utf-8"))
                    rows.extend(cached_rows)
                    if any(r.get("execution_status") == "executed" for r in cached_rows):
                        executed_count += 1
                        inference_executed = True
                    continue

                dec_name = t["decoder"]
                dec_spec = validate_decoder_name(dec_name)
                if dec_name not in dec_cache:
                    dec_cache[dec_name] = load_expression_decoder(
                        dec_name,
                        cache_dir=dec_cache_dir,
                        allow_download=True,
                        model_revision=model_revision,
                    )
                bundle = dec_cache[dec_name]

                spec = build_perturbation_spec(
                    perturbation_type=t["perturbation_type"],
                    target_or_name=t.get("drug_name") or t["perturbation_target"],
                    smiles=t.get("smiles"),
                    concentration=t.get("concentration") or "0.5 uM",
                    kg_sentences=kg_map,
                )
                task_rows: list[dict[str, Any]] = []
                if not spec["supported"]:
                    for ag in ANTIGEN_GENES:
                        task_rows.append(
                            {
                                "perturbation_id": pid,
                                "perturbation_type": t["perturbation_type"],
                                "perturbation_target": t["perturbation_target"],
                                "drug_name": t["drug_name"],
                                "smiles_verified": t.get("smiles") or "",
                                "decoder": dec_name,
                                "decoder_context": dec_spec.training_context,
                                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                                "target_antigen": ag,
                                "execution_status": "skipped_missing_input",
                                "predicted_expression": float("nan"),
                                "predicted_log2_fc": float("nan"),
                                "mean_global_baseline_lfc": float("nan"),
                                "uncertainty_std": float("nan"),
                                "sign_agreement_fraction": float("nan"),
                                "n_repeats": 0,
                                "input_data_id": baseline_source,
                                "input_normalization_mode": norm_mode,
                                "model_id": MODEL_ID,
                                "model_revision": model_revision,
                                "checkpoint_sha256": "",
                                "executed_at_utc": now_utc,
                                "status_note": str(spec["unsupported_reason"]),
                            }
                        )
                    rows.extend(task_rows)
                    per_task_cache.write_text(json.dumps(task_rows, indent=2), encoding="utf-8")
                    ckpt.save_stage(pid, status="completed", outputs=[per_task_cache], notes="skipped_missing_input")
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
                expr_runs: list[np.ndarray] = []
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
                        p_expr, lfc_vec, _ = reconstruct_continuous_expression(
                            generated_text=gen_txt,
                            genes=bundle.genes,
                            ctrl_expr=ctrl_vec,
                            baseline_expr=mean_base,
                            decoder=bundle.decoder,
                        )
                        validate_stage1_stage2_outputs(
                            predicted_expr=p_expr,
                            predicted_lfc=lfc_vec,
                            genes=bundle.genes,
                            decoder_input_dim=bundle.decoder.input_dim,
                            required_targets=ANTIGEN_GENES,
                        )
                        expr_runs.append(p_expr)
                        lfc_runs.append(lfc_vec)
                except Exception as run_exc:
                    if "out of memory" in str(run_exc).lower() and torch.cuda.is_available():
                        torch.cuda.empty_cache()
                    for ag in ANTIGEN_GENES:
                        task_rows.append(
                            {
                                "perturbation_id": pid,
                                "perturbation_type": t["perturbation_type"],
                                "perturbation_target": t["perturbation_target"],
                                "drug_name": t["drug_name"],
                                "smiles_verified": t.get("smiles") or "",
                                "decoder": dec_name,
                                "decoder_context": dec_spec.training_context,
                                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                                "target_antigen": ag,
                                "execution_status": "failed_runtime",
                                "predicted_expression": float("nan"),
                                "predicted_log2_fc": float("nan"),
                                "mean_global_baseline_lfc": float("nan"),
                                "uncertainty_std": float("nan"),
                                "sign_agreement_fraction": float("nan"),
                                "n_repeats": len(lfc_runs),
                                "input_data_id": baseline_source,
                                "input_normalization_mode": norm_mode,
                                "model_id": MODEL_ID,
                                "model_revision": model_revision,
                                "checkpoint_sha256": "",
                                "executed_at_utc": now_utc,
                                "status_note": f"{type(run_exc).__name__}: {run_exc}",
                            }
                        )
                    # Do NOT overwrite any existing valid checkpoint with a failed run
                    rows.extend(task_rows)
                    continue

                executed_count += 1
                inference_executed = True
                unc = summarize_repeated_predictions(lfc_runs, bundle.genes, ANTIGEN_GENES)
                mean_expr_mat = np.mean(np.vstack(expr_runs), axis=0)
                mean_delta_vec = mean_base - ctrl_vec
                g2i = {g: i for i, g in enumerate(bundle.genes)}
                for ag in ANTIGEN_GENES:
                    u = unc[ag]
                    pred_ex = float(mean_expr_mat[g2i[ag]]) if ag in g2i else float("nan")
                    mg_lfc = float(mean_delta_vec[g2i[ag]]) if ag in g2i else float("nan")
                    task_rows.append(
                        {
                            "perturbation_id": pid,
                            "perturbation_type": t["perturbation_type"],
                            "perturbation_target": t["perturbation_target"],
                            "drug_name": t["drug_name"],
                            "smiles_verified": t.get("smiles") or "",
                            "decoder": dec_name,
                            "decoder_context": dec_spec.training_context,
                            "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                            "target_antigen": ag,
                            "execution_status": "executed" if u["in_decoder_vocab"] else "skipped_missing_input",
                            "predicted_expression": pred_ex,
                            "predicted_log2_fc": u["mean_lfc"],
                            "mean_global_baseline_lfc": mg_lfc,
                            "uncertainty_std": u["std_lfc"],
                            "sign_agreement_fraction": u["sign_agreement_fraction"],
                            "n_repeats": u["n_repeats"],
                            "input_data_id": baseline_source,
                            "input_normalization_mode": norm_mode,
                            "model_id": MODEL_ID,
                            "model_revision": model_revision,
                            "checkpoint_sha256": "",
                            "executed_at_utc": now_utc,
                            "status_note": f"OUT_OF_CONTEXT_FOR_B_ALL ({dec_name}); gene_coverage={map_stats['coverage_fraction']}",
                        }
                    )
                payload_txt = json.dumps(task_rows, indent=2)
                sha_hex = hashlib.sha256(payload_txt.encode("utf-8")).hexdigest()
                for tr in task_rows:
                    tr["checkpoint_sha256"] = sha_hex
                per_task_cache.write_text(json.dumps(task_rows, indent=2), encoding="utf-8")
                ckpt.save_stage(pid, status="completed", outputs=[per_task_cache], notes=f"executed sha256={sha_hex[:12]}")
                rows.extend(task_rows)

        except Exception as load_exc:
            status_reason = f"{type(load_exc).__name__}: {load_exc}"
            err_code = "skipped_model_incompatible" if ("incompatible" in status_reason.lower() or "gemma4" in status_reason.lower() or "config" in status_reason.lower()) else "failed_runtime"
            if not rows:
                for t in tasks:
                    dec_spec = validate_decoder_name(t["decoder"])
                    for ag in ANTIGEN_GENES:
                        rows.append(
                            {
                                "perturbation_id": t["perturbation_id"],
                                "perturbation_type": t["perturbation_type"],
                                "perturbation_target": t["perturbation_target"],
                                "drug_name": t["drug_name"],
                                "smiles_verified": t.get("smiles") or "",
                                "decoder": t["decoder"],
                                "decoder_context": dec_spec.training_context,
                                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                                "target_antigen": ag,
                                "execution_status": err_code,
                                "predicted_expression": float("nan"),
                                "predicted_log2_fc": float("nan"),
                                "mean_global_baseline_lfc": float("nan"),
                                "uncertainty_std": float("nan"),
                                "sign_agreement_fraction": float("nan"),
                                "n_repeats": 0,
                                "input_data_id": baseline_source,
                                "input_normalization_mode": norm_mode,
                                "model_id": MODEL_ID,
                                "model_revision": model_revision,
                                "checkpoint_sha256": "",
                                "executed_at_utc": now_utc,
                                "status_note": status_reason,
                            }
                        )

    pred_df = pd.DataFrame(rows)
    assert set(pred_df["execution_status"].unique()).issubset(PHASE6_VALID_STATUSES)
    pred_csv = p6_dir / "phase6_cellgemma_predictions.csv"
    pred_df.to_csv(pred_csv, index=False)

    inf_manifest = {
        "generated_at_utc": now_utc,
        "model_id": MODEL_ID,
        "model_revision": model_revision,
        "weights_downloaded": bool(load_info),
        "cellgemma_inference_executed": inference_executed,
        "executed_perturbations": executed_count,
        "planned_perturbations": len(tasks),
        "genetic_decoder": genetic_decoder,
        "drug_decoder": drug_decoder,
        "b_all_decoder_exists": False,
        "baseline_input_id": baseline_source,
        "input_normalization_mode": norm_mode,
        "hardware_feasibility": feas,
        "model_compatibility": p6_model_chk,
        "load_info": load_info,
        "status_note": status_reason or "Completed Phase 6 cloud CellGemma inference run.",
    }
    manifest_p = p6_dir / "phase6_cellgemma_manifest.json"
    manifest_p.write_text(json.dumps(inf_manifest, indent=2) + "\n", encoding="utf-8")

    md_lines = [
        "# Phase 6 Cloud Execution & CellGemma Readiness Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Model & Pinned Revision:** `{MODEL_ID}` @ `{model_revision}` (`Gemma4ForCausalLM`, `gemma4_text`, `transformers >= 5.18.0` required)",
        f"- **Platform:** `{hw['platform_detected']}` | **CUDA GPU:** `{hw['cuda_available']}` ({hw.get('gpu_name') or 'None'}) | **RAM:** `{hw.get('system_ram_total_gb')} GB` | **Free Disk:** `{hw.get('disk_free_gb')} GB`",
        f"- **Weights Downloaded:** `{bool(load_info)}` | **Inference Executed:** `{inference_executed}`",
        f"- **Executed / Planned Perturbations:** `{executed_count} / {len(tasks)}` (`6` genetic KDs, `7` SMILES compounds)",
        f"- **Out-of-Context Decoders:** genetic=`{genetic_decoder}` (T-ALL CRISPRi), drug=`{drug_decoder}` (solid tumors); `b_all_decoder_exists=False`",
        f"- **Input Scale Alignment:** `{norm_mode}` on `{baseline_source}`",
        f"- **Execution / Gate Note:** {inf_manifest['status_note']}",
        "",
        "## Perturbation-Level Execution Table",
        "",
        "| Perturbation ID | Type | Target | Decoder (Out-of-Context) | SMILES Valid | Execution Status |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for t in tasks:
        sub_s = pred_df[pred_df["perturbation_id"] == t["perturbation_id"]]["execution_status"].iloc[0]
        sm_flag = "N/A (KG genetic)" if t["perturbation_type"] != "small_molecule" else str(bool(t.get("smiles")))
        md_lines.append(
            f"| `{t['perturbation_id']}` | {t['perturbation_type']} | `{t['perturbation_target']}` | `{t['decoder']}` | {sm_flag} | `{sub_s}` |"
        )
    rep_md = p6_dir / "phase6_cloud_execution_report.md"
    rep_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {
        "cellgemma_inference_executed": inference_executed,
        "weights_downloaded": bool(load_info),
        "executed_perturbations": executed_count,
        "planned_perturbations": len(tasks),
        "predictions_df": pred_df,
        "predictions_csv": str(pred_csv),
        "manifest": inf_manifest,
        "manifest_json": str(manifest_p),
        "decoder_compatibility": dec_compat,
        "report_md": str(rep_md),
    }


PHASE7_PILOT_IDS = ("CRISPR_KD_ZNF143_jurkat", "DRUG_Panobinostat_tahoe")


def subset_and_normalize_to_10k_log1p(
    baseline_log2: dict[str, float],
    decoder_genes: list[str],
    *,
    input_is_log2: bool = True,
    top_k: int = OFFICIAL_TOP_K,
) -> tuple[dict[str, float], dict[str, Any]]:
    """Subset to protein-coding decoder genes FIRST, normalize to 10k linear counts, then log1p."""
    ordered = [str(g).upper() for g in decoder_genes]
    ordered_set = set(ordered)
    out = normalize_expression_to_10k_log1p(
        baseline_log2,
        ordered,
        input_is_log2=input_is_log2,
    )
    matched_count = sum(
        1
        for k, v in baseline_log2.items()
        if str(k).strip().upper() in ordered_set and v is not None and np.isfinite(float(v))
    )
    ranked = [g for g, _ in sorted(out.items(), key=lambda kv: kv[1], reverse=True) if out[g] > 0.0]
    if not ranked:
        return out, {"matched_genes": 0, "antigen_source_ranks": {}}
    ranks = {ag: (ranked.index(ag) + 1 if ag in ranked else None) for ag in ANTIGEN_GENES}
    stats = {
        "matched_genes": int(matched_count),
        "decoder_genes": len(ordered),
        "positive_genes": len(ranked),
        "top_k_visible_threshold": int(top_k),
        "antigen_source_ranks": ranks,
        "cd19_in_top_1000_source": bool(ranks.get("CD19") is not None and ranks["CD19"] <= int(top_k)),
    }
    return out, stats


def verify_phase7_perturbation_support(
    *,
    settings: AppSettings | None = None,
    allow_kg_download: bool = False,
    genetic_decoder: str = "jurkat",
    drug_decoder: str = "tahoe",
) -> dict[str, Any]:
    """Audit all 13 planned perturbations against real kg_sentences.json, Tahoe SMILES/doses, and decoders."""
    cfg = settings or get_settings()
    p7_dir = cfg.reports_dir / "phase7"
    p7_dir.mkdir(parents=True, exist_ok=True)
    ref_cg_dir = cfg.raw_data_dir / "reference" / "cellgemma"
    kg_cache = ref_cg_dir / "kg_sentences.json"
    kg_map = load_or_fetch_kg_sentences(kg_cache, allow_download=allow_kg_download)

    tahoe_drug_p = cfg.raw_data_dir / "tahoe_100m" / "drug_metadata.parquet"
    tahoe_drugs_df = pd.read_parquet(tahoe_drug_p) if tahoe_drug_p.exists() else pd.DataFrame()
    tahoe_smiles_by_name: dict[str, str] = {}
    if not tahoe_drugs_df.empty:
        for _, r in tahoe_drugs_df.iterrows():
            nm = str(r.get("drug", "")).strip()
            sm = str(r.get("canonical_smiles", "") or "").strip()
            if nm and sm and sm.lower() != "nan":
                tahoe_smiles_by_name[nm.upper()] = sm

    dec_deltas: dict[str, dict[str, float]] = {}
    for dec in (genetic_decoder, drug_decoder):
        d_p = ref_cg_dir / "decoders" / dec / "mean_delta_global.json"
        if d_p.exists():
            dec_deltas[dec] = {
                str(k).upper(): float(v) for k, v in json.loads(d_p.read_text(encoding="utf-8")).items()
            }
        else:
            dec_deltas[dec] = {}

    tasks = build_phase5_perturbation_tasks(
        settings=cfg,
        genetic_decoder=genetic_decoder,
        drug_decoder=drug_decoder,
    )
    rows: list[dict[str, Any]] = []
    for t in tasks:
        pid = t["perturbation_id"]
        ptype = t["perturbation_type"]
        targ = str(t["perturbation_target"]).strip()
        dec = t["decoder"]
        dec_spec = validate_decoder_name(dec)
        kg_present = False
        kg_preview = ""
        tahoe_name_match = ""
        tahoe_smiles_exact = False

        if ptype == "crispr_kd":
            kg_txt = kg_map.get(targ.upper(), "")
            kg_present = bool(kg_txt)
            kg_preview = kg_txt[:100] + ("..." if len(kg_txt) > 100 else "")
            input_supported = kg_present
        else:
            sm = str(t.get("smiles") or "").strip()
            input_supported = bool(sm)
            for tnm, tsm in tahoe_smiles_by_name.items():
                if targ.upper() in tnm or (sm and sm == tsm):
                    tahoe_name_match = tnm
                    tahoe_smiles_exact = bool(sm and sm == tsm)
                    break

        md_map = dec_deltas.get(dec, {})
        rows.append(
            {
                "perturbation_id": pid,
                "experiment_stage": "pilot" if pid in PHASE7_PILOT_IDS else "full_suite",
                "perturbation_type": ptype,
                "perturbation_target": targ,
                "decoder": dec,
                "decoder_context": dec_spec.training_context,
                "b_all_context_match": dec_spec.is_b_all_matched,
                "kg_sentence_verified": kg_present if ptype == "crispr_kd" else None,
                "kg_sentence_preview": kg_preview,
                "smiles_verified_present": bool(t.get("smiles")) if ptype == "small_molecule" else None,
                "tahoe_catalog_match": tahoe_name_match or ("UNMATCHED" if ptype == "small_molecule" else ""),
                "tahoe_exact_smiles_match": tahoe_smiles_exact if ptype == "small_molecule" else None,
                "prompt_input_supported": bool(input_supported),
                "decoder_cd19_present": ("CD19" in md_map) if md_map else None,
                "decoder_cd19_mean_delta": md_map.get("CD19", float("nan")),
            }
        )

    df = pd.DataFrame(rows)
    out_csv = p7_dir / "phase7_kg_and_drug_verification.csv"
    df.to_csv(out_csv, index=False)
    return {
        "verification_df": df,
        "verification_csv": str(out_csv),
        "kg_loaded": bool(kg_map),
        "kg_entry_count": len(kg_map),
        "all_genetic_in_kg": bool(
            df[df["perturbation_type"] == "crispr_kd"]["kg_sentence_verified"].fillna(False).all()
        )
        if kg_map
        else False,
        "all_drugs_have_smiles": bool(
            df[df["perturbation_type"] == "small_molecule"]["smiles_verified_present"].fillna(False).all()
        ),
    }


def _execute_single_cellgemma_task(
    *,
    t: dict[str, Any],
    model: Any,
    tokenizer: Any,
    kg_map: dict[str, str],
    dec_cache: dict[str, Any],
    dec_cache_dir: Path,
    raw_baseline_dict: dict[str, float],
    baseline_source: str,
    ckpt: CheckpointManager,
    n_repeats: int,
    model_revision: str,
    now_utc: str,
    resume_from_checkpoint: bool,
) -> tuple[list[dict[str, Any]], bool, dict[str, Any]]:
    """Run Stage 1 + Stage 2 CellGemma perturbation inference for one task with SHA-256 checkpoint."""
    import hashlib
    import torch

    pid = t["perturbation_id"]
    per_task_cache = ckpt.checkpoint_dir / f"{pid}.json"
    if resume_from_checkpoint and ckpt.is_stage_valid(pid, verify_checksums=True) and per_task_cache.exists():
        cached_rows = json.loads(per_task_cache.read_text(encoding="utf-8"))
        ok = any(r.get("execution_status") == "executed" for r in cached_rows)
        return cached_rows, ok, {"resumed_from_checkpoint": True}

    dec_name = t["decoder"]
    dec_spec = validate_decoder_name(dec_name)
    if dec_name not in dec_cache:
        dec_cache[dec_name] = load_expression_decoder(
            dec_name,
            cache_dir=dec_cache_dir,
            allow_download=True,
            model_revision=model_revision,
        )
    bundle = dec_cache[dec_name]

    spec = build_perturbation_spec(
        perturbation_type=t["perturbation_type"],
        target_or_name=t.get("drug_name") or t["perturbation_target"],
        smiles=t.get("smiles"),
        concentration=t.get("concentration") or "0.5 uM",
        kg_sentences=kg_map,
    )
    norm_mode = "decoder_subset_10k_log1p"
    if not spec["supported"]:
        task_rows = [
            {
                "perturbation_id": pid,
                "experiment_stage": "pilot" if pid in PHASE7_PILOT_IDS else "full_suite",
                "perturbation_type": t["perturbation_type"],
                "perturbation_target": t["perturbation_target"],
                "drug_name": t["drug_name"],
                "smiles_verified": t.get("smiles") or "",
                "decoder": dec_name,
                "decoder_context": dec_spec.training_context,
                "b_all_context_match": dec_spec.is_b_all_matched,
                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                "target_antigen": ag,
                "execution_status": "skipped_missing_input",
                "predicted_expression": float("nan"),
                "predicted_log2_fc": float("nan"),
                "mean_global_baseline_lfc": float("nan"),
                "uncertainty_std": float("nan"),
                "sign_agreement_fraction": float("nan"),
                "n_repeats": 0,
                "input_data_id": baseline_source,
                "input_normalization_mode": norm_mode,
                "model_id": MODEL_ID,
                "model_revision": model_revision,
                "checkpoint_sha256": "",
                "gpu_vram_peak_gb": float("nan"),
                "executed_at_utc": now_utc,
                "status_note": str(spec["unsupported_reason"]),
            }
            for ag in ANTIGEN_GENES
        ]
        per_task_cache.write_text(json.dumps(task_rows, indent=2), encoding="utf-8")
        ckpt.save_stage(pid, status="completed", outputs=[per_task_cache], notes="skipped_missing_input")
        return task_rows, False, {"unsupported_reason": spec["unsupported_reason"]}

    baseline_10k, norm_stats = subset_and_normalize_to_10k_log1p(raw_baseline_dict, bundle.genes)
    ctrl_vec, map_stats = align_expression_to_decoder_genes(baseline_10k, bundle.genes)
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
    expr_runs: list[np.ndarray] = []
    try:
        if torch.cuda.is_available():
            torch.cuda.reset_peak_memory_stats(0)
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
            p_expr, lfc_vec, _ = reconstruct_continuous_expression(
                generated_text=gen_txt,
                genes=bundle.genes,
                ctrl_expr=ctrl_vec,
                baseline_expr=mean_base,
                decoder=bundle.decoder,
            )
            validate_stage1_stage2_outputs(
                predicted_expr=p_expr,
                predicted_lfc=lfc_vec,
                genes=bundle.genes,
                decoder_input_dim=bundle.decoder.input_dim,
                required_targets=ANTIGEN_GENES,
            )
            expr_runs.append(p_expr)
            lfc_runs.append(lfc_vec)
    except Exception as run_exc:
        if "out of memory" in str(run_exc).lower() and torch.cuda.is_available():
            torch.cuda.empty_cache()
        fail_rows = [
            {
                "perturbation_id": pid,
                "experiment_stage": "pilot" if pid in PHASE7_PILOT_IDS else "full_suite",
                "perturbation_type": t["perturbation_type"],
                "perturbation_target": t["perturbation_target"],
                "drug_name": t["drug_name"],
                "smiles_verified": t.get("smiles") or "",
                "decoder": dec_name,
                "decoder_context": dec_spec.training_context,
                "b_all_context_match": dec_spec.is_b_all_matched,
                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                "target_antigen": ag,
                "execution_status": "failed_runtime",
                "predicted_expression": float("nan"),
                "predicted_log2_fc": float("nan"),
                "mean_global_baseline_lfc": float("nan"),
                "uncertainty_std": float("nan"),
                "sign_agreement_fraction": float("nan"),
                "n_repeats": len(lfc_runs),
                "input_data_id": baseline_source,
                "input_normalization_mode": norm_mode,
                "model_id": MODEL_ID,
                "model_revision": model_revision,
                "checkpoint_sha256": "",
                "gpu_vram_peak_gb": float("nan"),
                "executed_at_utc": now_utc,
                "status_note": f"{type(run_exc).__name__}: {run_exc}",
            }
            for ag in ANTIGEN_GENES
        ]
        return fail_rows, False, {"error": f"{type(run_exc).__name__}: {run_exc}"}

    peak_gb = (
        round(float(torch.cuda.max_memory_allocated(0)) / (1024**3), 2)
        if torch.cuda.is_available()
        else float("nan")
    )
    unc = summarize_repeated_predictions(lfc_runs, bundle.genes, ANTIGEN_GENES)
    mean_expr_mat = np.mean(np.vstack(expr_runs), axis=0)
    mean_delta_vec = mean_base - ctrl_vec
    g2i = {g: i for i, g in enumerate(bundle.genes)}
    task_rows = []
    for ag in ANTIGEN_GENES:
        u = unc[ag]
        pred_ex = float(mean_expr_mat[g2i[ag]]) if ag in g2i else float("nan")
        mg_lfc = float(mean_delta_vec[g2i[ag]]) if ag in g2i else float("nan")
        task_rows.append(
            {
                "perturbation_id": pid,
                "experiment_stage": "pilot" if pid in PHASE7_PILOT_IDS else "full_suite",
                "perturbation_type": t["perturbation_type"],
                "perturbation_target": t["perturbation_target"],
                "drug_name": t["drug_name"],
                "smiles_verified": t.get("smiles") or "",
                "decoder": dec_name,
                "decoder_context": dec_spec.training_context,
                "b_all_context_match": dec_spec.is_b_all_matched,
                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                "target_antigen": ag,
                "execution_status": "executed" if u["in_decoder_vocab"] else "skipped_missing_input",
                "predicted_expression": pred_ex,
                "predicted_log2_fc": u["mean_lfc"],
                "mean_global_baseline_lfc": mg_lfc,
                "uncertainty_std": u["std_lfc"],
                "sign_agreement_fraction": u["sign_agreement_fraction"],
                "n_repeats": u["n_repeats"],
                "input_data_id": baseline_source,
                "input_normalization_mode": norm_mode,
                "model_id": MODEL_ID,
                "model_revision": model_revision,
                "checkpoint_sha256": "",
                "gpu_vram_peak_gb": peak_gb,
                "executed_at_utc": now_utc,
                "status_note": f"OUT_OF_CONTEXT_FOR_B_ALL ({dec_name}); cov={map_stats['coverage_fraction']}; cd19_in_top1k={norm_stats['cd19_in_top_1000_source']}",
            }
        )
    sha_hex = hashlib.sha256(json.dumps(task_rows, indent=2).encode("utf-8")).hexdigest()
    for tr in task_rows:
        tr["checkpoint_sha256"] = sha_hex
    per_task_cache.write_text(json.dumps(task_rows, indent=2), encoding="utf-8")
    ckpt.save_stage(pid, status="completed", outputs=[per_task_cache], notes=f"executed sha256={sha_hex[:12]}")
    return task_rows, True, {"peak_vram_gb": peak_gb, "cd19_rank": norm_stats["antigen_source_ranks"].get("CD19")}


def run_phase7_cellgemma_inference(
    *,
    settings: AppSettings | None = None,
    execute_model: bool = False,
    allow_model_download: bool = False,
    allow_pilot_only: bool = False,
    query_live_hf: bool = True,
    fetch_decoder_jsons: bool = True,
    genetic_decoder: str = "jurkat",
    drug_decoder: str = "tahoe",
    n_repeats: int = 3,
    random_seed: int = 42,
    models_cache_dir: Path | None = None,
    checkpoint_dir: Path | None = None,
    resume_from_checkpoint: bool = True,
    model_revision: str = PINNED_CELLGEMMA_REVISION,
) -> dict[str, Any]:
    """Execute Phase 7 pilot-gated CellGemma inference (1 genetic + 1 drug pilot -> remaining 11)."""
    cfg = settings or get_settings()
    p7_dir = cfg.reports_dir / "phase7"
    p7_dir.mkdir(parents=True, exist_ok=True)
    ref_cg_dir = cfg.raw_data_dir / "reference" / "cellgemma"
    dec_cache_dir = (models_cache_dir / "decoders") if models_cache_dir else (ref_cg_dir / "decoders")

    np.random.seed(random_seed)
    hw = audit_phase7_runtime(settings=cfg, save_report=True)
    feas = hw["cellgemma_feasibility"]
    p6_model_chk = hw.get("phase6_model_compatibility", {})

    kg_cache = (models_cache_dir or ref_cg_dir) / "kg_sentences.json"
    kg_map = load_or_fetch_kg_sentences(kg_cache, allow_download=bool(allow_model_download))

    dec_compat = build_phase5_decoder_compatibility(
        cache_dir=dec_cache_dir,
        output_path=p7_dir / "phase7_decoder_compatibility.json",
        query_live_hf=query_live_hf,
        fetch_decoder_jsons=fetch_decoder_jsons,
        kg_sentences_map=kg_map if kg_map else None,
    )
    verif_res = verify_phase7_perturbation_support(
        settings=cfg,
        allow_kg_download=bool(allow_model_download),
        genetic_decoder=genetic_decoder,
        drug_decoder=drug_decoder,
    )

    tasks = build_phase5_perturbation_tasks(
        settings=cfg,
        genetic_decoder=genetic_decoder,
        drug_decoder=drug_decoder,
    )
    raw_baseline_dict, baseline_source = _load_ball_baseline_expression_dict(cfg)
    norm_mode = "decoder_subset_10k_log1p"
    ckpt = CheckpointManager(
        checkpoint_dir or (cfg.project_root / "checkpoints" / "phase7_cellgemma"),
        random_seed=random_seed,
    )

    gemma4_ok = bool(p6_model_chk.get("gemma4_transformers_compatible", False))
    raw_gpu_ok = bool(feas["bf16_supported"] or feas["quantized_4bit_supported"])
    can_attempt = bool(execute_model and allow_model_download and raw_gpu_ok and gemma4_ok)

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    rows: list[dict[str, Any]] = []
    executed_count = 0
    inference_executed = False
    pilot_passed = False
    pilot_details: dict[str, Any] = {"pilot_ids": list(PHASE7_PILOT_IDS), "pilot_passed": False}
    load_info: dict[str, Any] = {}
    status_reason = ""

    def _append_unexecuted_task(t: dict[str, Any], st: str, note: str) -> None:
        dec_spec = validate_decoder_name(t["decoder"])
        smiles_ok = True if t["perturbation_type"] != "small_molecule" else bool(t.get("smiles"))
        final_st = "skipped_missing_input" if not smiles_ok else st
        for ag in ANTIGEN_GENES:
            rows.append(
                {
                    "perturbation_id": t["perturbation_id"],
                    "experiment_stage": "pilot" if t["perturbation_id"] in PHASE7_PILOT_IDS else "full_suite",
                    "perturbation_type": t["perturbation_type"],
                    "perturbation_target": t["perturbation_target"],
                    "drug_name": t["drug_name"],
                    "smiles_verified": t.get("smiles") or "",
                    "decoder": t["decoder"],
                    "decoder_context": dec_spec.training_context,
                    "b_all_context_match": dec_spec.is_b_all_matched,
                    "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                    "target_antigen": ag,
                    "execution_status": final_st,
                    "predicted_expression": float("nan"),
                    "predicted_log2_fc": float("nan"),
                    "mean_global_baseline_lfc": float("nan"),
                    "uncertainty_std": float("nan"),
                    "sign_agreement_fraction": float("nan"),
                    "n_repeats": 0,
                    "input_data_id": baseline_source,
                    "input_normalization_mode": norm_mode,
                    "model_id": MODEL_ID,
                    "model_revision": model_revision,
                    "checkpoint_sha256": "",
                    "gpu_vram_peak_gb": float("nan"),
                    "executed_at_utc": now_utc,
                    "status_note": note,
                }
            )

    if not can_attempt:
        if feas.get("recommended_execution_mode") == "skipped_model_incompatible" or (hw.get("cuda_available") and not gemma4_ok):
            row_status = "skipped_model_incompatible"
            status_reason = str(p6_model_chk.get("gemma4_compatibility_note") or "Incompatible transformers for gemma4_text.")
        elif not raw_gpu_ok:
            row_status = "skipped_hardware"
            status_reason = f"Hardware gate blocked GPU inference: {feas['feasibility_note']}"
        elif not execute_model:
            row_status = "not_executed"
            status_reason = "execute_model=False; CellGemma cloud execution deferred pending user Colab/Kaggle run."
        else:
            row_status = "skipped_hardware"
            status_reason = "allow_model_download=False; 15.46 GB weights were not downloaded."
        pilot_details["status"] = row_status
        pilot_details["note"] = status_reason
        for t in tasks:
            _append_unexecuted_task(t, row_status, status_reason)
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
                model_revision=model_revision,
            )
            dec_cache: dict[str, Any] = {}
            pilot_tasks = [t for t in tasks if t["perturbation_id"] in PHASE7_PILOT_IDS]
            rest_tasks = [t for t in tasks if t["perturbation_id"] not in PHASE7_PILOT_IDS]

            pilot_ok_flags: list[bool] = []
            pilot_tele: dict[str, Any] = {}
            for pt in pilot_tasks:
                trows, ok, meta = _execute_single_cellgemma_task(
                    t=pt,
                    model=model,
                    tokenizer=tokenizer,
                    kg_map=kg_map,
                    dec_cache=dec_cache,
                    dec_cache_dir=dec_cache_dir,
                    raw_baseline_dict=raw_baseline_dict,
                    baseline_source=baseline_source,
                    ckpt=ckpt,
                    n_repeats=n_repeats,
                    model_revision=model_revision,
                    now_utc=now_utc,
                    resume_from_checkpoint=resume_from_checkpoint,
                )
                rows.extend(trows)
                pilot_ok_flags.append(ok)
                pilot_tele[pt["perturbation_id"]] = meta
                if ok:
                    executed_count += 1
                    inference_executed = True

            pilot_passed = bool(pilot_tasks) and all(pilot_ok_flags)
            pilot_details = {
                "pilot_ids": [t["perturbation_id"] for t in pilot_tasks],
                "pilot_passed": pilot_passed,
                "status": "executed" if pilot_passed else "failed_runtime",
                "telemetry": pilot_tele,
            }

            if pilot_passed and not allow_pilot_only:
                for rt in rest_tasks:
                    trows, ok, _ = _execute_single_cellgemma_task(
                        t=rt,
                        model=model,
                        tokenizer=tokenizer,
                        kg_map=kg_map,
                        dec_cache=dec_cache,
                        dec_cache_dir=dec_cache_dir,
                        raw_baseline_dict=raw_baseline_dict,
                        baseline_source=baseline_source,
                        ckpt=ckpt,
                        n_repeats=n_repeats,
                        model_revision=model_revision,
                        now_utc=now_utc,
                        resume_from_checkpoint=resume_from_checkpoint,
                    )
                    rows.extend(trows)
                    if ok:
                        executed_count += 1
                        inference_executed = True
                status_reason = f"Pilot passed (2/2) and suite executed {executed_count}/{len(tasks)} on out-of-context decoders."
            else:
                stop_msg = (
                    "allow_pilot_only=True; halted cleanly after 2/2 pilot perturbations."
                    if (pilot_passed and allow_pilot_only)
                    else "Pilot gate failed; remaining 11 perturbations safely marked not_executed."
                )
                status_reason = stop_msg
                for rt in rest_tasks:
                    _append_unexecuted_task(rt, "not_executed", stop_msg)
        except Exception as load_exc:
            status_reason = f"{type(load_exc).__name__}: {load_exc}"
            err_code = "skipped_model_incompatible" if ("incompatible" in status_reason.lower() or "gemma4" in status_reason.lower()) else "failed_runtime"
            pilot_details = {"pilot_ids": list(PHASE7_PILOT_IDS), "pilot_passed": False, "status": err_code, "note": status_reason}
            if not rows:
                for t in tasks:
                    _append_unexecuted_task(t, err_code, status_reason)

    pred_df = pd.DataFrame(rows)
    assert set(pred_df["execution_status"].unique()).issubset(PHASE6_VALID_STATUSES)
    pred_csv = p7_dir / "phase7_cellgemma_predictions.csv"
    pred_df.to_csv(pred_csv, index=False)

    pilot_json = p7_dir / "phase7_pilot_status.json"
    pilot_json.write_text(json.dumps(pilot_details, indent=2) + "\n", encoding="utf-8")

    inf_manifest = {
        "generated_at_utc": now_utc,
        "model_id": MODEL_ID,
        "model_revision": model_revision,
        "weights_downloaded": bool(load_info),
        "cellgemma_inference_executed": inference_executed,
        "pilot_passed": pilot_passed,
        "executed_perturbations": executed_count,
        "planned_perturbations": len(tasks),
        "genetic_decoder": genetic_decoder,
        "drug_decoder": drug_decoder,
        "b_all_decoder_exists": False,
        "baseline_input_id": baseline_source,
        "input_normalization_mode": norm_mode,
        "hardware_feasibility": feas,
        "model_compatibility": p6_model_chk,
        "quantization_audit": hw.get("phase7_quantization_audit", {}),
        "kg_and_drug_verification": {
            "kg_loaded": verif_res["kg_loaded"],
            "kg_entry_count": verif_res["kg_entry_count"],
            "all_genetic_in_kg": verif_res["all_genetic_in_kg"],
            "all_drugs_have_smiles": verif_res["all_drugs_have_smiles"],
        },
        "load_info": load_info,
        "status_note": status_reason,
    }
    manifest_p = p7_dir / "phase7_cellgemma_manifest.json"
    manifest_p.write_text(json.dumps(inf_manifest, indent=2) + "\n", encoding="utf-8")

    return {
        "cellgemma_inference_executed": inference_executed,
        "weights_downloaded": bool(load_info),
        "pilot_passed": pilot_passed,
        "executed_perturbations": executed_count,
        "planned_perturbations": len(tasks),
        "predictions_df": pred_df,
        "predictions_csv": str(pred_csv),
        "pilot_json": str(pilot_json),
        "verification": verif_res,
        "manifest": inf_manifest,
        "manifest_json": str(manifest_p),
        "decoder_compatibility": dec_compat,
    }


def _execute_phase8_single_task(
    *,
    t: dict[str, Any],
    model: Any,
    tokenizer: Any,
    kg_map: dict[str, str],
    dec_cache: dict[str, Any],
    dec_cache_dir: Path,
    raw_baseline_dict: dict[str, float],
    baseline_source: str,
    input_is_log2: bool,
    top_k: int,
    ckpt: CheckpointManager,
    n_repeats: int,
    model_revision: str,
    now_utc: str,
    resume_from_checkpoint: bool,
) -> tuple[list[dict[str, Any]], bool, dict[str, Any]]:
    """Execute one Phase 8 task on visible CD19 B-ALL baseline and audit Stage 1 emission vs fallback."""
    import hashlib
    import torch

    pid = t["perturbation_id"]
    per_task_cache = ckpt.checkpoint_dir / f"{pid}.json"
    if resume_from_checkpoint and ckpt.is_stage_valid(pid, verify_checksums=True) and per_task_cache.exists():
        cached_rows = json.loads(per_task_cache.read_text(encoding="utf-8"))
        ok = any(r.get("execution_status") == "executed" for r in cached_rows)
        return cached_rows, ok, {"resumed_from_checkpoint": True}

    dec_name = t["decoder"]
    dec_spec = validate_decoder_name(dec_name)
    if dec_name not in dec_cache:
        dec_cache[dec_name] = load_expression_decoder(
            dec_name,
            cache_dir=dec_cache_dir,
            allow_download=True,
            model_revision=model_revision,
        )
    bundle = dec_cache[dec_name]
    spec = build_perturbation_spec(
        perturbation_type=t["perturbation_type"],
        target_or_name=t.get("drug_name") or t["perturbation_target"],
        smiles=t.get("smiles"),
        concentration=t.get("concentration") or "0.5 uM",
        kg_sentences=kg_map,
    )
    norm_mode = f"raw_counts_decoder_subset_10k_log1p_topk_{top_k}"

    baseline_10k, norm_stats = subset_and_normalize_to_10k_log1p(
        raw_baseline_dict,
        bundle.genes,
        input_is_log2=input_is_log2,
        top_k=top_k,
    )
    ctrl_vec, map_stats = align_expression_to_decoder_genes(baseline_10k, bundle.genes)
    mean_base = compute_mean_global_baseline(ctrl_vec, bundle.genes, bundle.mean_deltas)
    mg_ranked = [bundle.genes[i] for i in np.argsort(mean_base)[::-1] if mean_base[i] > 0.0]
    mg_ranks = {ag: (mg_ranked.index(ag) + 1 if ag in mg_ranked else None) for ag in ANTIGEN_GENES}

    if not spec["supported"]:
        fail_rows = [
            {
                "perturbation_id": pid,
                "experiment_stage": "pilot" if pid in PHASE7_PILOT_IDS else "full_suite",
                "perturbation_type": t["perturbation_type"],
                "perturbation_target": t["perturbation_target"],
                "drug_name": t["drug_name"],
                "smiles_verified": t.get("smiles") or "",
                "decoder": dec_name,
                "decoder_context": dec_spec.training_context,
                "b_all_context_match": dec_spec.is_b_all_matched,
                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                "target_antigen": ag,
                "execution_status": "skipped_missing_input",
                "cd19_source_rank": norm_stats["antigen_source_ranks"].get("CD19"),
                "cd19_in_source_prompt": norm_stats.get("cd19_in_top_1000_source", False),
                "antigen_source_rank": norm_stats["antigen_source_ranks"].get(ag),
                "antigen_in_source_prompt": bool(
                    norm_stats["antigen_source_ranks"].get(ag) is not None
                    and norm_stats["antigen_source_ranks"][ag] <= top_k
                ),
                "antigen_in_mean_global_prompt": bool(mg_ranks.get(ag) is not None and mg_ranks[ag] <= top_k),
                "stage1_emitted_in_target": False,
                "stage1_emission_rate": float("nan"),
                "prediction_mode": "not_executed",
                "predicted_expression": float("nan"),
                "predicted_log2_fc": float("nan"),
                "mean_global_baseline_lfc": float("nan"),
                "uncertainty_std": float("nan"),
                "sign_agreement_fraction": float("nan"),
                "n_repeats": 0,
                "input_data_id": baseline_source,
                "input_normalization_mode": norm_mode,
                "top_k": top_k,
                "model_id": MODEL_ID,
                "model_revision": model_revision,
                "checkpoint_sha256": "",
                "gpu_vram_peak_gb": float("nan"),
                "executed_at_utc": now_utc,
                "status_note": str(spec["unsupported_reason"]),
            }
            for ag in ANTIGEN_GENES
        ]
        per_task_cache.write_text(json.dumps(fail_rows, indent=2), encoding="utf-8")
        ckpt.save_stage(pid, status="completed", outputs=[per_task_cache], notes="skipped_missing_input")
        return fail_rows, False, {"unsupported_reason": spec["unsupported_reason"]}

    prompt = build_cellgemma_prompt(
        perturbation_text=spec["prompt_fragment"],
        genes=bundle.genes,
        ctrl_expr=ctrl_vec,
        baseline_expr=mean_base,
        top_k=top_k,
    )
    wrapped = wrap_gemma4_non_conversational_turn(prompt)
    inputs = tokenizer(wrapped, return_tensors="pt", add_special_tokens=False).to(model.device)
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")

    lfc_runs: list[np.ndarray] = []
    expr_runs: list[np.ndarray] = []
    emissions_per_run: list[dict[str, dict[str, Any]]] = []
    try:
        if torch.cuda.is_available():
            torch.cuda.reset_peak_memory_stats(0)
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
            emissions_per_run.append(
                inspect_stage1_target_emissions(
                    generated_text=gen_txt,
                    genes=bundle.genes,
                    target_genes=ANTIGEN_GENES,
                )
            )
            p_expr, lfc_vec, _ = reconstruct_continuous_expression(
                generated_text=gen_txt,
                genes=bundle.genes,
                ctrl_expr=ctrl_vec,
                baseline_expr=mean_base,
                decoder=bundle.decoder,
            )
            validate_stage1_stage2_outputs(
                predicted_expr=p_expr,
                predicted_lfc=lfc_vec,
                genes=bundle.genes,
                decoder_input_dim=bundle.decoder.input_dim,
                required_targets=ANTIGEN_GENES,
            )
            expr_runs.append(p_expr)
            lfc_runs.append(lfc_vec)
    except Exception as run_exc:
        if "out of memory" in str(run_exc).lower() and torch.cuda.is_available():
            torch.cuda.empty_cache()
        err_rows = [
            {
                "perturbation_id": pid,
                "experiment_stage": "pilot" if pid in PHASE7_PILOT_IDS else "full_suite",
                "perturbation_type": t["perturbation_type"],
                "perturbation_target": t["perturbation_target"],
                "drug_name": t["drug_name"],
                "smiles_verified": t.get("smiles") or "",
                "decoder": dec_name,
                "decoder_context": dec_spec.training_context,
                "b_all_context_match": dec_spec.is_b_all_matched,
                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                "target_antigen": ag,
                "execution_status": "failed_runtime",
                "cd19_source_rank": norm_stats["antigen_source_ranks"].get("CD19"),
                "cd19_in_source_prompt": norm_stats.get("cd19_in_top_1000_source", False),
                "antigen_source_rank": norm_stats["antigen_source_ranks"].get(ag),
                "antigen_in_source_prompt": bool(
                    norm_stats["antigen_source_ranks"].get(ag) is not None
                    and norm_stats["antigen_source_ranks"][ag] <= top_k
                ),
                "antigen_in_mean_global_prompt": bool(mg_ranks.get(ag) is not None and mg_ranks[ag] <= top_k),
                "stage1_emitted_in_target": False,
                "stage1_emission_rate": float("nan"),
                "prediction_mode": "failed_runtime",
                "predicted_expression": float("nan"),
                "predicted_log2_fc": float("nan"),
                "mean_global_baseline_lfc": float("nan"),
                "uncertainty_std": float("nan"),
                "sign_agreement_fraction": float("nan"),
                "n_repeats": len(lfc_runs),
                "input_data_id": baseline_source,
                "input_normalization_mode": norm_mode,
                "top_k": top_k,
                "model_id": MODEL_ID,
                "model_revision": model_revision,
                "checkpoint_sha256": "",
                "gpu_vram_peak_gb": float("nan"),
                "executed_at_utc": now_utc,
                "status_note": f"{type(run_exc).__name__}: {run_exc}",
            }
            for ag in ANTIGEN_GENES
        ]
        return err_rows, False, {"error": f"{type(run_exc).__name__}: {run_exc}"}

    peak_gb = (
        round(float(torch.cuda.max_memory_allocated(0)) / (1024**3), 2)
        if torch.cuda.is_available()
        else float("nan")
    )
    unc = summarize_repeated_predictions(lfc_runs, bundle.genes, ANTIGEN_GENES)
    mean_expr_mat = np.mean(np.vstack(expr_runs), axis=0)
    mean_delta_vec = mean_base - ctrl_vec
    g2i = {g: i for i, g in enumerate(bundle.genes)}
    task_rows = []
    for ag in ANTIGEN_GENES:
        u = unc[ag]
        pred_ex = float(mean_expr_mat[g2i[ag]]) if ag in g2i else float("nan")
        mg_lfc = float(mean_delta_vec[g2i[ag]]) if ag in g2i else float("nan")
        emit_rate = float(np.mean([1.0 if r[ag]["stage1_emitted"] else 0.0 for r in emissions_per_run]))
        any_emitted = emit_rate > 0.0
        ag_sr = norm_stats["antigen_source_ranks"].get(ag)
        ag_in_src = bool(ag_sr is not None and ag_sr <= top_k)
        ag_in_mg = bool(mg_ranks.get(ag) is not None and mg_ranks[ag] <= top_k)
        pred_mode = "stage1_residual_deg" if any_emitted else "mean_global_fallback_no_residual"
        task_rows.append(
            {
                "perturbation_id": pid,
                "experiment_stage": "pilot" if pid in PHASE7_PILOT_IDS else "full_suite",
                "perturbation_type": t["perturbation_type"],
                "perturbation_target": t["perturbation_target"],
                "drug_name": t["drug_name"],
                "smiles_verified": t.get("smiles") or "",
                "decoder": dec_name,
                "decoder_context": dec_spec.training_context,
                "b_all_context_match": dec_spec.is_b_all_matched,
                "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                "target_antigen": ag,
                "execution_status": "executed" if u["in_decoder_vocab"] else "skipped_missing_input",
                "cd19_source_rank": norm_stats["antigen_source_ranks"].get("CD19"),
                "cd19_in_source_prompt": norm_stats.get("cd19_in_top_1000_source", False),
                "antigen_source_rank": ag_sr,
                "antigen_in_source_prompt": ag_in_src,
                "antigen_in_mean_global_prompt": ag_in_mg,
                "stage1_emitted_in_target": any_emitted,
                "stage1_emission_rate": round(emit_rate, 3),
                "prediction_mode": pred_mode,
                "predicted_expression": pred_ex,
                "predicted_log2_fc": u["mean_lfc"],
                "mean_global_baseline_lfc": mg_lfc,
                "uncertainty_std": u["std_lfc"],
                "sign_agreement_fraction": u["sign_agreement_fraction"],
                "n_repeats": u["n_repeats"],
                "input_data_id": baseline_source,
                "input_normalization_mode": norm_mode,
                "top_k": top_k,
                "model_id": MODEL_ID,
                "model_revision": model_revision,
                "checkpoint_sha256": "",
                "gpu_vram_peak_gb": peak_gb,
                "executed_at_utc": now_utc,
                "status_note": f"OUT_OF_CONTEXT_FOR_B_ALL ({dec_name}); mode={pred_mode}; cov={map_stats['coverage_fraction']}",
            }
        )
    sha_hex = hashlib.sha256(json.dumps(task_rows, indent=2).encode("utf-8")).hexdigest()
    for tr in task_rows:
        tr["checkpoint_sha256"] = sha_hex
    per_task_cache.write_text(json.dumps(task_rows, indent=2), encoding="utf-8")
    ckpt.save_stage(pid, status="completed", outputs=[per_task_cache], notes=f"executed sha256={sha_hex[:12]}")
    return task_rows, True, {"peak_vram_gb": peak_gb, "cd19_rank": norm_stats["antigen_source_ranks"].get("CD19")}


def run_phase8_cellgemma_inference(
    *,
    settings: AppSettings | None = None,
    execute_model: bool = False,
    allow_model_download: bool = False,
    allow_pilot_only: bool = False,
    query_live_hf: bool = True,
    fetch_decoder_jsons: bool = True,
    genetic_decoder: str = "jurkat",
    drug_decoder: str = "tahoe",
    top_k: int = OFFICIAL_TOP_K,
    n_repeats: int = 3,
    random_seed: int = 42,
    models_cache_dir: Path | None = None,
    checkpoint_dir: Path | None = None,
    resume_from_checkpoint: bool = True,
    run_visibility_audit: bool = True,
    model_revision: str = PINNED_CELLGEMMA_REVISION,
) -> dict[str, Any]:
    """Execute Phase 8 pilot-gated CellGemma inference on CD19-visible B-ALL baseline (top_k=1000)."""
    cfg = settings or get_settings()
    p8_dir = cfg.reports_dir / "phase8"
    p8_dir.mkdir(parents=True, exist_ok=True)
    ref_cg_dir = cfg.raw_data_dir / "reference" / "cellgemma"
    dec_cache_dir = (models_cache_dir / "decoders") if models_cache_dir else (ref_cg_dir / "decoders")

    np.random.seed(random_seed)
    hw = audit_phase7_runtime(settings=cfg, save_report=False)
    (p8_dir / "phase8_runtime_report.json").write_text(json.dumps(hw, indent=2) + "\n", encoding="utf-8")
    feas = hw["cellgemma_feasibility"]
    p6_model_chk = hw.get("phase6_model_compatibility", {})

    kg_cache = (models_cache_dir or ref_cg_dir) / "kg_sentences.json"
    kg_map = load_or_fetch_kg_sentences(kg_cache, allow_download=bool(allow_model_download))

    dec_compat = build_phase5_decoder_compatibility(
        cache_dir=dec_cache_dir,
        output_path=p8_dir / "phase8_decoder_compatibility.json",
        query_live_hf=query_live_hf,
        fetch_decoder_jsons=fetch_decoder_jsons,
        kg_sentences_map=kg_map if kg_map else None,
    )
    vis_audit = (
        run_phase8_cd19_visibility_audit(
            settings=cfg,
            decoders=(genetic_decoder, drug_decoder),
        )
        if run_visibility_audit
        else None
    )

    tasks = build_phase5_perturbation_tasks(
        settings=cfg,
        genetic_decoder=genetic_decoder,
        drug_decoder=drug_decoder,
    )
    raw_baseline_dict, baseline_source, base_meta = select_best_official_top1k_baseline(cfg)
    input_is_log2 = bool(base_meta.get("input_is_log2", False))
    norm_mode = f"raw_counts_decoder_subset_10k_log1p_topk_{top_k}"

    # Precompute exact Source & Mean Global prompt visibility ranks for both decoders
    dec_rank_lookup: dict[str, dict[str, Any]] = {}
    for dec_name in (genetic_decoder, drug_decoder):
        md_p = dec_cache_dir / dec_name / "mean_delta_global.json"
        if md_p.exists():
            md_map = {str(k).upper(): float(v) for k, v in json.loads(md_p.read_text(encoding="utf-8")).items()}
            d_genes = sorted(md_map.keys())
            b10k, b_st = subset_and_normalize_to_10k_log1p(
                raw_baseline_dict,
                d_genes,
                input_is_log2=input_is_log2,
                top_k=top_k,
            )
            c_vec, _ = align_expression_to_decoder_genes(b10k, d_genes)
            mg_vec = compute_mean_global_baseline(c_vec, d_genes, md_map)
            mg_ord = [d_genes[i] for i in np.argsort(mg_vec)[::-1] if mg_vec[i] > 0.0]
            mg_ranks = {ag: (mg_ord.index(ag) + 1 if ag in mg_ord else None) for ag in ANTIGEN_GENES}
            dec_rank_lookup[dec_name] = {
                "src_ranks": b_st["antigen_source_ranks"],
                "mg_ranks": mg_ranks,
            }
        else:
            dec_rank_lookup[dec_name] = {"src_ranks": {}, "mg_ranks": {}}

    ckpt = CheckpointManager(
        checkpoint_dir or (cfg.project_root / "checkpoints" / "phase8" / "cellgemma_tasks"),
        random_seed=random_seed,
    )
    gemma4_ok = bool(p6_model_chk.get("gemma4_transformers_compatible", False))
    raw_gpu_ok = bool(feas["bf16_supported"] or feas["quantized_4bit_supported"])
    can_attempt = bool(execute_model and allow_model_download and raw_gpu_ok and gemma4_ok)

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    rows: list[dict[str, Any]] = []
    executed_count = 0
    inference_executed = False
    pilot_passed = False
    pilot_details: dict[str, Any] = {"pilot_ids": list(PHASE7_PILOT_IDS), "pilot_passed": False}
    load_info: dict[str, Any] = {}
    status_reason = ""

    def _append_unexecuted_task(t: dict[str, Any], st: str, note: str) -> None:
        dec_name = t["decoder"]
        dec_spec = validate_decoder_name(dec_name)
        rk = dec_rank_lookup.get(dec_name, {"src_ranks": {}, "mg_ranks": {}})
        sr_map = rk["src_ranks"]
        mr_map = rk["mg_ranks"]
        smiles_ok = True if t["perturbation_type"] != "small_molecule" else bool(t.get("smiles"))
        final_st = "skipped_missing_input" if not smiles_ok else st
        cd19_sr = sr_map.get("CD19")
        for ag in ANTIGEN_GENES:
            ag_sr = sr_map.get(ag)
            ag_mr = mr_map.get(ag)
            rows.append(
                {
                    "perturbation_id": t["perturbation_id"],
                    "experiment_stage": "pilot" if t["perturbation_id"] in PHASE7_PILOT_IDS else "full_suite",
                    "perturbation_type": t["perturbation_type"],
                    "perturbation_target": t["perturbation_target"],
                    "drug_name": t["drug_name"],
                    "smiles_verified": t.get("smiles") or "",
                    "decoder": dec_name,
                    "decoder_context": dec_spec.training_context,
                    "b_all_context_match": dec_spec.is_b_all_matched,
                    "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                    "target_antigen": ag,
                    "execution_status": final_st,
                    "cd19_source_rank": cd19_sr,
                    "cd19_in_source_prompt": bool(cd19_sr is not None and cd19_sr <= top_k),
                    "antigen_source_rank": ag_sr,
                    "antigen_in_source_prompt": bool(ag_sr is not None and ag_sr <= top_k),
                    "antigen_in_mean_global_prompt": bool(ag_mr is not None and ag_mr <= top_k),
                    "stage1_emitted_in_target": False,
                    "stage1_emission_rate": float("nan"),
                    "prediction_mode": "not_executed",
                    "predicted_expression": float("nan"),
                    "predicted_log2_fc": float("nan"),
                    "mean_global_baseline_lfc": float("nan"),
                    "uncertainty_std": float("nan"),
                    "sign_agreement_fraction": float("nan"),
                    "n_repeats": 0,
                    "input_data_id": baseline_source,
                    "input_normalization_mode": norm_mode,
                    "top_k": top_k,
                    "model_id": MODEL_ID,
                    "model_revision": model_revision,
                    "checkpoint_sha256": "",
                    "gpu_vram_peak_gb": float("nan"),
                    "executed_at_utc": now_utc,
                    "status_note": note,
                }
            )

    if not can_attempt:
        if feas.get("recommended_execution_mode") == "skipped_model_incompatible" or (hw.get("cuda_available") and not gemma4_ok):
            row_status = "skipped_model_incompatible"
            status_reason = str(p6_model_chk.get("gemma4_compatibility_note") or "Incompatible transformers for gemma4_text.")
        elif not raw_gpu_ok:
            row_status = "skipped_hardware"
            status_reason = f"Hardware gate blocked GPU inference: {feas['feasibility_note']}"
        elif not execute_model:
            row_status = "not_executed"
            status_reason = "execute_model=False; CellGemma cloud execution deferred pending user Colab/Kaggle GPU run."
        else:
            row_status = "skipped_hardware"
            status_reason = "allow_model_download=False; 15.46 GB weights were not downloaded."
        pilot_details["status"] = row_status
        pilot_details["note"] = status_reason
        for t in tasks:
            _append_unexecuted_task(t, row_status, status_reason)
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
                model_revision=model_revision,
            )
            dec_cache: dict[str, Any] = {}
            pilot_tasks = [t for t in tasks if t["perturbation_id"] in PHASE7_PILOT_IDS]
            rest_tasks = [t for t in tasks if t["perturbation_id"] not in PHASE7_PILOT_IDS]
            pilot_ok_flags: list[bool] = []
            pilot_tele: dict[str, Any] = {}
            for pt in pilot_tasks:
                trows, ok, meta = _execute_phase8_single_task(
                    t=pt,
                    model=model,
                    tokenizer=tokenizer,
                    kg_map=kg_map,
                    dec_cache=dec_cache,
                    dec_cache_dir=dec_cache_dir,
                    raw_baseline_dict=raw_baseline_dict,
                    baseline_source=baseline_source,
                    input_is_log2=input_is_log2,
                    top_k=top_k,
                    ckpt=ckpt,
                    n_repeats=n_repeats,
                    model_revision=model_revision,
                    now_utc=now_utc,
                    resume_from_checkpoint=resume_from_checkpoint,
                )
                rows.extend(trows)
                pilot_ok_flags.append(ok)
                pilot_tele[pt["perturbation_id"]] = meta
                if ok:
                    executed_count += 1
                    inference_executed = True

            pilot_passed = bool(pilot_tasks) and all(pilot_ok_flags)
            pilot_details = {
                "pilot_ids": [t["perturbation_id"] for t in pilot_tasks],
                "pilot_passed": pilot_passed,
                "status": "executed" if pilot_passed else "failed_runtime",
                "telemetry": pilot_tele,
            }
            if pilot_passed and not allow_pilot_only:
                for rt in rest_tasks:
                    trows, ok, _ = _execute_phase8_single_task(
                        t=rt,
                        model=model,
                        tokenizer=tokenizer,
                        kg_map=kg_map,
                        dec_cache=dec_cache,
                        dec_cache_dir=dec_cache_dir,
                        raw_baseline_dict=raw_baseline_dict,
                        baseline_source=baseline_source,
                        input_is_log2=input_is_log2,
                        top_k=top_k,
                        ckpt=ckpt,
                        n_repeats=n_repeats,
                        model_revision=model_revision,
                        now_utc=now_utc,
                        resume_from_checkpoint=resume_from_checkpoint,
                    )
                    rows.extend(trows)
                    if ok:
                        executed_count += 1
                        inference_executed = True
                status_reason = f"Pilot passed (2/2) and suite executed {executed_count}/{len(tasks)} on CD19-visible baseline."
            else:
                stop_msg = (
                    "allow_pilot_only=True; halted cleanly after 2/2 pilot perturbations."
                    if (pilot_passed and allow_pilot_only)
                    else "Pilot gate failed; remaining 11 perturbations safely marked not_executed."
                )
                status_reason = stop_msg
                for rt in rest_tasks:
                    _append_unexecuted_task(rt, "not_executed", stop_msg)
        except Exception as load_exc:
            status_reason = f"{type(load_exc).__name__}: {load_exc}"
            err_code = "skipped_model_incompatible" if ("incompatible" in status_reason.lower() or "gemma4" in status_reason.lower()) else "failed_runtime"
            pilot_details = {"pilot_ids": list(PHASE7_PILOT_IDS), "pilot_passed": False, "status": err_code, "note": status_reason}
            if not rows:
                for t in tasks:
                    _append_unexecuted_task(t, err_code, status_reason)

    pred_df = pd.DataFrame(rows)
    assert set(pred_df["execution_status"].unique()).issubset(PHASE6_VALID_STATUSES)
    pred_csv = p8_dir / "phase8_cellgemma_predictions.csv"
    pred_df.to_csv(pred_csv, index=False)

    pilot_json = p8_dir / "phase8_pilot_status.json"
    pilot_json.write_text(json.dumps(pilot_details, indent=2) + "\n", encoding="utf-8")

    inf_manifest = {
        "generated_at_utc": now_utc,
        "model_id": MODEL_ID,
        "model_revision": model_revision,
        "weights_downloaded": bool(load_info),
        "cellgemma_inference_executed": inference_executed,
        "cloud_execution_status": "executed_in_cloud" if inference_executed else "deferred",
        "pilot_passed": pilot_passed,
        "executed_perturbations": executed_count,
        "planned_perturbations": len(tasks),
        "genetic_decoder": genetic_decoder,
        "drug_decoder": drug_decoder,
        "b_all_decoder_exists": False,
        "baseline_input_id": baseline_source,
        "input_normalization_mode": norm_mode,
        "top_k": top_k,
        "cd19_visible_in_primary_baseline": bool(
            pred_df["cd19_in_source_prompt"].all() if not pred_df.empty else False
        ),
        "cd19_source_ranks": {d: dec_rank_lookup[d]["src_ranks"].get("CD19") for d in (genetic_decoder, drug_decoder)},
        "cd19_mean_global_ranks": {d: dec_rank_lookup[d]["mg_ranks"].get("CD19") for d in (genetic_decoder, drug_decoder)},
        "hardware_feasibility": feas,
        "model_compatibility": p6_model_chk,
        "load_info": load_info,
        "status_note": status_reason,
    }
    manifest_p = p8_dir / "phase8_cellgemma_manifest.json"
    manifest_p.write_text(json.dumps(inf_manifest, indent=2) + "\n", encoding="utf-8")

    return {
        "cellgemma_inference_executed": inference_executed,
        "weights_downloaded": bool(load_info),
        "pilot_passed": pilot_passed,
        "executed_perturbations": executed_count,
        "planned_perturbations": len(tasks),
        "predictions_df": pred_df,
        "predictions_csv": str(pred_csv),
        "pilot_json": str(pilot_json),
        "visibility_audit": vis_audit,
        "manifest": inf_manifest,
        "manifest_json": str(manifest_p),
        "decoder_compatibility": dec_compat,
    }
