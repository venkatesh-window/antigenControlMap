"""End-to-end CellGemma perturbation runner with graceful CPU/low-VRAM fallback."""

from __future__ import annotations

from datetime import datetime, timezone
import gc
import json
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
from src.cellgemma.model_loader import (
    load_cellgemma_stage1_model,
    load_expression_decoder,
    resolve_model_input_device,
)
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
    explicit_snapshot_download: bool = False,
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
    explicit_snapshot_download: bool = False,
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


def _build_safe_eos_token_ids(tokenizer: Any, eot_token: str = "<turn|>") -> Any:
    """Return validated EOS token ID list excluding None, negatives, and unk_token_id."""
    eos_id = getattr(tokenizer, "eos_token_id", None)
    unk_id = getattr(tokenizer, "unk_token_id", None)
    try:
        eot_id = tokenizer.convert_tokens_to_ids(eot_token)
    except Exception:
        eot_id = None
    valid: list[int] = []
    for cand in (eos_id, eot_id):
        if isinstance(cand, int) and cand >= 0 and (unk_id is None or cand != unk_id) and cand not in valid:
            valid.append(cand)
    if not valid:
        return eos_id
    return valid if len(valid) > 1 else valid[0]


def _append_raw_output_jsonl(path: Path | None, record: dict[str, Any]) -> None:
    if path is None:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(record) + "\n")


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
    max_new_tokens: int = 8192,
    repeat_seeds: tuple[int, ...] | list[int] | None = None,
    base_seed: int = 42,
    raw_outputs_path: Path | None = None,
    per_repeat_rows_out: list[dict[str, Any]] | None = None,
) -> tuple[list[dict[str, Any]], bool, dict[str, Any]]:
    """Execute one Phase 8 task on visible CD19 B-ALL baseline and audit Stage 1 emission vs fallback."""
    import hashlib
    import time
    import traceback
    import torch

    task_t0 = time.perf_counter()
    seeds_seq = [int(s) for s in repeat_seeds] if repeat_seeds else [int(base_seed) + i for i in range(max(1, n_repeats))]
    seeds_str = ";".join(str(s) for s in seeds_seq)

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
    input_dev = resolve_model_input_device(model)
    inputs = tokenizer(wrapped, return_tensors="pt", add_special_tokens=False).to(input_dev)
    safe_eos = _build_safe_eos_token_ids(tokenizer, "<turn|>")
    g2i_all = {g: i for i, g in enumerate(bundle.genes)}

    lfc_runs: list[np.ndarray] = []
    expr_runs: list[np.ndarray] = []
    emissions_per_run: list[dict[str, dict[str, Any]]] = []
    deg_counts: list[int] = []
    raw_chars_per_run: list[int] = []
    deg_preview_tokens: list[str] = []
    try:
        if torch.cuda.is_available() and torch.cuda.device_count() > 0:
            for dev_i in range(torch.cuda.device_count()):
                torch.cuda.reset_peak_memory_stats(dev_i)
        for rep_i, rep_seed in enumerate(seeds_seq):
            rep_t0 = time.perf_counter()
            torch.manual_seed(rep_seed)
            if torch.cuda.is_available():
                torch.cuda.manual_seed_all(rep_seed)
            with torch.no_grad():
                out_ids = model.generate(
                    **inputs,
                    max_new_tokens=int(max_new_tokens),
                    do_sample=True,
                    temperature=0.7,
                    pad_token_id=tokenizer.pad_token_id,
                    eos_token_id=safe_eos,
                )
            gen_txt = tokenizer.decode(
                out_ids[0, inputs["input_ids"].shape[1] :], skip_special_tokens=True
            ).strip()
            rep_em = inspect_stage1_target_emissions(
                generated_text=gen_txt,
                genes=bundle.genes,
                target_genes=ANTIGEN_GENES,
            )
            emissions_per_run.append(rep_em)
            p_expr, lfc_vec, p_stats = reconstruct_continuous_expression(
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
            rep_runtime = round(float(time.perf_counter() - rep_t0), 2)
            rep_deg_cnt = int(p_stats.get("n_up", 0)) + int(p_stats.get("n_down", 0))
            expr_runs.append(p_expr)
            lfc_runs.append(lfc_vec)
            deg_counts.append(rep_deg_cnt)
            raw_chars_per_run.append(int(len(gen_txt)))
            if rep_i == 0:
                deg_preview_tokens = [tok for tok in gen_txt.split() if tok[:1] in {"+", "-"}][:16]
            rep_peak_gb = (
                round(sum(float(torch.cuda.max_memory_allocated(i)) for i in range(torch.cuda.device_count())) / (1024**3), 2)
                if (torch.cuda.is_available() and torch.cuda.device_count() > 0)
                else float("nan")
            )
            emitted_ags = [ag for ag in ANTIGEN_GENES if rep_em.get(ag, {}).get("stage1_emitted")]
            _append_raw_output_jsonl(
                raw_outputs_path,
                {
                    "perturbation_id": pid,
                    "decoder": dec_name,
                    "repeat_index": rep_i,
                    "random_seed": rep_seed,
                    "max_new_tokens": int(max_new_tokens),
                    "prompt_char_len": int(len(wrapped)),
                    "raw_output_chars": int(len(gen_txt)),
                    "raw_generated_text": gen_txt,
                    "parsed_deg_count": rep_deg_cnt,
                    "emitted_antigens": emitted_ags,
                    "runtime_seconds": rep_runtime,
                    "gpu_vram_peak_gb": rep_peak_gb if np.isfinite(rep_peak_gb) else None,
                    "model_id": MODEL_ID,
                    "model_revision": model_revision,
                    "executed_at_utc": now_utc,
                },
            )
            if per_repeat_rows_out is not None:
                for ag in ANTIGEN_GENES:
                    in_vocab = ag in g2i_all
                    em_flag = bool(rep_em.get(ag, {}).get("stage1_emitted", False))
                    if not in_vocab:
                        r_st, r_cat = "skipped_missing_input", "skipped_missing_input"
                    elif em_flag:
                        r_st, r_cat = "executed", "genuine_stage1_residual_prediction"
                    else:
                        r_st, r_cat = "executed", "mean_global_fallback_only"
                    per_repeat_rows_out.append({
                        "perturbation_id": pid,
                        "decoder": dec_name,
                        "decoder_training_context": dec_spec.training_context,
                        "b_all_decoder_match": dec_spec.is_b_all_matched,
                        "is_out_of_context_for_ball": not dec_spec.is_b_all_matched,
                        "target_antigen": ag,
                        "repeat_index": rep_i,
                        "random_seed": rep_seed,
                        "max_new_tokens": int(max_new_tokens),
                        "execution_status": r_st,
                        "prediction_category": r_cat,
                        "stage1_emitted_in_target": em_flag,
                        "mean_global_fallback_used": (r_cat == "mean_global_fallback_only") if r_st == "executed" else None,
                        "predicted_expression": float(p_expr[g2i_all[ag]]) if in_vocab else float("nan"),
                        "predicted_log2_fc": float(lfc_vec[g2i_all[ag]]) if in_vocab else float("nan"),
                        "runtime_seconds": rep_runtime,
                        "gpu_vram_peak_gb": rep_peak_gb,
                        "model_id": MODEL_ID,
                        "model_revision": model_revision,
                        "executed_at_utc": now_utc,
                    })
    except Exception as run_exc:
        if "out of memory" in str(run_exc).lower() and torch.cuda.is_available():
            torch.cuda.empty_cache()
        err_file = ckpt.checkpoint_dir / f"{pid}_runtime_error.json"
        err_file.parent.mkdir(parents=True, exist_ok=True)
        err_file.write_text(
            json.dumps(
                {
                    "perturbation_id": pid,
                    "decoder": dec_name,
                    "model_revision": model_revision,
                    "max_new_tokens": int(max_new_tokens),
                    "repeat_seeds": seeds_seq,
                    "completed_repeats": len(lfc_runs),
                    "error_type": type(run_exc).__name__,
                    "error_message": str(run_exc),
                    "traceback": traceback.format_exc(),
                    "recorded_at_utc": now_utc,
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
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
                "stage1_parsed_deg_count": 0,
                "stage1_preview_tokens": "",
                "prediction_mode": "failed_runtime",
                "prediction_category": "failed_inference",
                "baseline_antigen_expression": float("nan"),
                "predicted_expression": float("nan"),
                "predicted_log2_fc": float("nan"),
                "mean_global_baseline_lfc": float("nan"),
                "uncertainty_std": float("nan"),
                "sign_agreement_fraction": float("nan"),
                "n_repeats": len(lfc_runs),
                "random_seed": seeds_seq[0],
                "repeat_seeds_used": seeds_str,
                "runtime_seconds": float("nan"),
                "perturbation_spec_preview": str(spec.get("prompt_fragment") or "")[:180].replace("\n", " | "),
                "stage1_raw_output_chars": 0,
                "input_data_id": baseline_source,
                "input_normalization_mode": norm_mode,
                "top_k": top_k,
                "model_id": MODEL_ID,
                "model_revision": model_revision,
                "checkpoint_sha256": "",
                "gpu_vram_peak_gb": float("nan"),
                "executed_at_utc": now_utc,
                "status_note": f"{type(run_exc).__name__}: {run_exc} (traceback: {err_file.name})",
            }
            for ag in ANTIGEN_GENES
        ]
        return err_rows, False, {"error": f"{type(run_exc).__name__}: {run_exc}", "error_log_path": str(err_file)}

    if torch.cuda.is_available() and torch.cuda.device_count() > 0:
        peak_gb = round(
            sum(float(torch.cuda.max_memory_allocated(i)) for i in range(torch.cuda.device_count())) / (1024**3),
            2,
        )
    else:
        peak_gb = float("nan")
    raw_char_len = int(max(raw_chars_per_run)) if raw_chars_per_run else 0
    task_runtime_sec = round(float(time.perf_counter() - task_t0), 2)
    spec_preview = str(spec.get("prompt_fragment") or "")[:180].replace("\n", " | ")
    unc = summarize_repeated_predictions(lfc_runs, bundle.genes, ANTIGEN_GENES)
    mean_expr_mat = np.mean(np.vstack(expr_runs), axis=0)
    mean_delta_vec = mean_base - ctrl_vec
    mean_deg_count = int(round(float(np.mean(deg_counts)))) if deg_counts else 0
    preview_str = " ".join(deg_preview_tokens)
    g2i = {g: i for i, g in enumerate(bundle.genes)}
    task_rows = []
    for ag in ANTIGEN_GENES:
        u = unc[ag]
        base_ag_expr = float(ctrl_vec[g2i[ag]]) if ag in g2i else float("nan")
        pred_ex = float(mean_expr_mat[g2i[ag]]) if ag in g2i else float("nan")
        mg_lfc = float(mean_delta_vec[g2i[ag]]) if ag in g2i else float("nan")
        emit_rate = float(np.mean([1.0 if r[ag]["stage1_emitted"] else 0.0 for r in emissions_per_run]))
        any_emitted = emit_rate > 0.0
        ag_sr = norm_stats["antigen_source_ranks"].get(ag)
        ag_in_src = bool(ag_sr is not None and ag_sr <= top_k)
        ag_in_mg = bool(mg_ranks.get(ag) is not None and mg_ranks[ag] <= top_k)
        pred_mode = "stage1_residual_deg" if any_emitted else "mean_global_fallback_no_residual"
        if not u["in_decoder_vocab"]:
            ex_st = "skipped_missing_input"
            pred_cat = "skipped_missing_input"
        elif any_emitted:
            ex_st = "executed"
            pred_cat = "genuine_stage1_residual_prediction"
        else:
            ex_st = "executed"
            pred_cat = "mean_global_fallback_only"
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
                "execution_status": ex_st,
                "cd19_source_rank": norm_stats["antigen_source_ranks"].get("CD19"),
                "cd19_in_source_prompt": norm_stats.get("cd19_in_top_1000_source", False),
                "antigen_source_rank": ag_sr,
                "antigen_in_source_prompt": ag_in_src,
                "antigen_in_mean_global_prompt": ag_in_mg,
                "stage1_emitted_in_target": any_emitted,
                "stage1_emission_rate": round(emit_rate, 3),
                "stage1_parsed_deg_count": mean_deg_count,
                "stage1_preview_tokens": preview_str,
                "prediction_mode": pred_mode,
                "prediction_category": pred_cat,
                "baseline_antigen_expression": base_ag_expr,
                "predicted_expression": pred_ex,
                "predicted_log2_fc": u["mean_lfc"],
                "mean_global_baseline_lfc": mg_lfc,
                "uncertainty_std": u["std_lfc"],
                "sign_agreement_fraction": u["sign_agreement_fraction"],
                "n_repeats": u["n_repeats"],
                "random_seed": seeds_seq[0],
                "repeat_seeds_used": seeds_str,
                "runtime_seconds": task_runtime_sec,
                "perturbation_spec_preview": spec_preview,
                "stage1_raw_output_chars": raw_char_len,
                "raw_output_chars_per_repeat": ";".join(str(x) for x in raw_chars_per_run),
                "deg_counts_per_repeat": ";".join(str(x) for x in deg_counts),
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
    return task_rows, True, {
        "peak_vram_gb": peak_gb,
        "cd19_rank": norm_stats["antigen_source_ranks"].get("CD19"),
        "stage1_parsed_deg_count": mean_deg_count,
        "cd19_stage1_emitted": any(r["target_antigen"] == "CD19" and r["stage1_emitted_in_target"] for r in task_rows),
    }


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
    explicit_snapshot_download: bool = False,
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


def evaluate_phase9_pilot_go_no_go_gate(
    *,
    pilot_rows: list[dict[str, Any]],
    hw_report: dict[str, Any],
    load_info: dict[str, Any],
    model_loaded: bool,
) -> dict[str, Any]:
    """Evaluate all 7 technical execution criteria after Pilot A (ZNF143 jurkat) + Pilot B (Panobinostat tahoe).

    IMPORTANT: Passing this gate confirms technical execution only (`GO_TECHNICAL_PILOT_ONLY`).
    It does NOT establish B-ALL context validity, CD19 restoration, or therapeutic efficacy.
    Use `evaluate_phase9_ball_prediction_eligibility_gate()` separately for B-ALL context eligibility.
    """
    df = pd.DataFrame(pilot_rows) if pilot_rows else pd.DataFrame()
    effective_vram = hw_report.get("total_gpu_vram_gb") or hw_report.get("gpu_vram_gb")

    if df.empty:
        criteria = {
            "1_model_loaded_successfully": False,
            "2_both_pilots_completed": False,
            "3_stage1_stage2_outputs_parsed": False,
            "4_all_predictions_finite": False,
            "5_visibility_and_residual_vs_fallback_recorded": False,
            "6_no_duplicate_or_fabricated_records": False,
            "7_vram_within_free_tier_limit": False,
        }
        return {
            "passed": False,
            "decision": "NO_GO_STOP_AT_PILOT",
            "gate_scope": "TECHNICAL_EXECUTION_ONLY",
            "b_all_scientific_validity_established": False,
            "criteria": criteria,
            "failed_criteria": list(criteria.keys()),
            "reason": "No pilot rows available.",
        }

    if "execution_status" in df.columns:
        exec_df = df[df["execution_status"] == "executed"]
    else:
        exec_df = df.iloc[0:0]
    pids_ok = set(exec_df["perturbation_id"].unique()) if (not exec_df.empty and "perturbation_id" in exec_df.columns) else set()
    both_pilots_done = set(PHASE7_PILOT_IDS).issubset(pids_ok)

    ex_vals = (
        pd.to_numeric(exec_df["predicted_expression"], errors="coerce")
        if (not exec_df.empty and "predicted_expression" in exec_df.columns)
        else pd.Series([np.nan] * len(exec_df), dtype=float)
    )
    lfc_vals = (
        pd.to_numeric(exec_df["predicted_log2_fc"], errors="coerce")
        if (not exec_df.empty and "predicted_log2_fc" in exec_df.columns)
        else pd.Series([np.nan] * len(exec_df), dtype=float)
    )
    all_finite = bool(
        not exec_df.empty
        and bool(np.all(np.isfinite(ex_vals.to_numpy(dtype=float))))
        and bool(np.all(np.isfinite(lfc_vals.to_numpy(dtype=float))))
    )
    deg_parsed = bool(
        not exec_df.empty
        and ("stage1_parsed_deg_count" in exec_df.columns)
        and bool(exec_df["stage1_parsed_deg_count"].notna().all())
    )
    vis_tracked = bool(
        not df.empty
        and "cd19_in_source_prompt" in df.columns
        and "prediction_category" in df.columns
        and df["prediction_category"].notna().all()
    )
    if "perturbation_id" in df.columns and "target_antigen" in df.columns:
        no_dups = bool(df.duplicated(subset=["perturbation_id", "target_antigen"]).sum() == 0)
    else:
        no_dups = False

    peak_vals = (
        pd.to_numeric(exec_df["gpu_vram_peak_gb"], errors="coerce").dropna()
        if (not exec_df.empty and "gpu_vram_peak_gb" in exec_df.columns)
        else pd.Series(dtype=float)
    )
    peak_max = float(peak_vals.max()) if not peak_vals.empty else None
    if effective_vram is not None and peak_max is not None:
        vram_ok = peak_max <= float(effective_vram)
    else:
        vram_ok = bool(model_loaded and both_pilots_done)

    criteria = {
        "1_model_loaded_successfully": bool(model_loaded and bool(load_info)),
        "2_both_pilots_completed": both_pilots_done,
        "3_stage1_stage2_outputs_parsed": deg_parsed,
        "4_all_predictions_finite": all_finite,
        "5_visibility_and_residual_vs_fallback_recorded": vis_tracked,
        "6_no_duplicate_or_fabricated_records": no_dups,
        "7_vram_within_free_tier_limit": vram_ok,
    }
    passed = all(criteria.values())
    failed = [k for k, v in criteria.items() if not v]
    return {
        "passed": passed,
        "decision": "GO_TECHNICAL_PILOT_ONLY" if passed else "NO_GO_STOP_AT_PILOT",
        "gate_scope": "TECHNICAL_EXECUTION_ONLY",
        "b_all_scientific_validity_established": False,
        "criteria": criteria,
        "failed_criteria": failed,
        "peak_vram_gb": peak_max,
        "effective_vram_gb": effective_vram,
        "reason": (
            "All 7 technical pilot criteria verified (technical execution only; NOT B-ALL scientific validity)."
            if passed
            else f"Technical pilot gate blocked: {', '.join(failed)}"
        ),
    }


def _strict_bool_value(val: Any) -> bool | None:
    """Return True/False only for genuine Python/NumPy booleans; missing or ambiguous values return None."""
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    return None


def evaluate_phase9_ball_prediction_eligibility_gate(
    *,
    pilot_rows: list[dict[str, Any]],
    target_antigen: str = "CD19",
) -> dict[str, Any]:
    """Fail-closed eligibility gate verifying whether rows qualify as B-ALL-context residual predictions.

    IMPORTANT: Even passing this gate establishes decoder-context prediction eligibility ONLY.
    It does NOT establish experimental biological validation, surface CD19 restoration, or CAR-T efficacy.
    """
    target_sym = str(target_antigen or "CD19").strip().upper()
    empty_criteria = {
        "1_executed_target_rows_present": False,
        "2_b_all_context_match_true": False,
        "3_not_out_of_context_for_ball": False,
        "4_genuine_stage1_residual_category": False,
        "5_predictions_finite": False,
        "6_stage1_emitted_in_target_true": False,
        "7_target_visibility_recorded": False,
        "8_no_fallback_only_as_residual": False,
    }
    df = pd.DataFrame(pilot_rows) if pilot_rows else pd.DataFrame()
    if df.empty:
        return {
            "passed": False,
            "decision": "NOT_ELIGIBLE_FOR_BALL_PREDICTION",
            "gate_scope": "BALL_CONTEXT_PREDICTION_ELIGIBILITY_ONLY",
            "target_antigen": target_sym,
            "experimental_validation_proven": False,
            "antigen_restoration_proven": False,
            "evaluated_row_count": 0,
            "criteria": empty_criteria,
            "failed_criteria": list(empty_criteria.keys()),
            "reason": "No pilot rows available; B-ALL eligibility gate fails closed.",
        }

    if "execution_status" in df.columns and "target_antigen" in df.columns:
        target_mask = df["target_antigen"].astype(str).str.upper() == target_sym
        exec_df = df[target_mask & (df["execution_status"].astype(str) == "executed")]
    else:
        exec_df = df.iloc[0:0]

    has_exec_rows = not exec_df.empty

    if has_exec_rows and "b_all_context_match" in exec_df.columns:
        b_all_ok = all(_strict_bool_value(v) is True for v in exec_df["b_all_context_match"].tolist())
    else:
        b_all_ok = False

    if has_exec_rows and "is_out_of_context_for_ball" in exec_df.columns:
        not_ooc_ok = all(_strict_bool_value(v) is False for v in exec_df["is_out_of_context_for_ball"].tolist())
    else:
        not_ooc_ok = False

    if has_exec_rows and "prediction_category" in exec_df.columns:
        genuine_cat_ok = all(
            str(v) == "genuine_stage1_residual_prediction" for v in exec_df["prediction_category"].tolist()
        )
    else:
        genuine_cat_ok = False

    if has_exec_rows and "predicted_expression" in exec_df.columns and "predicted_log2_fc" in exec_df.columns:
        ex_v = pd.to_numeric(exec_df["predicted_expression"], errors="coerce")
        lfc_v = pd.to_numeric(exec_df["predicted_log2_fc"], errors="coerce")
        finite_ok = bool(
            ex_v.notna().all()
            and lfc_v.notna().all()
            and np.all(np.isfinite(ex_v.to_numpy(dtype=float)))
            and np.all(np.isfinite(lfc_v.to_numpy(dtype=float)))
        )
    else:
        finite_ok = False

    if has_exec_rows and "stage1_emitted_in_target" in exec_df.columns:
        emitted_ok = all(_strict_bool_value(v) is True for v in exec_df["stage1_emitted_in_target"].tolist())
    else:
        emitted_ok = False

    vis_col = None
    if target_sym == "CD19" and "cd19_in_source_prompt" in exec_df.columns:
        vis_col = "cd19_in_source_prompt"
    elif "antigen_in_source_prompt" in exec_df.columns:
        vis_col = "antigen_in_source_prompt"
    if has_exec_rows and vis_col is not None:
        vis_ok = all(_strict_bool_value(v) is not None for v in exec_df[vis_col].tolist())
    else:
        vis_ok = False

    if has_exec_rows and "prediction_category" in exec_df.columns:
        fb_clean = True
        fb_modes = {"mean_global_fallback", "mean_global_fallback_no_residual"}
        for _, row in exec_df.iterrows():
            cat = str(row.get("prediction_category", ""))
            if cat != "genuine_stage1_residual_prediction":
                fb_clean = False
                break
            if "prediction_mode" in exec_df.columns and str(row.get("prediction_mode", "")).strip().lower() in fb_modes:
                fb_clean = False
                break
            if "mean_global_fallback_used" in exec_df.columns and _strict_bool_value(row.get("mean_global_fallback_used")) is True:
                fb_clean = False
                break
    else:
        fb_clean = False

    criteria = {
        "1_executed_target_rows_present": has_exec_rows,
        "2_b_all_context_match_true": b_all_ok,
        "3_not_out_of_context_for_ball": not_ooc_ok,
        "4_genuine_stage1_residual_category": genuine_cat_ok,
        "5_predictions_finite": finite_ok,
        "6_stage1_emitted_in_target_true": emitted_ok,
        "7_target_visibility_recorded": vis_ok,
        "8_no_fallback_only_as_residual": fb_clean,
    }
    passed = all(criteria.values())
    failed = [k for k, v in criteria.items() if not v]
    return {
        "passed": passed,
        "decision": "ELIGIBLE_FOR_BALL_CONTEXT_REVIEW" if passed else "NOT_ELIGIBLE_FOR_BALL_PREDICTION",
        "gate_scope": "BALL_CONTEXT_PREDICTION_ELIGIBILITY_ONLY",
        "target_antigen": target_sym,
        "experimental_validation_proven": False,
        "antigen_restoration_proven": False,
        "evaluated_row_count": int(len(exec_df)),
        "criteria": criteria,
        "failed_criteria": failed,
        "reason": (
            f"All 8 B-ALL prediction eligibility criteria passed for {target_sym} "
            "(decoder-context eligibility only; does NOT prove antigen restoration or therapeutic efficacy)."
            if passed
            else f"B-ALL prediction eligibility gate blocked for {target_sym}: {', '.join(failed)}"
        ),
    }


def _classify_ingested_rows(df: pd.DataFrame) -> pd.DataFrame:
    """Ensure imported cloud CSV rows are strictly normalized, deduplicated, and never confuse fallback vs residual."""
    if df is None or df.empty:
        return pd.DataFrame()
    out = df.copy()
    if "prediction_category" not in out.columns:
        cats = []
        emitted_flags = []
        for _, r in out.iterrows():
            st = str(r.get("execution_status", "not_executed"))
            pmode = str(r.get("prediction_mode", "")).strip().lower()
            raw_emit = r.get("stage1_emitted_in_target", False)
            emitted = bool(False if pd.isna(raw_emit) else raw_emit) or (pmode == "residual_plus_mean_global")
            if st == "executed":
                is_res = bool(emitted and pmode != "mean_global_fallback")
                cats.append("genuine_stage1_residual_prediction" if is_res else "mean_global_fallback_only")
                emitted_flags.append(is_res)
            elif st == "failed_runtime":
                cats.append("failed_inference")
                emitted_flags.append(False)
            elif st in {"skipped_hardware", "skipped_model_incompatible", "skipped_missing_input"}:
                cats.append(st)
                emitted_flags.append(False)
            else:
                cats.append("not_executed")
                emitted_flags.append(False)
        out["prediction_category"] = cats
        if "stage1_emitted_in_target" not in out.columns:
            out["stage1_emitted_in_target"] = emitted_flags

    prio_map = {
        "genuine_stage1_residual_prediction": 4,
        "mean_global_fallback_only": 3,
        "failed_inference": 2,
        "not_executed": 1,
        "skipped_hardware": 0,
        "skipped_model_incompatible": 0,
        "skipped_missing_input": 0,
    }
    out["_dedup_prio"] = out["prediction_category"].map(lambda c: prio_map.get(str(c), 0))
    out["_orig_ord"] = np.arange(len(out))
    out = (
        out.sort_values(["_dedup_prio", "_orig_ord"], ascending=[False, False])
        .drop_duplicates(subset=["perturbation_id", "target_antigen"], keep="first")
        .sort_values("_orig_ord")
        .drop(columns=["_dedup_prio", "_orig_ord"])
        .reset_index(drop=True)
    )
    return out


def _build_stage1_emission_summary_df(pred_df: pd.DataFrame) -> pd.DataFrame:
    """Summarize Stage 1 emission & genuine residual vs fallback counts per perturbation."""
    em_rows: list[dict[str, Any]] = []
    if pred_df is None or pred_df.empty:
        return pd.DataFrame()
    for pid, grp in pred_df.groupby("perturbation_id", sort=False):
        cd19_r = grp[grp["target_antigen"] == "CD19"]
        has_emit = "stage1_emitted_in_target" in grp.columns
        em_targets = grp[grp["stage1_emitted_in_target"] == True]["target_antigen"].tolist() if has_emit else []  # noqa: E712
        em_rows.append(
            {
                "perturbation_id": pid,
                "decoder": grp["decoder"].iloc[0] if "decoder" in grp.columns else "",
                "execution_status": grp["execution_status"].iloc[0] if "execution_status" in grp.columns else "not_executed",
                "cd19_in_source_prompt": bool(cd19_r["cd19_in_source_prompt"].iloc[0]) if (not cd19_r.empty and "cd19_in_source_prompt" in cd19_r.columns) else False,
                "cd19_stage1_emitted": bool(cd19_r["stage1_emitted_in_target"].iloc[0]) if (not cd19_r.empty and has_emit) else False,
                "cd19_prediction_category": str(cd19_r["prediction_category"].iloc[0]) if not cd19_r.empty else "not_executed",
                "stage1_emitted_antigens": ";".join(em_targets) if em_targets else "NONE",
                "n_genuine_residual_rows": int((grp["prediction_category"] == "genuine_stage1_residual_prediction").sum()),
                "n_mean_global_fallback_rows": int((grp["prediction_category"] == "mean_global_fallback_only").sum()),
                "stage1_parsed_deg_count": int(grp["stage1_parsed_deg_count"].iloc[0]) if "stage1_parsed_deg_count" in grp.columns else 0,
            }
        )
    return pd.DataFrame(em_rows)


def run_matched_context_sanity_check(
    *,
    controls_sample_path: Path,
    decoder_name: str,
    perturbation_type: str,
    target_or_name: str,
    model: Any,
    tokenizer: Any,
    dec_cache_dir: Path,
    output_dir: Path,
    smiles: str | None = None,
    concentration: str = "0.5 uM",
    kg_map: dict[str, str] | None = None,
    cell_index: int = 0,
    top_k: int = OFFICIAL_TOP_K,
    max_new_tokens: int = 256,
    random_seed: int = 42,
    model_revision: str = PINNED_CELLGEMMA_REVISION,
) -> dict[str, Any]:
    """Run an isolated native-context technical sanity check using controls_sample.json.

    Results are written strictly to output_dir/matched_context_sanity_check.{csv,json}
    and NEVER merged into B-ALL pilot tables.
    """
    import time
    import traceback
    import torch

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    dec_spec = validate_decoder_name(decoder_name)
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    try:
        ctrl_data = json.loads(Path(controls_sample_path).read_text(encoding="utf-8"))
        if dec_spec.name not in ctrl_data:
            raise ValueError(
                f"Decoder {dec_spec.name!r} not present in controls_sample.json keys: {sorted(ctrl_data.keys())}"
            )
        entry = ctrl_data[dec_spec.name]
        genes = [str(g).upper() for g in entry["genes"]]
        cell = entry["cells"][int(cell_index)]
        ctrl_vec = np.asarray(cell["expression"], dtype=np.float32)
        if len(ctrl_vec) != len(genes):
            raise ValueError(f"Control vector length {len(ctrl_vec)} != gene list length {len(genes)}.")

        bundle = load_expression_decoder(
            dec_spec.name,
            cache_dir=dec_cache_dir,
            allow_download=True,
            model_revision=model_revision,
        )
        ctrl_aligned, map_stats = align_expression_to_decoder_genes(
            dict(zip(genes, ctrl_vec.tolist())), bundle.genes
        )
        mean_base = compute_mean_global_baseline(ctrl_aligned, bundle.genes, bundle.mean_deltas)
        spec = build_perturbation_spec(
            perturbation_type=perturbation_type,
            target_or_name=target_or_name,
            smiles=smiles,
            concentration=concentration,
            kg_sentences=kg_map or {},
        )
        if not spec["supported"]:
            raise ValueError(f"Unsupported sanity-check perturbation: {spec['unsupported_reason']}")

        prompt = build_cellgemma_prompt(
            perturbation_text=spec["prompt_fragment"],
            genes=bundle.genes,
            ctrl_expr=ctrl_aligned,
            baseline_expr=mean_base,
            top_k=top_k,
        )
        wrapped = wrap_gemma4_non_conversational_turn(prompt)
        input_dev = resolve_model_input_device(model)
        inputs = tokenizer(wrapped, return_tensors="pt", add_special_tokens=False).to(input_dev)
        safe_eos = _build_safe_eos_token_ids(tokenizer, "<turn|>")

        torch.manual_seed(int(random_seed))
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(int(random_seed))
        t0 = time.perf_counter()
        with torch.no_grad():
            out_ids = model.generate(
                **inputs,
                max_new_tokens=int(max_new_tokens),
                do_sample=True,
                temperature=0.7,
                pad_token_id=tokenizer.pad_token_id,
                eos_token_id=safe_eos,
            )
        gen_txt = tokenizer.decode(
            out_ids[0, inputs["input_ids"].shape[1] :], skip_special_tokens=True
        ).strip()
        p_expr, lfc_vec, p_stats = reconstruct_continuous_expression(
            generated_text=gen_txt,
            genes=bundle.genes,
            ctrl_expr=ctrl_aligned,
            baseline_expr=mean_base,
            decoder=bundle.decoder,
        )
        validate_stage1_stage2_outputs(
            predicted_expr=p_expr,
            predicted_lfc=lfc_vec,
            genes=bundle.genes,
            decoder_input_dim=bundle.decoder.input_dim,
            required_targets=(),
        )
        runtime_s = round(float(time.perf_counter() - t0), 2)
        em = inspect_stage1_target_emissions(
            generated_text=gen_txt, genes=bundle.genes, target_genes=ANTIGEN_GENES
        )
        g2i = {g: i for i, g in enumerate(bundle.genes)}
        payload = {
            "experiment_scope": "NATIVE_CONTEXT_TECHNICAL_SANITY_ONLY",
            "is_b_all_validation": False,
            "b_all_context_match": False,
            "scientific_note": (
                "Technical sanity check on native decoder control cell only; "
                "NEVER merge with B-ALL pilot results or interpret as CD19 restoration evidence."
            ),
            "status": "executed",
            "executed_at_utc": now_utc,
            "model_id": MODEL_ID,
            "model_revision": model_revision,
            "decoder": dec_spec.name,
            "native_cell_line": entry.get("cell_line"),
            "native_cell_line_id": entry.get("cell_line_id"),
            "cell_id": cell.get("cell_id"),
            "perturbation_type": perturbation_type,
            "target_or_name": target_or_name,
            "gene_coverage_fraction": map_stats.get("coverage_fraction"),
            "max_new_tokens": int(max_new_tokens),
            "random_seed": int(random_seed),
            "runtime_seconds": runtime_s,
            "parsed_deg_count": int(p_stats.get("n_up", 0)) + int(p_stats.get("n_down", 0)),
            "n_up": int(p_stats.get("n_up", 0)),
            "n_down": int(p_stats.get("n_down", 0)),
            "raw_generated_text": gen_txt,
        }
        rows = [
            {
                "experiment_scope": "NATIVE_CONTEXT_TECHNICAL_SANITY_ONLY",
                "is_b_all_validation": False,
                "b_all_context_match": False,
                "decoder": dec_spec.name,
                "native_cell_line": entry.get("cell_line"),
                "cell_id": cell.get("cell_id"),
                "target_or_name": target_or_name,
                "target_antigen": ag,
                "stage1_emitted": bool(em.get(ag, {}).get("stage1_emitted", False)),
                "predicted_expression": float(p_expr[g2i[ag]]) if ag in g2i else float("nan"),
                "predicted_log2_fc": float(lfc_vec[g2i[ag]]) if ag in g2i else float("nan"),
                "random_seed": int(random_seed),
                "runtime_seconds": runtime_s,
                "model_revision": model_revision,
            }
            for ag in ANTIGEN_GENES
        ]
        (out_dir / "matched_context_sanity_check.json").write_text(
            json.dumps(payload, indent=2) + "\n", encoding="utf-8"
        )
        pd.DataFrame(rows).to_csv(out_dir / "matched_context_sanity_check.csv", index=False)
        return payload
    except Exception as exc:
        err_p = out_dir / "matched_context_sanity_error.json"
        err_p.write_text(
            json.dumps(
                {
                    "experiment_scope": "NATIVE_CONTEXT_TECHNICAL_SANITY_ONLY",
                    "status": "failed_runtime",
                    "error_type": type(exc).__name__,
                    "error_message": str(exc),
                    "traceback": traceback.format_exc(),
                    "recorded_at_utc": now_utc,
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        raise


def run_phase9_cellgemma_inference(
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
    repeat_seeds: tuple[int, ...] | list[int] | None = None,
    max_new_tokens: int = 8192,
    raw_outputs_path: Path | None = None,
    preloaded_bundle: tuple[Any, Any, dict[str, Any]] | None = None,
    models_cache_dir: Path | None = None,
    checkpoint_dir: Path | None = None,
    resume_from_checkpoint: bool = True,
    run_visibility_audit: bool = True,
    ingest_predictions_csv: Path | None = None,
    error_log_path: Path | None = None,
    explicit_snapshot_download: bool = False,
    model_revision: str = PINNED_CELLGEMMA_REVISION,
) -> dict[str, Any]:
    """Single-load Phase 9 CellGemma inference with 7-criterion Pilot GO/NO-GO Gate & strict residual-vs-fallback auditing."""
    cfg = settings or get_settings()
    p9_dir = cfg.reports_dir / "phase9"
    p9_dir.mkdir(parents=True, exist_ok=True)
    ref_cg_dir = cfg.raw_data_dir / "reference" / "cellgemma"
    dec_cache_dir = (models_cache_dir / "decoders") if models_cache_dir else (ref_cg_dir / "decoders")

    np.random.seed(random_seed)
    hw = audit_phase7_runtime(settings=cfg, target_path=models_cache_dir, save_report=False)
    (p9_dir / "phase9_runtime_report.json").write_text(json.dumps(hw, indent=2) + "\n", encoding="utf-8")
    feas = hw["cellgemma_feasibility"]
    p6_model_chk = hw.get("phase6_model_compatibility", {})

    kg_cache = (models_cache_dir or ref_cg_dir) / "kg_sentences.json"
    kg_map = load_or_fetch_kg_sentences(
        kg_cache,
        allow_download=bool(allow_model_download),
        model_revision=model_revision,
    )
    dec_compat = build_phase5_decoder_compatibility(
        cache_dir=dec_cache_dir,
        output_path=p9_dir / "phase9_decoder_compatibility.json",
        query_live_hf=query_live_hf,
        fetch_decoder_jsons=fetch_decoder_jsons,
        kg_sentences_map=kg_map if kg_map else None,
    )
    vis_audit = (
        run_phase8_cd19_visibility_audit(settings=cfg, decoders=(genetic_decoder, drug_decoder))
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

    dec_rank_lookup: dict[str, dict[str, Any]] = {}
    for dec_name in (genetic_decoder, drug_decoder):
        md_p = dec_cache_dir / dec_name / "mean_delta_global.json"
        if md_p.exists():
            md_map = {str(k).upper(): float(v) for k, v in json.loads(md_p.read_text(encoding="utf-8")).items()}
            d_genes = sorted(md_map.keys())
            b10k, b_st = subset_and_normalize_to_10k_log1p(raw_baseline_dict, d_genes, input_is_log2=input_is_log2, top_k=top_k)
            c_vec, _ = align_expression_to_decoder_genes(b10k, d_genes)
            mg_vec = compute_mean_global_baseline(c_vec, d_genes, md_map)
            mg_ord = [d_genes[i] for i in np.argsort(mg_vec)[::-1] if mg_vec[i] > 0.0]
            mg_ranks = {ag: (mg_ord.index(ag) + 1 if ag in mg_ord else None) for ag in ANTIGEN_GENES}
            dec_rank_lookup[dec_name] = {"src_ranks": b_st["antigen_source_ranks"], "mg_ranks": mg_ranks}
        else:
            dec_rank_lookup[dec_name] = {"src_ranks": {}, "mg_ranks": {}}

    ckpt = CheckpointManager(
        checkpoint_dir or (cfg.project_root / "checkpoints" / "phase9" / "cellgemma_tasks"),
        random_seed=random_seed,
    )
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    # Optional ingestion path for genuine completed cloud predictions brought back locally
    if ingest_predictions_csv is not None and ingest_predictions_csv.exists():
        ing_df = _classify_ingested_rows(pd.read_csv(ingest_predictions_csv))
        pilot_sub = ing_df[ing_df["perturbation_id"].isin(PHASE7_PILOT_IDS)]
        gate = evaluate_phase9_pilot_go_no_go_gate(
            pilot_rows=pilot_sub.to_dict(orient="records"),
            hw_report=hw,
            load_info={"ingested_from": str(ingest_predictions_csv)},
            model_loaded=bool((pilot_sub["execution_status"] == "executed").any()),
        )
        ball_gate = evaluate_phase9_ball_prediction_eligibility_gate(
            pilot_rows=pilot_sub.to_dict(orient="records"),
            target_antigen="CD19",
        )
        pred_csv = p9_dir / "phase9_cellgemma_predictions.csv"
        ing_df.to_csv(pred_csv, index=False)
        em_df = _build_stage1_emission_summary_df(ing_df)
        em_csv = p9_dir / "phase9_stage1_emission_summary.csv"
        em_df.to_csv(em_csv, index=False)
        gate_json = p9_dir / "phase9_pilot_gate.json"
        gate_json.write_text(json.dumps(gate, indent=2) + "\n", encoding="utf-8")
        ball_gate_json = p9_dir / "phase9_ball_eligibility_gate.json"
        ball_gate_json.write_text(json.dumps(ball_gate, indent=2) + "\n", encoding="utf-8")
        exec_pids = int(ing_df[ing_df["execution_status"] == "executed"]["perturbation_id"].nunique())
        res_cnt = int((ing_df["prediction_category"] == "genuine_stage1_residual_prediction").sum())
        fb_cnt = int((ing_df["prediction_category"] == "mean_global_fallback_only").sum())
        cloud_st = "executed_in_cloud" if exec_pids > 0 else "deferred"
        inf_man = {
            "generated_at_utc": now_utc,
            "model_id": MODEL_ID,
            "model_revision": model_revision,
            "weights_downloaded": bool(exec_pids > 0),
            "model_loaded": bool(exec_pids > 0),
            "cellgemma_inference_executed": bool(exec_pids > 0),
            "cloud_execution_status": cloud_st,
            "pilot_passed": bool(gate["passed"]),
            "technical_pilot_passed": bool(gate["passed"]),
            "pilot_gate": gate,
            "ball_prediction_eligible": bool(ball_gate["passed"]),
            "ball_eligibility_gate": ball_gate,
            "executed_perturbations": exec_pids,
            "planned_perturbations": len(tasks),
            "genuine_residual_prediction_rows": res_cnt,
            "mean_global_fallback_rows": fb_cnt,
            "genetic_decoder": genetic_decoder,
            "drug_decoder": drug_decoder,
            "b_all_decoder_exists": False,
            "ingested_from_csv": str(ingest_predictions_csv),
            "baseline_input_id": baseline_source,
            "input_normalization_mode": norm_mode,
            "top_k": top_k,
            "cd19_visible_in_primary_baseline": bool(ing_df["cd19_in_source_prompt"].all() if (not ing_df.empty and "cd19_in_source_prompt" in ing_df.columns) else False),
            "cd19_source_ranks": {d: dec_rank_lookup[d]["src_ranks"].get("CD19") for d in (genetic_decoder, drug_decoder)},
            "cd19_mean_global_ranks": {d: dec_rank_lookup[d]["mg_ranks"].get("CD19") for d in (genetic_decoder, drug_decoder)},
        }
        man_p = p9_dir / "phase9_cellgemma_manifest.json"
        man_p.write_text(json.dumps(inf_man, indent=2) + "\n", encoding="utf-8")
        return {
            "cellgemma_inference_executed": bool(exec_pids > 0),
            "cloud_execution_status": cloud_st,
            "weights_downloaded": bool(exec_pids > 0),
            "model_loaded": bool(exec_pids > 0),
            "pilot_passed": bool(gate["passed"]),
            "technical_pilot_passed": bool(gate["passed"]),
            "pilot_gate": gate,
            "ball_prediction_eligible": bool(ball_gate["passed"]),
            "ball_eligibility_gate": ball_gate,
            "ball_eligibility_gate_json": str(ball_gate_json),
            "executed_perturbations": exec_pids,
            "planned_perturbations": len(tasks),
            "genuine_residual_prediction_rows": res_cnt,
            "mean_global_fallback_rows": fb_cnt,
            "predictions_df": ing_df,
            "predictions_csv": str(pred_csv),
            "emission_summary_df": em_df,
            "emission_summary_csv": str(em_csv),
            "pilot_json": str(gate_json),
            "visibility_audit": vis_audit,
            "manifest": inf_man,
            "manifest_json": str(man_p),
            "decoder_compatibility": dec_compat,
        }

    gemma4_ok = bool(p6_model_chk.get("gemma4_transformers_compatible", False))
    raw_gpu_ok = bool(feas["bf16_supported"] or feas["quantized_4bit_supported"])
    can_attempt = bool(
        execute_model and ((allow_model_download and raw_gpu_ok and gemma4_ok) or preloaded_bundle is not None)
    )

    rows: list[dict[str, Any]] = []
    per_repeat_rows: list[dict[str, Any]] = []
    executed_count = 0
    inference_executed = False
    model_loaded = False
    load_info: dict[str, Any] = {}
    status_reason = ""
    go_gate: dict[str, Any] = {}

    def _append_unexecuted_task(t: dict[str, Any], st: str, pred_cat: str, note: str) -> None:
        dec_name = t["decoder"]
        dec_spec = validate_decoder_name(dec_name)
        rk = dec_rank_lookup.get(dec_name, {"src_ranks": {}, "mg_ranks": {}})
        sr_map, mr_map = rk["src_ranks"], rk["mg_ranks"]
        smiles_ok = True if t["perturbation_type"] != "small_molecule" else bool(t.get("smiles"))
        final_st = "skipped_missing_input" if not smiles_ok else st
        final_cat = "skipped_missing_input" if not smiles_ok else pred_cat
        cd19_sr = sr_map.get("CD19")
        for ag in ANTIGEN_GENES:
            ag_sr, ag_mr = sr_map.get(ag), mr_map.get(ag)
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
                    "stage1_parsed_deg_count": 0,
                    "stage1_preview_tokens": "",
                    "prediction_mode": "not_executed",
                    "prediction_category": final_cat,
                    "baseline_antigen_expression": float("nan"),
                    "predicted_expression": float("nan"),
                    "predicted_log2_fc": float("nan"),
                    "mean_global_baseline_lfc": float("nan"),
                    "uncertainty_std": float("nan"),
                    "sign_agreement_fraction": float("nan"),
                    "n_repeats": 0,
                    "runtime_seconds": float("nan"),
                    "perturbation_spec_preview": "",
                    "stage1_raw_output_chars": 0,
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
            row_status, pcat = "skipped_model_incompatible", "skipped_model_incompatible"
            status_reason = str(p6_model_chk.get("gemma4_compatibility_note") or "Incompatible transformers for gemma4_text.")
        elif not raw_gpu_ok:
            row_status, pcat = "skipped_hardware", "skipped_hardware"
            status_reason = f"Hardware gate blocked GPU inference: {feas['feasibility_note']}"
        elif not execute_model:
            row_status, pcat = "not_executed", "not_executed"
            status_reason = "execute_model=False; CellGemma cloud execution deferred pending user Colab/Kaggle GPU run."
        else:
            row_status, pcat = "skipped_hardware", "skipped_hardware"
            status_reason = "allow_model_download=False; 15.46 GB weights were not downloaded."
        for t in tasks:
            _append_unexecuted_task(t, row_status, pcat, status_reason)
        go_gate = evaluate_phase9_pilot_go_no_go_gate(
            pilot_rows=[r for r in rows if r["perturbation_id"] in PHASE7_PILOT_IDS],
            hw_report=hw,
            load_info={},
            model_loaded=False,
        )
        go_gate["status"] = row_status
        go_gate["note"] = status_reason
    else:
        import torch

        torch.manual_seed(random_seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(random_seed)
        model = None
        tokenizer = None
        owns_model = preloaded_bundle is None
        try:
            if preloaded_bundle is not None:
                model, tokenizer, load_info = preloaded_bundle
                model_loaded = model is not None and tokenizer is not None
            else:
                load_kw: dict[str, Any] = {
                    "settings": cfg,
                    "allow_download": True,
                    "models_cache_dir": models_cache_dir,
                    "model_revision": model_revision,
                    "explicit_snapshot_download": explicit_snapshot_download,
                }
                if error_log_path is not None:
                    load_kw["error_log_path"] = error_log_path
                model, tokenizer, load_info = load_cellgemma_stage1_model(**load_kw)
                model_loaded = True
            dec_cache: dict[str, Any] = {}
            pilot_tasks = [t for t in tasks if t["perturbation_id"] in PHASE7_PILOT_IDS]
            rest_tasks = [t for t in tasks if t["perturbation_id"] not in PHASE7_PILOT_IDS]
            pilot_rows_only: list[dict[str, Any]] = []
            for pt in pilot_tasks:
                trows, ok, _ = _execute_phase8_single_task(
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
                    max_new_tokens=max_new_tokens,
                    repeat_seeds=repeat_seeds,
                    base_seed=random_seed,
                    raw_outputs_path=raw_outputs_path,
                    per_repeat_rows_out=per_repeat_rows,
                )
                rows.extend(trows)
                pilot_rows_only.extend(trows)
                if ok:
                    executed_count += 1
                    inference_executed = True

            go_gate = evaluate_phase9_pilot_go_no_go_gate(
                pilot_rows=pilot_rows_only,
                hw_report=hw,
                load_info=load_info,
                model_loaded=model_loaded,
            )
            if go_gate["passed"] and not allow_pilot_only:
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
                        max_new_tokens=max_new_tokens,
                        repeat_seeds=repeat_seeds,
                        base_seed=random_seed,
                        raw_outputs_path=raw_outputs_path,
                        per_repeat_rows_out=per_repeat_rows,
                    )
                    rows.extend(trows)
                    if ok:
                        executed_count += 1
                        inference_executed = True
                status_reason = (
                    f"Technical pilot gate PASSED (GO_TECHNICAL_PILOT_ONLY, 7/7 technical criteria; "
                    f"NOT B-ALL scientific validity); executed {executed_count}/{len(tasks)} tasks."
                )
            else:
                stop_msg = (
                    "allow_pilot_only=True; halted cleanly after technical pilot gate passed "
                    "(GO_TECHNICAL_PILOT_ONLY; B-ALL eligibility evaluated separately)."
                    if (go_gate["passed"] and allow_pilot_only)
                    else f"Technical pilot gate NO-GO blocked expansion: {go_gate['reason']}"
                )
                status_reason = stop_msg
                for rt in rest_tasks:
                    _append_unexecuted_task(rt, "not_executed", "not_executed", stop_msg)
        except Exception as load_exc:
            status_reason = f"{type(load_exc).__name__}: {load_exc}"
            err_code = "skipped_model_incompatible" if ("incompatible" in status_reason.lower() or "gemma4" in status_reason.lower()) else "failed_runtime"
            err_cat = "skipped_model_incompatible" if err_code == "skipped_model_incompatible" else "failed_inference"
            if not rows:
                for t in tasks:
                    _append_unexecuted_task(t, err_code, err_cat, status_reason)
            go_gate = evaluate_phase9_pilot_go_no_go_gate(
                pilot_rows=[r for r in rows if r["perturbation_id"] in PHASE7_PILOT_IDS],
                hw_report=hw,
                load_info=load_info,
                model_loaded=model_loaded,
            )
            go_gate["status"] = err_code
            go_gate["note"] = status_reason
        finally:
            if owns_model:
                del model
                del tokenizer
                gc.collect()
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()

    pred_df = _classify_ingested_rows(pd.DataFrame(rows))
    assert set(pred_df["execution_status"].unique()).issubset(PHASE6_VALID_STATUSES)
    pred_csv = p9_dir / "phase9_cellgemma_predictions.csv"
    pred_df.to_csv(pred_csv, index=False)

    per_repeat_csv = p9_dir / "phase9_per_repeat_predictions.csv"
    per_repeat_df = pd.DataFrame(per_repeat_rows)
    if not per_repeat_df.empty:
        per_repeat_df.to_csv(per_repeat_csv, index=False)

    em_df = _build_stage1_emission_summary_df(pred_df)
    em_csv = p9_dir / "phase9_stage1_emission_summary.csv"
    em_df.to_csv(em_csv, index=False)

    gate_json = p9_dir / "phase9_pilot_gate.json"
    gate_json.write_text(json.dumps(go_gate, indent=2) + "\n", encoding="utf-8")

    ball_gate = evaluate_phase9_ball_prediction_eligibility_gate(
        pilot_rows=[r for r in rows if r["perturbation_id"] in PHASE7_PILOT_IDS],
        target_antigen="CD19",
    )
    ball_gate_json = p9_dir / "phase9_ball_eligibility_gate.json"
    ball_gate_json.write_text(json.dumps(ball_gate, indent=2) + "\n", encoding="utf-8")

    res_cnt = int((pred_df["prediction_category"] == "genuine_stage1_residual_prediction").sum())
    fb_cnt = int((pred_df["prediction_category"] == "mean_global_fallback_only").sum())
    cloud_st = "executed_in_cloud" if inference_executed else "deferred"
    inf_manifest = {
        "generated_at_utc": now_utc,
        "model_id": MODEL_ID,
        "model_revision": model_revision,
        "weights_downloaded": bool(load_info),
        "model_loaded": model_loaded,
        "cellgemma_inference_executed": inference_executed,
        "cloud_execution_status": cloud_st,
        "pilot_passed": bool(go_gate.get("passed", False)),
        "technical_pilot_passed": bool(go_gate.get("passed", False)),
        "pilot_gate": go_gate,
        "ball_prediction_eligible": bool(ball_gate.get("passed", False)),
        "ball_eligibility_gate": ball_gate,
        "executed_perturbations": executed_count,
        "planned_perturbations": len(tasks),
        "genuine_residual_prediction_rows": res_cnt,
        "mean_global_fallback_rows": fb_cnt,
        "genetic_decoder": genetic_decoder,
        "drug_decoder": drug_decoder,
        "b_all_decoder_exists": False,
        "baseline_input_id": baseline_source,
        "input_normalization_mode": norm_mode,
        "top_k": top_k,
        "cd19_visible_in_primary_baseline": bool(pred_df["cd19_in_source_prompt"].all() if not pred_df.empty else False),
        "cd19_source_ranks": {d: dec_rank_lookup[d]["src_ranks"].get("CD19") for d in (genetic_decoder, drug_decoder)},
        "cd19_mean_global_ranks": {d: dec_rank_lookup[d]["mg_ranks"].get("CD19") for d in (genetic_decoder, drug_decoder)},
        "hardware_feasibility": feas,
        "model_compatibility": p6_model_chk,
        "load_info": load_info,
        "status_note": status_reason,
    }
    manifest_p = p9_dir / "phase9_cellgemma_manifest.json"
    manifest_p.write_text(json.dumps(inf_manifest, indent=2) + "\n", encoding="utf-8")

    return {
        "cellgemma_inference_executed": inference_executed,
        "cloud_execution_status": cloud_st,
        "weights_downloaded": bool(load_info),
        "model_loaded": model_loaded,
        "pilot_passed": bool(go_gate.get("passed", False)),
        "technical_pilot_passed": bool(go_gate.get("passed", False)),
        "pilot_gate": go_gate,
        "ball_prediction_eligible": bool(ball_gate.get("passed", False)),
        "ball_eligibility_gate": ball_gate,
        "ball_eligibility_gate_json": str(ball_gate_json),
        "executed_perturbations": executed_count,
        "planned_perturbations": len(tasks),
        "genuine_residual_prediction_rows": res_cnt,
        "mean_global_fallback_rows": fb_cnt,
        "predictions_df": pred_df,
        "predictions_csv": str(pred_csv),
        "per_repeat_predictions_df": per_repeat_df,
        "per_repeat_predictions_csv": str(per_repeat_csv) if not per_repeat_df.empty else None,
        "raw_outputs_path": str(raw_outputs_path) if raw_outputs_path is not None else None,
        "emission_summary_df": em_df,
        "emission_summary_csv": str(em_csv),
        "pilot_json": str(gate_json),
        "visibility_audit": vis_audit,
        "manifest": inf_manifest,
        "manifest_json": str(manifest_p),
        "decoder_compatibility": dec_compat,
    }
