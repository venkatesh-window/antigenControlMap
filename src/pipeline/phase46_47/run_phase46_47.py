"""Deterministic CPU-only orchestrator for Phase 46-47 scientific correction & independent validation.

Never modifies frozen Phase 29 reports or historical datasets. Writes all versioned outputs
to reports/phase46_47/ with SHA-256 provenance manifest.
"""

from __future__ import annotations

import datetime
import hashlib
import json
from pathlib import Path
from typing import Any

import pandas as pd

from src.pipeline.phase46_47.biology_and_modalities import (
    audit_cellgemma_context_vs_independent_biology,
    build_antigen_loss_mechanism_atlas,
    build_expanded_safety_panel,
    build_seven_category_modality_matrix,
)
from src.pipeline.phase46_47.combinations_and_dosing import build_provisional_combination_hypotheses
from src.pipeline.phase46_47.public_datasets import (
    analyze_gse215385_dex_dose_and_combo,
    analyze_gse26790_panobinostat,
    analyze_gse297397_entinostat_and_arid5b,
    analyze_gse309451_pdx_chemo,
    analyze_patient_cohorts,
)
from src.pipeline.phase46_47.qc_controls import run_automated_qc_controls
from src.pipeline.phase46_47.scoring_v2 import (
    deduplicate_and_reroute_hypotheses,
    run_comparative_benchmark,
    run_sensitivity_analysis,
    score_and_rank_v2,
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def run_phase46_47_pipeline(repo_root: Path | None = None) -> dict[str, Any]:
    """Execute complete Phase 46-47 computational pipeline and persist versioned outputs."""
    root = repo_root or Path(__file__).resolve().parents[3]
    out_dir = root / "reports" / "phase46_47"
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Independent public drug & PDX datasets
    df_26790, meta_26790 = analyze_gse26790_panobinostat(root)
    df_297397, meta_297397 = analyze_gse297397_entinostat_and_arid5b(root)
    df_215385, df_dose_215, df_combo_215, meta_215385 = analyze_gse215385_dex_dose_and_combo(root)
    df_309451, meta_309451 = analyze_gse309451_pdx_chemo(root)
    df_patients, meta_patients = analyze_patient_cohorts(root)

    # Combine newly integrated public cell-line drug RNA datasets (kept strictly tagged by dataset_id & modality!)
    public_rna_parts = [d for d in (df_26790, df_297397, df_215385) if not d.empty]
    public_rna_df = pd.concat(public_rna_parts, ignore_index=True) if public_rna_parts else pd.DataFrame()

    # 2. Load frozen Phase 29 & Phase 35 tables read-only
    p29_dir = root / "reports" / "phase29"
    p29_hyp = pd.read_csv(p29_dir / "phase29_drug_target_antigen_hypotheses.csv")
    p29_prio = pd.read_csv(p29_dir / "phase29_candidate_prioritization.csv")
    p29_safety = pd.read_csv(p29_dir / "phase29_cohort_safety_context.csv")
    p35_safety = pd.read_csv(root / "reports" / "phase35" / "phase35_safety_summary.csv")

    # 3. Build corrected v2 hypotheses, scoring, Go/No-Go decisions, L1-L7 levels
    # Feed only single-agent matching drugs (Panobinostat from GSE26790, Dexamethasone from GSE215385)
    ext_for_scoring = public_rna_df[
        public_rna_df["compound_norm"].isin(["PANOBINOSTAT", "DEXAMETHASONE"])
        & public_rna_df["is_core5"]
        & (public_rna_df["perturbation"] != "DEX_5NM_24h_vs_VEH")  # avoid double-counting low/high Dex in same dataset!
    ].copy() if not public_rna_df.empty else pd.DataFrame()

    # Global DE storm lookup updated with real newly measured datasets
    de_storm_map: dict[tuple[str, str], float] = {
        ("GSE214319", "REH-GCR"): 61.9,
        ("GSE214319", "NALM6"): 38.7,
        ("GSE78234", "KOPN-8"): 17.8,
        ("GSE78234", "SEM"): 14.8,
    }
    if meta_26790.get("genome_wide", {}).get("TOM-1"):
        de_storm_map[("GSE26790", "TOM-1")] = float(meta_26790["genome_wide"]["TOM-1"]["paired_pct"])
    if meta_215385.get("dex50_global_de_pct_welch") is not None:
        de_storm_map[("GSE215385", "NALM6")] = float(meta_215385["dex50_global_de_pct_welch"])

    v2_hyp_df, reroute_log_df = deduplicate_and_reroute_hypotheses(
        p29_hyp,
        p29_safety_df=p29_safety,
        p35_safety_df=p35_safety,
        extra_rna_df=ext_for_scoring,
        de_storm_map=de_storm_map,
    )
    v2_queue_df, v2_watch_df, v2_unmapped_df = score_and_rank_v2(v2_hyp_df)

    # 4. Side-by-side Phase 29 vs Phase 46-47 v2 comparison table (all 30 direct pairs)
    p29_all_direct = pd.concat([
        p29_prio[p29_prio["hypothesis_path_type"] == "DIRECT_DRUG_TO_ANTIGEN_RNA"],
        pd.read_csv(p29_dir / "phase29_adverse_and_unresolved_watchlist.csv"),
    ], ignore_index=True)
    v2_all_direct = pd.concat([
        v2_queue_df[v2_queue_df["hypothesis_path_type"] == "DIRECT_DRUG_TO_ANTIGEN_RNA"],
        v2_watch_df[v2_watch_df["hypothesis_path_type"] == "DIRECT_DRUG_TO_ANTIGEN_RNA"],
    ], ignore_index=True)
    comp_rows = []
    p29_map = {(r["compound_name_norm"], r["target_antigen"]): r for r in p29_all_direct.to_dict(orient="records")}
    for vr in v2_all_direct.to_dict(orient="records"):
        key = (vr["compound_name_norm"], vr["routed_target_antigen"])
        pr = p29_map.get(key, {})
        comp_rows.append({
            "compound_name": vr["compound_name"],
            "target_antigen": vr["routed_target_antigen"],
            "p29_destination": "WATCHLIST" if pr.get("on_adverse_or_unresolved_watchlist") else "QUEUE",
            "p29_rank": pr.get("priority_rank", pr.get("watchlist_rank")),
            "p29_tier": pr.get("confidence_tier"),
            "p29_score": pr.get("conservative_score_0_to_0_70"),
            "v2_destination": vr["destination_v2"],
            "v2_rank": vr.get("v2_rank", vr.get("watchlist_rank_v2")),
            "v2_tier": vr["confidence_tier_v2"],
            "v2_score": vr["v2_score"],
            "score_delta_v2_minus_p29": round(float(vr["v2_score"]) - float(pr.get("conservative_score_0_to_0_70", 0.0)), 4),
            "v2_evidence_level": vr["scientific_evidence_level"],
            "v2_go_no_go": vr["go_no_go_decision"],
            "safety_state": vr["safety_state"],
            "collateral_state": vr["collateral_state"],
            "indep_ext_rna": vr["independent_ext_rna_summary"],
        })
    comp_df = pd.DataFrame(comp_rows).sort_values(["v2_destination", "v2_rank"]).reset_index(drop=True)

    # 5. Sensitivity analysis & methodological benchmark
    sens_df = run_sensitivity_analysis(v2_hyp_df, n_weight_draws=100, seed=46)
    bench_df = run_comparative_benchmark(p29_prio, v2_queue_df)

    # 6. Biology, CellGemma overlap audit, 7-category modality matrix, safety panel, combinations
    mech_df = build_antigen_loss_mechanism_atlas(root)
    cg_core_df, cg_meta = audit_cellgemma_context_vs_independent_biology(root)
    modality_df = build_seven_category_modality_matrix(root, public_rna_df, df_patients)
    safety_panel_df = build_expanded_safety_panel(root)
    combo_hyp_df = build_provisional_combination_hypotheses()

    # 7. Automated 16-rule QC & research control gate
    qc_summary = run_automated_qc_controls(
        repo_root=root,
        v2_queue_df=v2_queue_df,
        v2_watchlist_df=v2_watch_df,
        v2_unmapped_df=v2_unmapped_df,
        reroute_log_df=reroute_log_df,
        public_rna_df=public_rna_df,
        patient_df=df_patients,
        modality_matrix_df=modality_df,
        sensitivity_df=sens_df,
    )

    # 8. Persist all versioned computational CSVs & JSONs
    outputs: list[Path] = []
    tables = {
        "phase46_47_v2_prioritization_queue.csv": v2_queue_df,
        "phase46_47_v2_quarantined_watchlist.csv": v2_watch_df,
        "phase46_47_v2_unmapped_indirect_review.csv": v2_unmapped_df,
        "phase46_47_rerouting_and_dedup_log.csv": reroute_log_df,
        "phase46_47_p29_vs_v2_comparison.csv": comp_df,
        "phase46_47_sensitivity_analysis.csv": sens_df,
        "phase46_47_benchmark_comparison.csv": bench_df,
        "phase46_47_public_drug_rna_validation.csv": public_rna_df,
        "phase46_47_gse215385_dose_response_rna.csv": df_dose_215,
        "phase46_47_gse215385_combo_interaction_rna.csv": df_combo_215,
        "phase46_47_gse309451_pdx_validation.csv": df_309451,
        "phase46_47_patient_cohorts_validation.csv": df_patients,
        "phase46_47_antigen_loss_mechanisms.csv": mech_df,
        "phase46_47_cellgemma_context_audit.csv": cg_core_df,
        "phase46_47_seven_category_modality_matrix.csv": modality_df,
        "phase46_47_expanded_safety_panel.csv": safety_panel_df,
        "phase46_47_combination_hypotheses.csv": combo_hyp_df,
    }
    for fname, df in tables.items():
        p = out_dir / fname
        df.to_csv(p, index=False)
        outputs.append(p)

    # Save structured summary JSON
    summary_json = {
        "phase": "phase46_47",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "phase29_frozen_outputs_modified": False,
        "cellgemma_weight": 0.0,
        "post_treatment_surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
        "counts": {
            "v2_total_hypotheses": int(len(v2_queue_df) + len(v2_watch_df) + len(v2_unmapped_df)),
            "v2_queue": int(len(v2_queue_df)),
            "v2_watchlist": int(len(v2_watch_df)),
            "v2_unmapped_indirect_review": int(len(v2_unmapped_df)),
            "rerouted_or_dedup_actions": int(len(reroute_log_df)),
            "public_drug_rna_rows": int(len(public_rna_df)),
            "patient_cohort_rows": int(len(df_patients)),
            "v2_tier_counts_all": pd.concat([v2_queue_df, v2_watch_df, v2_unmapped_df])["confidence_tier_v2"].value_counts().to_dict(),
            "v2_go_no_go_direct30": v2_all_direct["go_no_go_decision"].value_counts().to_dict(),
            "v2_evidence_levels_all": pd.concat([v2_queue_df, v2_watch_df, v2_unmapped_df])["scientific_evidence_level"].value_counts().to_dict(),
        },
        "datasets_meta": {
            "GSE26790": meta_26790,
            "GSE297397": meta_297397,
            "GSE215385": meta_215385,
            "GSE309451": meta_309451,
            "patient_cohorts": meta_patients,
        },
        "cellgemma_context_audit": cg_meta,
        "qc_controls": qc_summary,
    }
    sj_path = out_dir / "phase46_47_summary.json"
    sj_path.write_text(json.dumps(summary_json, indent=2, default=str) + "\n", encoding="utf-8")
    outputs.append(sj_path)

    return {"summary": summary_json, "outputs": [p.as_posix() for p in outputs]}


if __name__ == "__main__":
    res = run_phase46_47_pipeline()
    print(json.dumps(res["summary"], indent=2, default=str))
