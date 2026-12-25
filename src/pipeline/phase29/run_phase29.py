"""CLI runner for isolated, CPU-only, read-only Phase 29 biological evidence integration.

Usage:
    python -m src.pipeline.phase29.run_phase29
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import Any

import pandas as pd

from src.pipeline.phase28.qc_analysis import utc_now_iso
from src.pipeline.phase29.harmonize import build_identifier_harmonization_table
from src.pipeline.phase29.hypotheses import build_drug_target_antigen_hypotheses
from src.pipeline.phase29.integration import build_antigen_evidence_summary
from src.pipeline.phase29.inventory import (
    DEFAULT_DOWNLOADS_ZIP,
    DEFAULT_REPORTS_DIR,
    ROOT,
    build_evidence_inventory,
    verify_inputs_unchanged,
)
from src.pipeline.phase29.plots import generate_phase29_figures
from src.pipeline.phase29.report_builder import write_phase29_provenance, write_phase29_report
from src.pipeline.phase29.scoring import (
    build_phase27_comparison_delta,
    score_and_partition_hypotheses,
    validate_phase29_scientific_invariants,
)
from src.pipeline.phase29.tables import (
    build_cellgemma_technical_emissions_table,
    build_chembl_drug_target_table,
    build_cohort_safety_context_table,
    build_rna_evidence_table,
    build_surface_and_total_protein_table,
    load_json,
)


def run_phase29_pipeline(
    *,
    reports_dir: Path = DEFAULT_REPORTS_DIR,
    downloads_zip: Path = DEFAULT_DOWNLOADS_ZIP,
) -> dict[str, Any]:
    """Execute the full CPU-only Phase 29 evidence integration pipeline end to end."""
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    reports_dir.mkdir(parents=True, exist_ok=True)
    figures_dir = reports_dir / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)

    # 1. Input inventory & pre-run SHA-256 baseline
    inv_rows, pre_hashes = build_evidence_inventory(downloads_zip=downloads_zip)
    inventory_df = pd.DataFrame(inv_rows)
    inventory_df.to_csv(reports_dir / "phase29_evidence_inventory.csv", index=False)

    # Load verified local read-only inputs
    gene_map_df = pd.read_csv(ROOT / "data/processed/phase27/gse214319_gene_mapping.csv")
    stage_d_targets_df = pd.read_csv(ROOT / "reports/phase27/stage_d_chembl_targets.csv")
    stage_d_compounds_df = pd.read_csv(ROOT / "reports/phase27/stage_d_discovered_compounds.csv")
    stage_d_bio_df = pd.read_csv(ROOT / "reports/phase27/stage_d_chembl_bioactivities.csv")
    stage_d_mech_df = pd.read_csv(ROOT / "reports/phase27/stage_d_chembl_mechanisms.csv")
    cohort_chembl_df = pd.read_csv(ROOT / "reports/phase27/phase27_cohort_chembl_evidence.csv")
    cohort_bio_df = pd.read_csv(ROOT / "reports/phase27/phase27_cohort_chembl_bioactivities.csv")
    vis_df = pd.read_csv(ROOT / "reports/phase26/phase26_target_visibility.csv")

    p27_deseq2_df = pd.read_csv(ROOT / "reports/phase27/stage_b_gse214319_target_antigens_deseq2.csv")
    p18_ext_df = pd.read_csv(ROOT / "reports/phase18/ball_external_evidence.csv")
    p27_crop5_df = pd.read_csv(ROOT / "reports/phase27/stage_c_nalm6_cropseq_5antigens.csv")
    p27_crop17_df = pd.read_csv(ROOT / "reports/phase27/stage_c_nalm6_cropseq_17targets_summary.csv")
    p27_drug_sep_df = pd.read_csv(ROOT / "reports/phase27/stage_e_drug_rna_evidence_separated.csv")
    stage_c_targets_df = pd.read_csv(ROOT / "reports/phase27/stage_c_derived_target_genes.csv")
    gse153697_df = pd.read_csv(ROOT / "reports/phase14/gse153697_subclone_contrasts.csv")
    gse176418_df = pd.read_csv(ROOT / "reports/phase14/gse176418_rna_atac_programs.csv")
    ikaros_df = pd.read_csv(ROOT / "reports/phase14/ikaros_2025_rna_atac_integration.csv")

    mendeley_df = pd.read_csv(ROOT / "reports/phase14/mendeley_citeseq_paired_concordance.csv")
    mendeley_pairs_df = pd.read_csv(ROOT / "reports/phase14/mendeley_pre_vs_relapse_pairs.csv")
    pxd_df = pd.read_parquet(ROOT / "data/processed/protein/PXD016800/pxd016800_surfaceome_log2.parquet")
    pxd_meta_df = pd.read_csv(ROOT / "data/processed/protein/PXD016800/pxd016800_sample_metadata.csv")
    ccle_df = pd.read_parquet(ROOT / "data/processed/protein/CCLE_PROTEOMICS_2020/ccle_total_protein_normalized.parquet")
    ccle_meta_df = pd.read_csv(ROOT / "data/processed/protein/CCLE_PROTEOMICS_2020/ccle_protein_sample_metadata.csv")

    p28_summary = load_json(ROOT / "reports/phase28/phase28_qc_summary.json")
    p28_target_qc_df = pd.read_csv(ROOT / "reports/phase28/phase28_target_qc.csv")
    p28_gene_freq_df = pd.read_csv(ROOT / "reports/phase28/phase28_gene_frequency.csv")
    p28_trunc_df = pd.read_csv(ROOT / "reports/phase28/phase28_truncation_audit.csv")

    gtex_df = pd.read_csv(ROOT / "reports/phase14/gtex_v8_safety_summary.csv")
    hpa_df = pd.read_csv(ROOT / "data/processed/protein/HPA_ANTIGEN_PANEL_P5/hpa_20gene_expanded_evidence.csv")
    cn_df = pd.read_csv(ROOT / "reports/phase5/phase5_copy_number_summary.csv")
    secondary_risk_df = pd.read_csv(ROOT / "reports/phase14/phase14_secondary_antigen_risk.csv")
    p27_shortlist_df = pd.read_csv(ROOT / "reports/phase27/phase27_final_shortlist_corrected.csv")

    # 2. Identifier harmonization
    harm_rows = build_identifier_harmonization_table(
        gene_map_df=gene_map_df,
        chembl_targets_df=stage_d_targets_df,
        visibility_df=vis_df,
        cohort_chembl_df=cohort_chembl_df,
    )
    pd.DataFrame(harm_rows).to_csv(reports_dir / "phase29_identifier_harmonization.csv", index=False)

    # 3. Strictly separated evidence tables
    rna_rows = build_rna_evidence_table(
        p27_deseq2_df=p27_deseq2_df,
        p18_ext_df=p18_ext_df,
        p27_cropseq_5ag_df=p27_crop5_df,
        p27_cropseq_17_df=p27_crop17_df,
        p27_drug_rna_sep_df=p27_drug_sep_df,
        gse153697_df=gse153697_df,
        gse176418_df=gse176418_df,
        ikaros_df=ikaros_df,
    )
    rna_df = pd.DataFrame(rna_rows)
    rna_df.to_csv(reports_dir / "phase29_rna_evidence.csv", index=False)

    protein_rows = build_surface_and_total_protein_table(
        mendeley_df=mendeley_df,
        mendeley_pairs_df=mendeley_pairs_df,
        pxd_df=pxd_df,
        pxd_meta_df=pxd_meta_df,
        ccle_df=ccle_df,
        ccle_meta_df=ccle_meta_df,
    )
    protein_df = pd.DataFrame(protein_rows)
    protein_df.to_csv(reports_dir / "phase29_surface_and_total_protein_evidence.csv", index=False)

    cg_rows = build_cellgemma_technical_emissions_table(
        p28_target_qc_df=p28_target_qc_df,
        p28_gene_freq_df=p28_gene_freq_df,
        p28_trunc_df=p28_trunc_df,
        p26_vis_df=vis_df,
        stage_c_targets_df=stage_c_targets_df,
        chembl_targets_df=stage_d_targets_df,
        downloads_zip=downloads_zip,
    )
    cg_df = pd.DataFrame(cg_rows)
    cg_df.to_csv(reports_dir / "phase29_cellgemma_technical_emissions.csv", index=False)

    chembl_rows = build_chembl_drug_target_table(
        stage_d_targets_df=stage_d_targets_df,
        stage_d_compounds_df=stage_d_compounds_df,
        stage_d_bio_df=stage_d_bio_df,
        stage_d_mech_df=stage_d_mech_df,
        cohort_chembl_df=cohort_chembl_df,
        cohort_bio_df=cohort_bio_df,
    )
    chembl_df = pd.DataFrame(chembl_rows)
    chembl_df.to_csv(reports_dir / "phase29_chembl_drug_target_evidence.csv", index=False)

    safety_rows = build_cohort_safety_context_table(
        gtex_df=gtex_df,
        hpa_df=hpa_df,
        cn_df=cn_df,
        stage_c_targets_df=stage_c_targets_df,
    )
    safety_df = pd.DataFrame(safety_rows)
    safety_df.to_csv(reports_dir / "phase29_cohort_safety_context.csv", index=False)

    # 4. Target-antigen-specific non-pooled summary
    summary_rows = build_antigen_evidence_summary(
        rna_df=rna_df,
        protein_df=protein_df,
        cellgemma_df=cg_df,
        chembl_targets_df=stage_d_targets_df,
        safety_df=safety_df,
        visibility_df=vis_df,
    )
    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(reports_dir / "phase29_antigen_evidence_summary.csv", index=False)

    # 5. Drug-target-antigen hypothesis graph
    hyp_rows = build_drug_target_antigen_hypotheses(
        rna_df=rna_df,
        chembl_df=chembl_df,
        cellgemma_df=cg_df,
        secondary_risk_df=secondary_risk_df,
        safety_df=safety_df,
        p18_ext_df=p18_ext_df,
    )
    hyp_df = pd.DataFrame(hyp_rows)
    hyp_df.to_csv(reports_dir / "phase29_drug_target_antigen_hypotheses.csv", index=False)

    # 6. Conservative scoring, watchlist separation, Phase 27 delta & fail-closed invariant gate
    prio_rows, watch_rows = score_and_partition_hypotheses(hyp_df)
    prio_df = pd.DataFrame(prio_rows)
    watch_df = pd.DataFrame(watch_rows)
    inv_res = validate_phase29_scientific_invariants(
        rna_df=rna_df,
        protein_df=protein_df,
        cellgemma_df=cg_df,
        prio_df=prio_df,
        watch_df=watch_df,
    )
    prio_df.to_csv(reports_dir / "phase29_candidate_prioritization.csv", index=False)
    watch_df.to_csv(reports_dir / "phase29_adverse_and_unresolved_watchlist.csv", index=False)

    delta_rows = build_phase27_comparison_delta(
        p27_shortlist_df=p27_shortlist_df,
        prio_rows=prio_rows,
        watch_rows=watch_rows,
    )
    delta_df = pd.DataFrame(delta_rows)
    delta_df.to_csv(reports_dir / "phase29_phase27_comparison_delta.csv", index=False)

    # 7. Figures
    figures = generate_phase29_figures(
        summary_df=summary_df,
        rna_df=rna_df,
        protein_df=protein_df,
        cellgemma_df=cg_df,
        p28_target_qc_df=p28_target_qc_df,
        prio_df=prio_df,
        watch_df=watch_df,
        safety_df=safety_df,
        secondary_risk_df=secondary_risk_df,
        figures_dir=figures_dir,
    )

    # Verify strict read-only immutability across ALL hashed input files
    input_check = verify_inputs_unchanged(pre_hashes)
    if not input_check["all_unchanged"]:
        raise RuntimeError(f"Input file(s) changed during read-only Phase 29 run: {input_check['mismatches']}")

    meta = {
        "generated_utc": utc_now_iso(),
        "invariants_passed": bool(inv_res["all_invariants_passed"]),
    }
    write_phase29_report(
        out_path=reports_dir / "phase29_integration_report.md",
        meta=meta,
        inventory_df=inventory_df,
        summary_df=summary_df,
        prio_df=prio_df,
        watch_df=watch_df,
        delta_df=delta_df,
        p28_summary=p28_summary,
        input_check=input_check,
        figures=figures,
    )
    prov_path = write_phase29_provenance(
        reports_dir=reports_dir,
        meta=meta,
        input_check=input_check,
        pre_hashes=pre_hashes,
    )
    return {
        "meta": meta,
        "input_check": input_check,
        "n_inventory": len(inventory_df),
        "n_rna": len(rna_df),
        "n_protein": len(protein_df),
        "n_cellgemma": len(cg_df),
        "n_chembl": len(chembl_df),
        "n_prio": len(prio_df),
        "n_watch": len(watch_df),
        "n_delta": len(delta_df),
        "n_moderate": int((prio_df["confidence_tier"] == "MODERATE").sum()),
        "n_high": int((prio_df["confidence_tier"] == "HIGH").sum() + (watch_df["confidence_tier"] == "HIGH").sum()),
        "figures": [fp.name for fp in figures],
        "provenance_path": str(prov_path),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run isolated CPU-only read-only Phase 29 evidence integration.")
    parser.add_argument("--reports-dir", type=Path, default=DEFAULT_REPORTS_DIR)
    parser.add_argument("--downloads-zip", type=Path, default=DEFAULT_DOWNLOADS_ZIP)
    args = parser.parse_args(argv)
    res = run_phase29_pipeline(reports_dir=args.reports_dir, downloads_zip=args.downloads_zip)
    print(
        f"Phase 29 complete: inv={res['n_inventory']} | rna={res['n_rna']} | prot={res['n_protein']} | "
        f"cg={res['n_cellgemma']} | chembl={res['n_chembl']} | prio={res['n_prio']} | watch={res['n_watch']} | "
        f"MODERATE={res['n_moderate']} | HIGH={res['n_high']} | inputs_unchanged={res['input_check']['all_unchanged']} | "
        f"figures={len(res['figures'])}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
