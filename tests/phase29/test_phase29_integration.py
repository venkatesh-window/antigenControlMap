"""Automated validation tests for isolated, CPU-only, read-only Phase 29 integration."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd
import pytest

from src.pipeline.phase29.harmonize import (
    harmonize_cell_line,
    harmonize_compound_name,
    harmonize_gene_symbol,
)
from src.pipeline.phase29.inventory import DEFAULT_REPORTS_DIR, POST_TREATMENT_NOT_MEASURED, ROOT
from src.pipeline.phase29.scoring import (
    assign_role_and_confidence,
    validate_phase29_scientific_invariants,
)

EMOJI_RE = re.compile("[\U0001F300-\U0001FAFF\U00002600-\U000027BF]+")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def test_phase29_identifier_harmonization_rules() -> None:
    assert harmonize_gene_symbol("KIAA0922") == ("TMEM131L", True)
    assert harmonize_gene_symbol("CD20/MS4A1") == ("MS4A1", True)
    assert harmonize_gene_symbol("CD20|MS4A1|AHS0008|pAbO") == ("MS4A1", True)
    assert harmonize_gene_symbol("CD19") == ("CD19", False)

    assert harmonize_cell_line("KOPN8")["canonical_cell_line"] == "KOPN-8"
    assert harmonize_cell_line("REH-WT")["canonical_cell_line"] == "REH"
    assert harmonize_cell_line("REH-GCR")["canonical_cell_line"] == "REH-GCR"
    assert harmonize_cell_line("Jurkat")["is_b_all"] is False
    assert harmonize_cell_line("BM17492")["is_healthy_control"] is True
    assert harmonize_cell_line("BM17492")["is_b_all"] is False
    assert harmonize_cell_line("Bcell")["is_healthy_control"] is True
    assert harmonize_compound_name("5-Azacytidine") == "AZACITIDINE"
    assert harmonize_compound_name("Malt1-Mi2") == "MALT1-MI2"


def test_phase29_scientific_guards_fail_closed() -> None:
    base_hyp = {
        "hypothesis_id": "DIRECT::TEST::CD22",
        "hypothesis_path_type": "DIRECT_DRUG_TO_ANTIGEN_RNA",
        "compound_name": "TestDrug",
        "target_antigen": "CD22",
        "n_b_all_rna_up_lines": 1,
        "n_b_all_rna_down_lines": 0,
        "n_b_all_rna_up_n_ge3": 1,
        "n_independent_rna_up_datasets": 1,
        "same_dataset_cd19_or_cd22_down": False,
        "is_direction_only_source": False,
        "chembl_id_resolved": True,
        "collateral_risk_score": 0.0,
        "per_line_rna_summary": "KOPN-8:RNA_UP(n=4)",
        "best_human_pchembl": 9.0,
        "n_human_pchembl_records": 5,
        "mechanisms_of_action": "NOT_LISTED_IN_CHEMBL",
        "antigen_safety_tier": "MODERATE_NON_LYMPHOID_EXPRESSION",
        "uncertainty_flags": "FLAG_NO_POST_TREATMENT_SURFACE_PROTEIN",
    }

    # Non-zero CellGemma weight must raise
    with pytest.raises(ValueError, match="cellgemma_weight"):
        assign_role_and_confidence(base_hyp, cellgemma_weight=0.1)

    # Claiming post-treatment surface protein verification must raise
    with pytest.raises(ValueError, match="post-treatment"):
        assign_role_and_confidence(base_hyp, post_treatment_surface_protein_verified=True)

    # Adverse / unresolved / discordant roles never qualify for MODERATE or prioritization
    adv = dict(base_hyp, n_b_all_rna_up_lines=0, n_b_all_rna_down_lines=1, n_b_all_rna_up_n_ge3=0)
    sc_adv = assign_role_and_confidence(adv)
    assert sc_adv["hypothesis_direction_role"] == "ADVERSE_SIGNAL_RNA_DOWN"
    assert sc_adv["confidence_tier"] == "LOW"
    assert sc_adv["on_adverse_or_unresolved_watchlist"] is True

    unres = dict(base_hyp, chembl_id_resolved=False)
    sc_unres = assign_role_and_confidence(unres)
    assert sc_unres["confidence_tier"] == "LOW"
    assert sc_unres["on_adverse_or_unresolved_watchlist"] is True

    small_n_only = dict(base_hyp, n_b_all_rna_up_n_ge3=0, uncertainty_flags="FLAG_SMALL_N_DISPERSION_SENSITIVE")
    sc_sn = assign_role_and_confidence(small_n_only)
    assert sc_sn["confidence_tier"] == "LOW"

    # Two sublines from ONE n=2 vs 2 dataset do NOT satisfy independent replication for MODERATE
    two_sublines_one_ds = dict(
        base_hyp,
        n_b_all_rna_up_lines=2,
        n_b_all_rna_up_n_ge3=0,
        n_independent_rna_up_datasets=1,
        uncertainty_flags="FLAG_SMALL_N_DISPERSION_SENSITIVE",
    )
    sc_2s = assign_role_and_confidence(two_sublines_one_ds)
    assert sc_2s["confidence_tier"] == "LOW"

    # Same drug downregulating CD19 or CD22 in the same B-ALL dataset blocks MODERATE even with n>=3
    same_ds_coll = dict(base_hyp, same_dataset_cd19_or_cd22_down=True)
    sc_coll = assign_role_and_confidence(same_ds_coll)
    assert sc_coll["confidence_tier"] == "LOW"
    assert sc_coll["same_dataset_cd19_cd22_down_penalty"] == 0.08

    # Invariant gate catches synthetic violations
    bad_rna = pd.DataFrame([{"dataset_id": "GSE214319", "is_primary_for_dataset": True, "modality_platform": "rnaseq_gpl24676_deseq2_vst", "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED}])
    bad_prot = pd.DataFrame([{"dataset_id": "CCLE_PROTEOMICS_2020", "protein_measurement_tier": "SURFACE_PROTEIN", "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED}])
    bad_cg = pd.DataFrame([{"cellgemma_weight": 0.25, "b_all_decoder_matched": True}])
    bad_prio = pd.DataFrame([{"hypothesis_direction_role": "ADVERSE_SIGNAL_RNA_DOWN", "chembl_id_resolved": False, "confidence_tier": "HIGH", "cellgemma_weight": 0.1, "b_all_decoder_matched": True, "post_treatment_surface_protein_status": "MEASURED", "car_t_efficacy_claimed": True, "clinical_efficacy_claimed": True}])
    with pytest.raises(ValueError, match="Phase 29 scientific invariant failure"):
        validate_phase29_scientific_invariants(
            rna_df=bad_rna,
            protein_df=bad_prot,
            cellgemma_df=bad_cg,
            prio_df=bad_prio,
            watch_df=pd.DataFrame(),
        )


def test_phase29_real_deliverables_invariants_and_hashes() -> None:
    expected_csvs = (
        "phase29_evidence_inventory.csv",
        "phase29_identifier_harmonization.csv",
        "phase29_rna_evidence.csv",
        "phase29_surface_and_total_protein_evidence.csv",
        "phase29_cellgemma_technical_emissions.csv",
        "phase29_chembl_drug_target_evidence.csv",
        "phase29_cohort_safety_context.csv",
        "phase29_antigen_evidence_summary.csv",
        "phase29_drug_target_antigen_hypotheses.csv",
        "phase29_candidate_prioritization.csv",
        "phase29_adverse_and_unresolved_watchlist.csv",
        "phase29_phase27_comparison_delta.csv",
    )
    for fn in expected_csvs + ("phase29_integration_report.md", "phase29_provenance_report.json"):
        assert (DEFAULT_REPORTS_DIR / fn).exists(), f"Missing {fn}"

    expected_figs = (
        "fig1_evidence_availability_heatmap.png",
        "fig2_rna_evidence_by_modality_facet.png",
        "fig3_baseline_rna_vs_abseq_decoupling.png",
        "fig4_cellgemma_stage1_qc_vs_stage_c_overlap.png",
        "fig5_hypothesis_tier_and_uncertainty_profile.png",
        "fig6_safety_and_collateral_risk_matrix.png",
    )
    for fg in expected_figs:
        fp = DEFAULT_REPORTS_DIR / "figures" / fg
        assert fp.exists() and fp.stat().st_size > 15_000, f"Missing/tiny figure {fg}"

    rna_df = pd.read_csv(DEFAULT_REPORTS_DIR / "phase29_rna_evidence.csv")
    prot_df = pd.read_csv(DEFAULT_REPORTS_DIR / "phase29_surface_and_total_protein_evidence.csv")
    cg_df = pd.read_csv(DEFAULT_REPORTS_DIR / "phase29_cellgemma_technical_emissions.csv")
    ch_df = pd.read_csv(DEFAULT_REPORTS_DIR / "phase29_chembl_drug_target_evidence.csv")
    prio_df = pd.read_csv(DEFAULT_REPORTS_DIR / "phase29_candidate_prioritization.csv")
    watch_df = pd.read_csv(DEFAULT_REPORTS_DIR / "phase29_adverse_and_unresolved_watchlist.csv")
    summary_df = pd.read_csv(DEFAULT_REPORTS_DIR / "phase29_antigen_evidence_summary.csv")

    # Re-run fail-closed scientific invariants on real saved CSVs
    assert validate_phase29_scientific_invariants(
        rna_df=rna_df,
        protein_df=prot_df,
        cellgemma_df=cg_df,
        prio_df=prio_df,
        watch_df=watch_df,
    )["all_invariants_passed"] is True

    # GSE214319 VST strictly non-primary (no double-count)
    vst = rna_df[(rna_df["dataset_id"] == "GSE214319") & (rna_df["modality_platform"] == "rnaseq_gpl24676_deseq2_vst")]
    assert len(vst) == 15 and (vst["is_primary_for_dataset"] == False).all()  # noqa: E712

    # Jurkat strictly non-B-ALL; E-MTAB-13204 strictly n=1 biological replicate
    assert (rna_df[rna_df["canonical_cell_line"] == "Jurkat"]["is_b_all"] == False).all()  # noqa: E712
    assert (rna_df[rna_df["dataset_id"] == "E-MTAB-13204_syn53165493"]["n_biological_replicates_per_arm"] == 1).all()

    # Malt1-Mi2 strictly unresolved and on watchlist
    m1 = ch_df[ch_df["compound_name_norm"] == "MALT1-MI2"]
    assert len(m1) == 1 and bool(m1.iloc[0]["chembl_id_resolved"]) is False and m1.iloc[0]["molecule_chembl_id"] == "UNRESOLVED_CHEMBL_ID"
    assert not (prio_df["compound_name_norm"] == "MALT1-MI2").any()
    assert (watch_df["compound_name_norm"] == "MALT1-MI2").any()

    # Phase 28 QC flags preserved inside Phase 29 CellGemma technical table
    live_cg = cg_df[cg_df["perturbation_target_library"] != "NONE_OF_17_TARGETS"]
    assert live_cg["potentially_truncated"].astype(bool).any()
    assert (live_cg["within_target_self_overlap_pair"].astype(bool)).any()
    cd19_cg = cg_df[cg_df["emitted_gene"] == "CD19"]
    assert len(cd19_cg) == 1 and cd19_cg.iloc[0]["emission_direction"] == "NOT_EMITTED_0_OF_17"

    # Non-pooled summary invariants
    assert len(summary_df) == 10
    assert (summary_df["pooled_cross_modality_effect_computed"] == False).all()  # noqa: E712
    assert (summary_df["post_treatment_surface_protein_status"] == POST_TREATMENT_NOT_MEASURED).all()
    assert (summary_df["car_t_efficacy_claimed"] == False).all()  # noqa: E712

    # Provenance hashes & input immutability
    prov = json.loads((DEFAULT_REPORTS_DIR / "phase29_provenance_report.json").read_text(encoding="utf-8"))
    assert prov["cpu_only"] is True and prov["gpu_used"] is False
    assert prov["cellgemma_inference_rerun"] is False and prov["live_api_calls"] is False
    assert prov["cellgemma_weight"] == 0.0 and prov["high_confidence_count"] == 0
    assert prov["input_immutability"]["all_unchanged"] is True
    for item in prov["generated_artifacts"]:
        fp = ROOT / item["path"]
        assert fp.exists(), f"Missing artifact {item['path']}"
        assert fp.stat().st_size == item["bytes"], f"Size mismatch {item['path']}"
        assert _sha256(fp) == item["sha256"], f"SHA-256 mismatch {item['path']}"

    # Targeted scientific-audit regression assertions on the 3 key candidates
    mod_df = prio_df[prio_df["confidence_tier"] == "MODERATE"]
    assert set(mod_df["hypothesis_id"].tolist()) == {"DIRECT::PANOBINOSTAT::CD22", "DIRECT::PANOBINOSTAT::MS4A1"}
    assert (prio_df["confidence_tier"] == "HIGH").sum() == 0
    assert (watch_df["confidence_tier"] == "HIGH").sum() == 0

    pano_cd22 = prio_df[prio_df["hypothesis_id"] == "DIRECT::PANOBINOSTAT::CD22"].iloc[0]
    assert pano_cd22["confidence_tier"] == "MODERATE"
    assert float(pano_cd22["conservative_score_0_to_0_70"]) == 0.355
    assert "FLAG_SINGLE_LINE_KOPN8_ONLY" in str(pano_cd22["uncertainty_flags"])
    assert "FLAG_PAIRED_ONLY_WELCH_FDR_0_176" in str(pano_cd22["uncertainty_flags"])
    assert float(pano_cd22["cellgemma_weight"]) == 0.0
    assert pano_cd22["chembl_bioactivity_scope"] == "biochemical_potency_primary_drug_target_not_direct_antigen_binding"

    pano_ms4a1 = prio_df[prio_df["hypothesis_id"] == "DIRECT::PANOBINOSTAT::MS4A1"].iloc[0]
    assert pano_ms4a1["confidence_tier"] == "MODERATE"
    assert float(pano_ms4a1["conservative_score_0_to_0_70"]) == 0.355
    assert "FLAG_SINGLE_LINE_KOPN8_ONLY" in str(pano_ms4a1["uncertainty_flags"])
    assert "FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED" in str(pano_ms4a1["uncertainty_flags"])
    assert float(pano_ms4a1["cellgemma_weight"]) == 0.0
    assert pano_ms4a1["chembl_bioactivity_scope"] == "biochemical_potency_primary_drug_target_not_direct_antigen_binding"

    dex_cd33 = prio_df[prio_df["hypothesis_id"] == "DIRECT::DEXAMETHASONE::CD33"].iloc[0]
    assert dex_cd33["confidence_tier"] == "LOW"
    assert float(dex_cd33["conservative_score_0_to_0_70"]) == 0.12
    assert int(dex_cd33["n_independent_rna_up_datasets"]) == 1
    assert bool(dex_cd33["same_dataset_cd19_or_cd22_down"]) is True
    assert "NOT_IN_PHASE14_RISK_TABLE" in str(dex_cd33["uncertainty_flags"])
    assert "MISSING_FROM_LOCAL_SAFETY_PANEL" in str(dex_cd33["uncertainty_flags"])
    assert "FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN" in str(dex_cd33["uncertainty_flags"])
    assert "FLAG_SINGLE_DATASET_N2_SUBLINES_NOT_INDEPENDENT" in str(dex_cd33["uncertainty_flags"])
    assert dex_cd33["antigen_safety_tier"] == "MISSING_FROM_LOCAL_SAFETY_PANEL"
    assert float(dex_cd33["cellgemma_weight"]) == 0.0
    assert dex_cd33["chembl_bioactivity_scope"] == "biochemical_potency_primary_drug_target_not_direct_antigen_binding"

    # Zero emojis
    for fn in ("phase29_integration_report.md", "phase29_provenance_report.json"):
        txt = (DEFAULT_REPORTS_DIR / fn).read_text(encoding="utf-8")
        assert EMOJI_RE.search(txt) is None, f"Emoji detected in {fn}"
