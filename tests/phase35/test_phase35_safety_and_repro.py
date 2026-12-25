"""Tests for Phase 35 official safety tables, DepMap CN isolation, and Phase 29 immutability."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
P35 = ROOT / "reports/phase35"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def test_phase35_gtex_v8_and_hpa_tables_integrity() -> None:
    gtex = pd.read_csv(P35 / "phase35_gtex_v8_tissue_expression.csv")
    assert len(gtex) == 162  # 54 GTEx v8 tissues x 3 genes (CD33, CD38, GPNMB)
    assert set(gtex["gene_symbol"]) == {"CD33", "CD38", "GPNMB"}
    assert (gtex["unit"] == "TPM").all()
    assert (gtex["clinical_toxicity_proven"] == False).all()  # noqa: E712
    assert (gtex["phase29_score_impact"] == "NONE_SEPARATE_PHASE35_TABLE").all()
    assert gtex.groupby("gene_symbol").size().to_dict() == {"CD33": 54, "CD38": 54, "GPNMB": 54}

    # Verify GPNMB matches existing Phase 14 gtex_v8_safety_summary.csv identically
    p14 = pd.read_csv(ROOT / "reports/phase14/gtex_v8_safety_summary.csv")
    p14_gp = p14[p14["gene_symbol"] == "GPNMB"].iloc[0]
    p35_sum = pd.read_csv(P35 / "phase35_safety_summary.csv")
    p35_gp = p35_sum[p35_sum["gene_symbol"] == "GPNMB"].iloc[0]
    assert int(p35_gp["gtex_non_lymphoid_ge_10_tpm"]) == int(p14_gp["gtex_non_lymphoid_ge_10_tpm"])
    assert int(p35_gp["gtex_non_lymphoid_ge_1_tpm"]) == int(p14_gp["gtex_non_lymphoid_ge_1_tpm"])
    assert round(float(p35_gp["gtex_max_non_lymphoid_tpm"]), 3) == round(float(p14_gp["gtex_max_non_lymphoid_tpm"]), 3)

    hpa = pd.read_csv(P35 / "phase35_hpa_safety_evidence.csv")
    assert not hpa.empty
    assert (hpa["unit"] == "nTPM").all()
    assert (hpa["clinical_toxicity_proven"] == False).all()  # noqa: E712
    assert (hpa["phase29_score_impact"] == "NONE_SEPARATE_PHASE35_TABLE").all()
    assert set(hpa["atlas_layer"]).issubset({"RNA_tissue_specific_nTPM", "RNA_blood_cell_specific_nTPM"})

    # GPNMB missing IHC reliability must stay explicit (never fabricated)
    gp_ih = str(p35_gp["hpa_ihc_reliability"])
    assert gp_ih == "MISSING_NOT_REPORTED"


def test_phase35_depmap_cn_strictly_separate_from_expression() -> None:
    cn = pd.read_csv(P35 / "phase35_depmap_cn_safety_context.csv")
    assert len(cn) == 3
    assert set(cn["gene_symbol"]) == {"CD33", "CD38", "GPNMB"}
    assert (cn["combined_with_normal_tissue_expression"] == False).all()  # noqa: E712
    assert (cn["n_b_all_lines"] == 33).all()
    assert (cn["b_all_median_abs_cn"] == 2.0).all()
    assert (cn["b_all_deep_del_lt_0_5"] == 0).all()
    cd33 = cn[cn["gene_symbol"] == "CD33"].iloc[0]
    cd38 = cn[cn["gene_symbol"] == "CD38"].iloc[0]
    gpnmb = cn[cn["gene_symbol"] == "GPNMB"].iloc[0]
    assert int(cd33["b_all_het_loss_lt_1_5"]) == 0 and int(cd33["b_all_gain_gt_2_5"]) == 4
    assert int(cd38["b_all_het_loss_lt_1_5"]) == 3 and int(cd38["b_all_gain_gt_2_5"]) == 7
    assert int(gpnmb["b_all_het_loss_lt_1_5"]) == 6 and int(gpnmb["b_all_gain_gt_2_5"]) == 8


def test_phase29_scores_and_manifests_preserved_in_phase35() -> None:
    prio = pd.read_csv(ROOT / "reports/phase29/phase29_candidate_prioritization.csv")
    wl = pd.read_csv(ROOT / "reports/phase29/phase29_adverse_and_unresolved_watchlist.csv")
    hyp = pd.read_csv(ROOT / "reports/phase29/phase29_drug_target_antigen_hypotheses.csv")
    comb = pd.concat([prio, wl], ignore_index=True)

    assert len(hyp) == 296 and len(prio) == 285 and len(wl) == 11
    assert (comb["confidence_tier"] == "HIGH").sum() == 0
    assert (comb["confidence_tier"] == "MODERATE").sum() == 2
    assert (comb["confidence_tier"] == "LOW").sum() == 224
    assert (comb["confidence_tier"] == "INSUFFICIENT_EVIDENCE").sum() == 70
    assert (comb["cellgemma_weight"].astype(float) == 0.0).all()
    assert float(prio[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::CD22"].iloc[0]["conservative_score_0_to_0_70"]) == 0.355
    assert float(prio[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::MS4A1"].iloc[0]["conservative_score_0_to_0_70"]) == 0.355
    assert float(prio[prio["hypothesis_id"] == "DIRECT::DEXAMETHASONE::CD33"].iloc[0]["conservative_score_0_to_0_70"]) == 0.12

    for rel, key, exp_n in [
        ("reports/phase29/phase29_provenance_report.json", "generated_artifacts", 19),
        ("reports/phase30/phase30_submission_manifest.json", "entries", 63),
        ("reports/phase33/phase33_audit_manifest.json", "generated_reports", 6),
        ("reports/phase34/phase34_manifest.json", "deliverables", 9),
    ]:
        items = json.loads((ROOT / rel).read_text(encoding="utf-8"))[key]
        assert len(items) == exp_n
        for it in items:
            fp = ROOT / it["path"]
            assert fp.exists() and fp.stat().st_size == it["bytes"] and _sha256(fp) == it["sha256"]
