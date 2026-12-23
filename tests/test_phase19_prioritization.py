"""Tests for Phase 19 evidence-weighted prioritization integrity, confidence caps & safety honesty."""

from __future__ import annotations

import json
import re

import numpy as np
import pandas as pd

from config.settings import get_settings
from src.validation.phase19_prioritization import ANTIGENS, SCORE_CEILING_NO_SURFACE_PROOF, VALID_CONFIDENCE

EMOJI_RE = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")


def test_phase19_outputs_exist_and_schema_complete() -> None:
    rep = get_settings().reports_dir / "phase19"
    for fn in (
        "phase19_candidate_prioritization.md",
        "candidate_rankings.csv",
        "candidate_evidence_matrix.csv",
        "phase19_provenance.json",
    ):
        p = rep / fn
        assert p.exists() and p.stat().st_size > 0, f"Missing Phase 19 output: {p}"

    mat = pd.read_csv(rep / "candidate_evidence_matrix.csv")
    rnk = pd.read_csv(rep / "candidate_rankings.csv")
    prov = json.loads((rep / "phase19_provenance.json").read_text(encoding="utf-8"))

    assert len(mat) == 95  # 19 candidates x 5 target antigens
    assert len(rnk) == 95
    assert set(mat["target_antigen"].unique()) == set(ANTIGENS)
    assert int(mat.duplicated(subset=["target_antigen", "candidate_name"]).sum()) == 0
    assert list(rnk["overall_rank"]) == list(range(1, 96))
    assert set(rnk["confidence_category"].unique()).issubset(VALID_CONFIDENCE)
    assert len(prov["upstream_inputs"]) == 10
    assert all(len(v["sha256"]) == 64 for v in prov["upstream_inputs"].values())


def test_phase19_confidence_caps_and_no_clinical_or_surface_claims() -> None:
    rep = get_settings().reports_dir / "phase19"
    rnk = pd.read_csv(rep / "candidate_rankings.csv")

    # Zero post-perturbation protein/surface assays -> ZERO HIGH confidence assignments allowed!
    assert (rnk["post_perturbation_protein_proven"] == False).all()  # noqa: E712
    assert (rnk["post_perturbation_surface_proven"] == False).all()  # noqa: E712
    assert (rnk["confidence_category"] != "HIGH").all()
    assert (rnk["clinical_efficacy_claimed"] == False).all()  # noqa: E712
    assert (rnk["therapeutic_recommendation"] == False).all()  # noqa: E712

    # Score ceiling <= 0.70 enforced on all scored rows; untested/not-measured stay NaN (never fabricated 0)
    scored = rnk["priority_score_0_to_0_70"].dropna()
    assert (scored >= 0.0).all()
    assert (scored <= SCORE_CEILING_NO_SURFACE_PROOF).all()

    untested = rnk[rnk["evidence_class"] == "computational_hypothesis"]
    assert not untested.empty
    assert (untested["confidence_category"] == "INSUFFICIENT_EVIDENCE").all()
    assert untested["priority_score_0_to_0_70"].isna().all()

    cd276_217 = rnk[(rnk["candidate_name"] == "ZNF217") & (rnk["target_antigen"] == "CD276")].iloc[0]
    assert cd276_217["direction_of_effect"] == "NOT_MEASURED"
    assert cd276_217["confidence_category"] == "INSUFFICIENT_EVIDENCE"
    assert np.isnan(cd276_217["priority_score_0_to_0_70"])


def test_phase19_modality_penalties_safety_and_zero_emojis() -> None:
    rep = get_settings().reports_dir / "phase19"
    rnk = pd.read_csv(rep / "candidate_rankings.csv")

    # Non-poolable modality separation & key factual findings
    pano_ms4a1 = rnk[(rnk["candidate_name"] == "Panobinostat") & (rnk["target_antigen"] == "MS4A1")].iloc[0]
    assert pano_ms4a1["evidence_modality"] == "microarray_gpl570_rma_log2"
    assert pano_ms4a1["confidence_category"] == "MODERATE"
    assert "KOPN8" in pano_ms4a1["direction_of_effect"]

    # ZNF217 KO MS4A1 is RNA_DOWN (negative/adverse), never ranked as UP restoration
    z217_ms4a1 = rnk[(rnk["candidate_name"] == "ZNF217") & (rnk["target_antigen"] == "MS4A1")].iloc[0]
    assert "DOWN" in z217_ms4a1["direction_of_effect"]
    assert z217_ms4a1["overall_rank"] > pano_ms4a1["overall_rank"]

    # Pan-essentiality penalized on ZNF143 / NUDT21 / SRSF3
    for g in ("ZNF143", "NUDT21", "SRSF3"):
        sub = rnk[(rnk["candidate_name"] == g) & (rnk["target_antigen"] == "CD19")].iloc[0]
        assert "pan_essential" in str(sub["safety_flags"])
        assert float(sub["safety_penalty"]) >= 0.15

    # GSE214319 low-power n=2 divergent CD19/CD22 REH-GCR stays INSUFFICIENT_EVIDENCE
    dex_cd19 = rnk[(rnk["candidate_name"] == "Dexamethasone") & (rnk["target_antigen"] == "CD19")].iloc[0]
    assert dex_cd19["confidence_category"] == "INSUFFICIENT_EVIDENCE"
    assert float(dex_cd19["context_component"]) < 0.0

    # CD33 missing from cached HPA/GTEx must be explicitly flagged rather than inventing TPM numbers
    cd33_row = rnk[(rnk["candidate_name"] == "PAX5") & (rnk["target_antigen"] == "CD33")].iloc[0]
    assert "CD33 absent from cached HPA/GTEx" in str(cd33_row["normal_tissue_safety_concerns"])

    # Zero emojis
    root = get_settings().project_root
    for rel in (
        "src/validation/phase19_prioritization.py",
        "tests/test_phase19_prioritization.py",
        "reports/phase19/phase19_candidate_prioritization.md",
    ):
        assert not EMOJI_RE.findall((root / rel).read_text(encoding="utf-8")), f"Emoji found in {rel}"
