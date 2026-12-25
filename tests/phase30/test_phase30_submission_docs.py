"""Verification tests for Phase 30 final documentation, manifest hashes, links, and safeguards."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MANIFEST_PATH = ROOT / "reports/phase30/phase30_submission_manifest.json"
LINK_RE = re.compile(r"\[[^\]]+\]\(([^)#\s]+)(?:#[^)]*)?\)")
EMOJI_RE = re.compile("[\U0001F300-\U0001FAFF\U00002600-\U000027BF]+")

REQUIRED_DOCS = (
    "README.md",
    "LIMITATIONS.md",
    "REPRODUCIBILITY.md",
    "DATA_PROVENANCE.md",
    "CELLGEMMA_INFERENCE_RESULTS.md",
    "SCIENTIFIC_VALIDATION_REPORT.md",
    "docs/phase30_final_manuscript.md",
    "docs/phase30_presentation_outline.md",
    "docs/phase30_reproducibility_checklist.md",
    "reports/phase30/phase30_submission_manifest.json",
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def test_phase30_required_docs_structure_and_mandatory_findings() -> None:
    for rel in REQUIRED_DOCS:
        fp = ROOT / rel
        assert fp.exists() and fp.stat().st_size > 200, f"Missing or empty: {rel}"

    ms = (ROOT / "docs/phase30_final_manuscript.md").read_text(encoding="utf-8")
    for sec_num in range(1, 18):
        assert f"## {sec_num}. " in ms, f"Manuscript missing section {sec_num}"

    for token in (
        "0/13",
        "17/17",
        "PASS_WITH_QC_FLAGS",
        "11/17",
        "6/17",
        "113",
        "296",
        "HIGH = 0",
        "MODERATE = 2",
        "LOW = 224",
        "INSUFFICIENT_EVIDENCE = 70",
        "0.3550",
        "0.1200",
        "cellgemma_weight = 0.0",
        "0.1760",
        "0.0300",
        "NOT EXPERIMENTALLY MEASURED",
        "NOT PERFORMED",
        "68b8609441917a87f35a4b432dcf8568217f80ca",
    ):
        assert token in ms, f"Missing mandatory finding {token!r} in manuscript"

    slides = (ROOT / "docs/phase30_presentation_outline.md").read_text(encoding="utf-8")
    slide_headers = re.findall(r"^### Slide \d+ ", slides, flags=re.MULTILINE)
    assert 12 <= len(slide_headers) <= 14, f"Expected 12-14 slides, found {len(slide_headers)}"

    chk = (ROOT / "docs/phase30_reproducibility_checklist.md").read_text(encoding="utf-8")
    for token in ("31 / 40", "8 / 40", "1 / 40", "b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561", "--input-zip", "--downloads-zip"):
        assert token in chk, f"Missing reproducibility token {token!r}"

    # Verify dependency and ignore updates
    req = (ROOT / "requirements.txt").read_text(encoding="utf-8")
    assert "pydeseq2>=0.7.0,<1.0.0" in req
    assert "# torch>=2.0.0" in req
    gi = (ROOT / ".gitignore").read_text(encoding="utf-8")
    assert "*.rds" in gi

    # Zero emojis & zero forbidden claims across all Phase 30 / updated root docs
    for rel in REQUIRED_DOCS:
        txt = (ROOT / rel).read_text(encoding="utf-8")
        assert EMOJI_RE.search(txt) is None, f"Emoji found in {rel}"
        for bad_pat in (r"proven antigen restoration", r"clinical efficacy confirmed", r"car-t efficacy proven"):
            assert re.search(bad_pat, txt, flags=re.IGNORECASE) is None, f"Unsupported claim {bad_pat!r} in {rel}"


def test_phase30_submission_manifest_hashes_and_candidate_consistency() -> None:
    man = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    assert man["authoritative_project_commit"] == "68b8609441917a87f35a4b432dcf8568217f80ca"
    assert man["authoritative_figures_count"] == 18
    assert man["entry_count"] == len(man["entries"])

    s = man["final_scientific_summary"]
    assert s["cellgemma_scoring_weight"] == 0.0
    assert s["phase29_high_confidence"] == 0
    assert s["phase29_moderate_confidence"] == 2
    assert s["phase29_low_confidence"] == 224
    assert s["phase29_insufficient_evidence"] == 70
    assert s["post_treatment_surface_antigen_restoration"] == "NOT_EXPERIMENTALLY_MEASURED"
    assert s["car_t_cytolysis_efficacy_validation"] == "NOT_PERFORMED"

    for it in man["entries"]:
        fp = ROOT / it["path"]
        assert fp.exists(), f"Missing manifest file: {it['path']}"
        assert fp.stat().st_size == it["bytes"], f"Size mismatch: {it['path']}"
        assert _sha256(fp) == it["sha256"], f"SHA-256 mismatch: {it['path']}"

    # Cross-check live Phase 29 prioritization CSV
    prio = pd.read_csv(ROOT / "reports/phase29/phase29_candidate_prioritization.csv")
    watch = pd.read_csv(ROOT / "reports/phase29/phase29_adverse_and_unresolved_watchlist.csv")
    assert (prio["confidence_tier"] == "HIGH").sum() == 0
    assert (watch["confidence_tier"] == "HIGH").sum() == 0
    assert (prio["cellgemma_weight"].astype(float) == 0.0).all()
    assert (prio["post_treatment_surface_protein_status"] == "NOT_EXPERIMENTALLY_MEASURED").all()
    p_cd22 = prio[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::CD22"].iloc[0]
    p_ms4a1 = prio[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::MS4A1"].iloc[0]
    d_cd33 = prio[prio["hypothesis_id"] == "DIRECT::DEXAMETHASONE::CD33"].iloc[0]
    assert p_cd22["confidence_tier"] == "MODERATE" and float(p_cd22["conservative_score_0_to_0_70"]) == 0.355
    assert p_ms4a1["confidence_tier"] == "MODERATE" and float(p_ms4a1["conservative_score_0_to_0_70"]) == 0.355
    assert d_cd33["confidence_tier"] == "LOW" and float(d_cd33["conservative_score_0_to_0_70"]) == 0.12


def test_phase30_internal_markdown_links_and_historical_manifests_intact() -> None:
    md_files = [r for r in REQUIRED_DOCS if r.endswith(".md")]
    broken: list[tuple[str, str]] = []
    for rel in md_files:
        doc_path = ROOT / rel
        txt = doc_path.read_text(encoding="utf-8")
        for target in LINK_RE.findall(txt):
            if target.startswith(("http://", "https://", "mailto:", "file://")):
                continue
            resolved = (doc_path.parent / target).resolve()
            if not resolved.exists():
                broken.append((rel, target))
    assert broken == [], f"Broken internal markdown links: {broken}"

    # Verify historical Phase 27-29 manifests untouched
    for rel, key, expected_n in [
        ("reports/phase27/phase27_provenance_manifest.json", "outputs", 36),
        ("reports/phase27/phase27_addendum_manifest.json", "outputs", 10),
        ("reports/phase28/phase28_provenance_report.json", "generated_artifacts", 13),
        ("reports/phase29/phase29_provenance_report.json", "generated_artifacts", 19),
    ]:
        items = json.loads((ROOT / rel).read_text(encoding="utf-8"))[key]
        assert len(items) == expected_n
        for it in items:
            fp = ROOT / it["path"]
            assert fp.exists() and fp.stat().st_size == it["bytes"] and _sha256(fp) == it["sha256"], f"Altered historical artifact: {it['path']}"
