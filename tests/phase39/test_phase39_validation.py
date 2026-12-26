"""Phase 39 verification tests (read-only public validation, manifests, and Phase 29 invariants)."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd

from src.pipeline.phase39 import EXPLORATORY_MODE_LABEL, GSE214319_CELL_LINES

ROOT = Path(__file__).resolve().parents[2]
P39_DIR = ROOT / "reports" / "phase39"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def test_gse214319_exploratory_summary_and_phase27_concordance() -> None:
    summary = json.loads((P39_DIR / "gse214319_exploratory_summary.json").read_text(encoding="utf-8"))
    assert summary["validation_mode"] == EXPLORATORY_MODE_LABEL
    assert summary["dataset_id"] == "GSE214319"
    assert summary["is_prospective_panobinostat_validation"] is False
    assert summary["standard_phase38_min_bio_reps_relaxed"] is False
    assert summary["source_files_immutable_verified"] is True
    assert summary["phase29_scores_modified"] is False

    # Standard n>=3 Phase 38 validator must have explicitly rejected all 3 GSE214319 lines
    for line in GSE214319_CELL_LINES:
        assert line in summary["standard_phase38_n3_rejections"]
        assert any("insufficient biological replicates" in e.lower() for e in summary["standard_phase38_n3_rejections"][line])

    cmp_df = pd.read_csv(P39_DIR / "gse214319_phase38_vs_phase27_comparison.csv")
    assert len(cmp_df) == 15
    assert bool(cmp_df["label_exact_match"].all())
    assert float(cmp_df["abs_diff_log2fc"].dropna().max()) == 0.0
    assert float(cmp_df["abs_diff_padj"].dropna().max()) == 0.0
    assert (cmp_df["is_prospective_panobinostat_validation"] == False).all()
    assert (cmp_df["surface_protein_status"] == "NOT_MEASURED_BY_RNASEQ").all()

    # Confirm exploratory GSE214319 was NOT placed into prospective runtime_real_run directory
    assert not (ROOT / "reports" / "phase38" / "runtime_real_run" / "phase38_deseq2_results.json").exists()


def test_phase39_deliverables_manifest_and_all_historical_manifests() -> None:
    m39 = json.loads((P39_DIR / "phase39_manifest.json").read_text(encoding="utf-8"))
    assert m39["phase"] == "phase39"
    assert m39["phase29_scores_modified"] is False
    assert m39["github_release_published"] is False
    assert m39["is_prospective_panobinostat_validation"] is False
    for it in m39["deliverables"]:
        fp = ROOT / it["path"]
        assert fp.exists() and fp.stat().st_size == it["bytes"] and _sha256(fp) == it["sha256"]

    # Verify all 11 historical manifests remain 100% intact
    historical = [
        ("reports/phase27/phase27_provenance_manifest.json", "outputs"),
        ("reports/phase27/phase27_addendum_manifest.json", "outputs"),
        ("reports/phase28/phase28_provenance_report.json", "generated_artifacts"),
        ("reports/phase29/phase29_provenance_report.json", "generated_artifacts"),
        ("reports/phase30/phase30_submission_manifest.json", "entries"),
        ("reports/phase33/phase33_audit_manifest.json", "generated_reports"),
        ("reports/phase34/phase34_manifest.json", "deliverables"),
        ("reports/phase35/phase35_manifest.json", "deliverables"),
        ("reports/phase36/phase36_manifest.json", "deliverables"),
        ("reports/phase37/phase37_manifest.json", "deliverables"),
        ("reports/phase38/phase38_manifest.json", "deliverables"),
    ]
    for mp, key in historical:
        d = json.loads((ROOT / mp).read_text(encoding="utf-8"))
        items = d[key]
        if isinstance(items, dict):
            items = [{"path": k, **v} if isinstance(v, dict) else {"path": k, "sha256": v} for k, v in items.items()]
        for it in items:
            rel = it.get("path") or it.get("file") or ""
            fp = ROOT / rel
            assert fp.exists(), f"Missing {rel} from {mp}"
            if "bytes" in it:
                assert fp.stat().st_size == it["bytes"], f"Size mismatch {rel}"
            if "sha256" in it:
                assert _sha256(fp) == it["sha256"], f"SHA mismatch {rel}"


def test_phase29_invariants_and_no_windows_paths_in_phase39() -> None:
    prio = pd.read_csv(ROOT / "reports/phase29/phase29_candidate_prioritization.csv")
    wl = pd.read_csv(ROOT / "reports/phase29/phase29_adverse_and_unresolved_watchlist.csv")
    hyp = pd.read_csv(ROOT / "reports/phase29/phase29_drug_target_antigen_hypotheses.csv")
    assert len(hyp) == 296 and len(prio) == 285 and len(wl) == 11
    comb = pd.concat([prio, wl], ignore_index=True)
    assert int((comb["confidence_tier"] == "HIGH").sum()) == 0
    assert int((comb["confidence_tier"] == "MODERATE").sum()) == 2
    assert int((comb["confidence_tier"] == "LOW").sum()) == 224
    assert int((comb["confidence_tier"] == "INSUFFICIENT_EVIDENCE").sum()) == 70
    assert (comb["cellgemma_weight"].astype(float) == 0.0).all()
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::CD22", "conservative_score_0_to_0_70"].iloc[0]) == 0.355
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::MS4A1", "conservative_score_0_to_0_70"].iloc[0]) == 0.355
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::DEXAMETHASONE::CD33", "conservative_score_0_to_0_70"].iloc[0]) == 0.12

    for fp in sorted((ROOT / "src" / "pipeline" / "phase39").glob("*.py")):
        assert re.search(r"[A-Za-z]:\\Users\\", fp.read_text(encoding="utf-8")) is None
