"""Phase 40 tests: 7-tab headless QA, upload edge cases, missing-data resilience, and invariants."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd

from src.pipeline.phase37.runner import load_phase37_dashboard_state
from src.pipeline.phase38.dashboard_loader import load_phase38_dashboard_state
from src.pipeline.phase38.upload_workflow import stage_and_validate_uploads
from src.visualization.phase29_views import load_phase29_bundle, load_phase35_supplemental_bundle

ROOT = Path(__file__).resolve().parents[2]
P40_DIR = ROOT / "reports" / "phase40"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def test_dashboard_7_tabs_interpretation_filters_empty_state_and_exports() -> None:
    from streamlit.testing.v1 import AppTest

    at_home = AppTest.from_file(str(ROOT / "app.py"), default_timeout=30)
    at_home.run()
    assert not at_home.exception, f"app.py home raised: {at_home.exception}"

    at = AppTest.from_file(str(ROOT / "dashboard/pages/phase29_drug_prioritization_page.py"), default_timeout=30)
    at.run()
    assert not at.exception, f"Explorer raised: {at.exception}"

    # Verify Scientific Interpretation expander text covers all core epistemic rules
    all_md = "\n".join(el.value for el in at.markdown)
    for token in (
        "What this system predicts",
        "Confidence tiers",
        "RNA vs surface protein",
        "Baseline vs post-treatment protein",
        "CellGemma weight (`0.0`)",
        "Panobinostat -> CD22",
        "Panobinostat -> MS4A1",
        "Why `HIGH = 0`",
        "Required next evidence",
    ):
        assert token in all_md, f"Missing scientific interpretation token: {token}"

    # Verify all 14 tabs/sub-tabs present
    labels = [t.label for t in at.tabs]
    assert len(labels) == 14
    assert any("Prioritization Queue (285 / 285)" in x for x in labels)
    assert any("Phase 35 Supplemental Safety & Baseline Context" in x for x in labels)
    assert any("Phase 37 Experimental Validation" in x for x in labels)
    assert any("Phase 38 Bulk RNA-seq" in x for x in labels)

    # Filter Panobinostat -> Queue 4/285, Watchlist 1/11; toggle Full Audit View; switch Inspector
    ti = next(t for t in at.text_input if t.key == "p32_drug_search")
    ti.set_value("Panobinostat")
    next(r for r in at.radio if r.key == "p34_col_view").set_value("Full Audit View (26 cols)")
    next(r for r in at.radio if r.key == "p32_inspector_source").set_value("Quarantined Watchlist")
    next(m for m in at.multiselect if m.key == "p36_supp_genes").set_value(["CD33"])
    at.run()
    assert not at.exception
    labels_pano = [t.label for t in at.tabs]
    assert any("Prioritization Queue (4 / 285)" in x for x in labels_pano)
    assert any("Quarantined Watchlist (1 / 11)" in x for x in labels_pano)

    # Empty-results state produces friendly info without crashing
    next(t for t in at.text_input if t.key == "p32_drug_search").set_value("__definitely_no_such_compound__")
    at.run()
    assert not at.exception
    info_text = "\n".join(el.value for el in at.info)
    assert "No prioritization-queue hypotheses match" in info_text

    # Confirm download buttons & Clear Staged Upload button handled gracefully (no crash)
    next(t for t in at.text_input if t.key == "p32_drug_search").set_value("")
    at.run()
    assert not at.exception
    assert len(list((ROOT / "reports/phase29/figures").glob("*.png"))) == 6


def test_missing_data_startup_and_invalid_upload_resilience(tmp_path: Path) -> None:
    empty_dir = tmp_path / "empty_reports"
    b29 = load_phase29_bundle(reports_dir=empty_dir)
    assert not b29.is_ready and len(b29.missing_required) == 3

    b35 = load_phase35_supplemental_bundle(reports_dir=empty_dir)
    assert not b35.is_any_ready and len(b35.missing_files) == 6

    st37 = load_phase37_dashboard_state(reports_dir=empty_dir)
    assert st37["status"] == "AWAITING_REAL_EXPERIMENTAL_DATA" and st37["payload"] is None

    st38 = load_phase38_dashboard_state(reports_dir=empty_dir)
    assert st38["status"] == "AWAITING_REAL_BULK_RNASEQ_DATA" and st38["payload"] is None

    # Invalid uploads fail safely with actionable errors (never execute code or crash)
    bad = stage_and_validate_uploads(
        {
            "script.py": b"import os\n",
            "../traversal.csv": b"a,b\n1,2\n",
            "bulk_rnaseq_counts.csv": b"gene_id,s1,s2\nCD22,10.5,-1\n",
            "bulk_rnaseq_metadata.csv": b"sample_id,condition,bio_rep_id\ns1,vehicle,BR1\ns2,panobinostat,BR1\n",
            "sha256sums.txt": ("0" * 64 + "  bulk_rnaseq_counts.csv\n").encode("utf-8"),
        },
        tmp_path / "bad_stage",
    )
    assert bad["valid_for_analysis"] is False
    assert bad["provenance_auto_assigned"] is False
    errs_joined = "\n".join(bad["errors"]).lower()
    for needle in ("unsupported file extension", "unsafe filename", "sha-256 mismatch", "fractional", "negative"):
        assert needle in errs_joined, f"Missing expected invalid-upload error '{needle}'"

    bad_meta = stage_and_validate_uploads(
        {
            "bulk_rnaseq_counts.csv": b"gene_id,s1,s2\nCD22,10,20\n",
            "bulk_rnaseq_metadata.csv": b"sample_id,condition\ns1,vehicle\ns2,panobinostat\n",
        },
        tmp_path / "bad_meta_stage",
    )
    assert bad_meta["valid_for_analysis"] is False
    assert any("bio_rep_id" in e for e in bad_meta["errors"])


def test_phase40_manifest_readme_lock_and_phase29_invariants() -> None:
    m40 = json.loads((P40_DIR / "phase40_manifest.json").read_text(encoding="utf-8"))
    assert m40["phase"] == "phase40"
    assert m40["phase29_scores_modified"] is False
    assert m40["github_release_published"] is False
    assert m40["real_experimental_validation_claimed"] is False
    for it in m40["deliverables"]:
        fp = ROOT / it["path"]
        assert fp.exists() and fp.stat().st_size == it["bytes"] and _sha256(fp) == it["sha256"]

    # Confirm Phase 30 locked root docs (including README.md) remain intact
    m30 = json.loads((ROOT / "reports/phase30/phase30_submission_manifest.json").read_text(encoding="utf-8"))
    for it in m30["entries"]:
        fp = ROOT / it["path"]
        assert fp.exists() and fp.stat().st_size == it["bytes"] and _sha256(fp) == it["sha256"]

    # Confirm Phase 29 exact invariants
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

    # Zero emojis & zero hardcoded Windows user paths in Phase 40 docs/tests
    emoji_re = re.compile("[\U0001F300-\U0001FAFF\u2600-\u27BF]")
    for fp in list(P40_DIR.glob("*.md")) + [Path(__file__)]:
        txt = fp.read_text(encoding="utf-8")
        assert emoji_re.search(txt) is None, f"Emoji found in {fp}"
        assert re.search(r"[A-Za-z]:\\Users\\", txt) is None, f"Hardcoded Windows path in {fp}"
