"""Tests for Phase 36 experimental validation handoff and Phase 35 supplemental dashboard tab."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

from src.visualization.phase29_views import (
    EXPECTED_PHASE29_COUNTS,
    PHASE35_SUPPLEMENTAL_GENES,
    PHASE35_SUPPLEMENTAL_LABELS,
    compute_phase29_summary,
    filter_supplemental_by_genes,
    load_phase29_bundle,
    load_phase35_supplemental_bundle,
)

ROOT = Path(__file__).resolve().parents[2]
P36_DIR = ROOT / "reports" / "phase36"

REQUIRED_P36_FILES: tuple[str, ...] = (
    "phase36_executive_summary.md",
    "phase36_experimental_validation_protocol.md",
    "phase36_assay_design_and_controls.md",
    "phase36_statistical_analysis_plan.md",
    "phase36_success_failure_criteria.md",
    "phase36_wetlab_handoff.md",
    "phase36_supplemental_dashboard_validation.md",
    "phase36_reproducibility_and_limitations.md",
    "phase36_validation_report.md",
    "phase36_manifest.json",
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def test_load_phase35_supplemental_bundle_and_gene_filter() -> None:
    supp = load_phase35_supplemental_bundle()
    assert supp.is_complete, f"missing={supp.missing_files}, errors={supp.errors}"
    assert supp.phase29_score_impact == "NONE_READ_ONLY_SEPARATE_SUPPLEMENTAL"
    assert supp.status_labels == PHASE35_SUPPLEMENTAL_LABELS

    assert supp.safety_summary is not None and len(supp.safety_summary) == 3
    assert supp.gtex_v8 is not None and len(supp.gtex_v8) == 162
    assert supp.hpa_evidence is not None and len(supp.hpa_evidence) == 10
    assert supp.depmap_cn is not None and len(supp.depmap_cn) == 3
    assert supp.gse302493_abseq is not None and len(supp.gse302493_abseq) == 14
    assert supp.gse302493_summary.get("is_post_treatment_restoration_assay") is False
    assert supp.gse302493_summary.get("post_treatment_surface_protein_status") == "NOT_EXPERIMENTALLY_MEASURED"

    # Gene filter preserves row counts and avoids dropping missing indicators
    assert list(PHASE35_SUPPLEMENTAL_GENES) == ["CD33", "CD38", "GPNMB"]
    gpnmb_gtex = filter_supplemental_by_genes(supp.gtex_v8, ["GPNMB"])
    assert len(gpnmb_gtex) == 54
    gpnmb_sum = filter_supplemental_by_genes(supp.safety_summary, ["GPNMB"])
    assert gpnmb_sum.iloc[0]["hpa_ihc_reliability"] == "MISSING_NOT_REPORTED"
    assert filter_supplemental_by_genes(supp.depmap_cn, []).empty

    # DepMap CN explicitly never combined with normal-tissue expression
    assert (supp.depmap_cn["combined_with_normal_tissue_expression"].astype(str).str.lower() == "false").all()
    assert (supp.safety_summary["clinical_toxicity_proven"].astype(str).str.lower() == "false").all()


def test_phase35_supplemental_missing_files_graceful(tmp_path: Path) -> None:
    supp = load_phase35_supplemental_bundle(reports_dir=tmp_path)
    assert not supp.is_any_ready
    assert not supp.is_complete
    assert len(supp.missing_files) == 6
    assert supp.errors == []


def test_streamlit_apptest_renders_phase35_supplemental_tab_and_labels() -> None:
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(ROOT / "dashboard/pages/phase29_drug_prioritization_page.py"), default_timeout=30)
    at.run()
    assert not at.exception, f"AppTest raised exception(s): {at.exception}"

    # Verify all 5 top-level tabs exist and the Phase 35 supplemental tab is present
    tab_labels = [t.label for t in at.tabs]
    assert any("Phase 35 Supplemental Safety & Baseline Context" in lbl for lbl in tab_labels)
    assert any("GTEx v8 RNA (TPM)" in lbl for lbl in tab_labels)
    assert any("Human Protein Atlas (nTPM & IHC)" in lbl for lbl in tab_labels)
    assert any("DepMap 24Q4 Copy Number" in lbl for lbl in tab_labels)
    assert any("GSE302493 Baseline AbSeq & RNA" in lbl for lbl in tab_labels)

    # Collect rendered markdown/error/warning/info text for required labels & missing indicators
    all_text = "\n".join(
        [el.value for el in at.markdown]
        + [el.value for el in at.error]
        + [el.value for el in at.warning]
        + [el.value for el in at.info]
        + [el.value for el in at.caption]
    )
    for token in (
        "BASELINE ONLY",
        "NOT POST-TREATMENT",
        "NOT CLINICALLY VALIDATED",
        "never fed into Phase 29 scores",
        "gtex_v8 / GENCODE v26 / GRCh38.p12",
        "MISSING_NOT_REPORTED",
        "combined_with_normal_tissue_expression = False",
        "is_post_treatment_restoration_assay = False",
        "NOT_EXPERIMENTALLY_MEASURED",
        "MS4A1",
        "GPNMB",
    ):
        assert token in all_text, f"Missing supplemental UI token: {token}"

    # Verify gene filter interaction works cleanly without breaking Phase 29 KPI metrics
    supp_ms = next(ms for ms in at.multiselect if ms.key == "p36_supp_genes")
    supp_ms.set_value(["CD33"])
    at.run()
    assert not at.exception
    metric_vals = [m.value for m in at.metric]
    assert "296" in metric_vals and "268" in metric_vals and "224" in metric_vals and "70" in metric_vals


def test_phase36_deliverables_exist_and_no_fabricated_completion_claims() -> None:
    for fname in REQUIRED_P36_FILES:
        fp = P36_DIR / fname
        assert fp.exists(), f"Missing Phase 36 deliverable: {fname}"
        assert fp.stat().st_size > 200, f"Deliverable unexpectedly small: {fname}"

    # Protocol documents must explicitly mark NOT_YET_PERFORMED / NOT PERFORMED and avoid false completion claims
    forbidden_patterns = (
        r"\bwe experimentally confirmed\b",
        r"\bexperiments have been completed\b",
        r"\bsurface CD22 was restored\b",
        r"\bsurface MS4A1 was restored\b",
        r"\bproven clinical efficacy\b",
    )
    for fname in REQUIRED_P36_FILES:
        if fname.endswith(".md"):
            txt = (P36_DIR / fname).read_text(encoding="utf-8")
            for pat in forbidden_patterns:
                assert re.search(pat, txt, flags=re.IGNORECASE) is None, f"Forbidden claim '{pat}' in {fname}"

    proto_txt = (P36_DIR / "phase36_experimental_validation_protocol.md").read_text(encoding="utf-8")
    for line in ("KOPN-8", "NALM6", "REH", "SEM", "Panobinostat", "CD22", "MS4A1", "CD19", "CD33", "NOT_YET_PERFORMED"):
        assert line in proto_txt, f"Missing protocol anchor: {line}"

    # Zero hardcoded Windows user paths in modified dashboard/loader/test source files
    for rel in (
        "src/visualization/phase29_views.py",
        "dashboard/pages/phase29_drug_prioritization_page.py",
        "tests/phase36/test_phase36_handoff_and_dashboard.py",
    ):
        txt = (ROOT / rel).read_text(encoding="utf-8")
        assert re.search(r"[A-Za-z]:\\Users\\", txt) is None, f"Hardcoded Windows path in {rel}"


def test_phase36_manifest_and_historical_manifests_intact() -> None:
    # Phase 36 manifest covers all 9 other deliverables with exact byte sizes and SHA-256
    m36 = json.loads((P36_DIR / "phase36_manifest.json").read_text(encoding="utf-8"))
    assert m36["phase"] == "phase36"
    assert m36["phase29_scores_modified"] is False
    assert m36["github_release_published"] is False
    assert m36["experiments_performed"] is False
    listed = {it["path"] for it in m36["deliverables"]}
    expected_paths = {f"reports/phase36/{f}" for f in REQUIRED_P36_FILES if f != "phase36_manifest.json"}
    assert expected_paths.issubset(listed)
    for it in m36["deliverables"]:
        fp = ROOT / it["path"]
        assert fp.exists(), f"Missing manifest file: {it['path']}"
        assert fp.stat().st_size == it["bytes"], f"Size mismatch: {it['path']}"
        assert _sha256(fp) == it["sha256"], f"SHA-256 mismatch: {it['path']}"

    # Verify frozen Phase 29 counts and scores
    b29 = load_phase29_bundle()
    s29 = compute_phase29_summary(b29)
    assert s29["matches_expected_invariants"], s29["discrepancies"]
    for k, exp in EXPECTED_PHASE29_COUNTS.items():
        assert s29[k] == exp
    assert s29["max_cellgemma_weight"] == 0.0
    assert b29.prioritization is not None
    prio = b29.prioritization
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::CD22", "conservative_score_0_to_0_70"].iloc[0]) == 0.355
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::MS4A1", "conservative_score_0_to_0_70"].iloc[0]) == 0.355
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::DEXAMETHASONE::CD33", "conservative_score_0_to_0_70"].iloc[0]) == 0.12

    # Verify historical manifests remain 100% untouched
    p29_prov = json.loads((ROOT / "reports/phase29/phase29_provenance_report.json").read_text(encoding="utf-8"))
    for it in p29_prov["generated_artifacts"]:
        fp = ROOT / it["path"]
        assert fp.exists() and fp.stat().st_size == it["bytes"] and _sha256(fp) == it["sha256"]

    p30_man = json.loads((ROOT / "reports/phase30/phase30_submission_manifest.json").read_text(encoding="utf-8"))
    for it in p30_man["entries"]:
        fp = ROOT / it["path"]
        assert fp.exists() and fp.stat().st_size == it["bytes"] and _sha256(fp) == it["sha256"]

    p33_man = json.loads((ROOT / "reports/phase33/phase33_audit_manifest.json").read_text(encoding="utf-8"))
    for it in p33_man["generated_reports"]:
        fp = ROOT / it["path"]
        assert fp.exists() and fp.stat().st_size == it["bytes"] and _sha256(fp) == it["sha256"]

    p34_man = json.loads((ROOT / "reports/phase34/phase34_manifest.json").read_text(encoding="utf-8"))
    for it in p34_man["deliverables"]:
        fp = ROOT / it["path"]
        assert fp.exists() and fp.stat().st_size == it["bytes"] and _sha256(fp) == it["sha256"]

    p35_man = json.loads((ROOT / "reports/phase35/phase35_manifest.json").read_text(encoding="utf-8"))
    for it in p35_man["deliverables"]:
        fp = ROOT / it["path"]
        assert fp.exists() and fp.stat().st_size == it["bytes"] and _sha256(fp) == it["sha256"]
