"""Phase 51 simplified UI tests: 6-section nav, uploads, candidates, doctrine & frozen manifests."""

from __future__ import annotations

import json
import re
from pathlib import Path

from streamlit.testing.v1 import AppTest

from dashboard import components, ui_components
from dashboard.presentation_mode import SCENES
from src.pipeline.phase50.cart_and_ingestion import validate_phase50_lab_upload
from src.visualization import phase51_charts

REPO_ROOT = Path(__file__).resolve().parents[2]

PHASE51_CODE_FILES: tuple[str, ...] = (
    "app.py",
    "dashboard/components.py",
    "dashboard/theme.py",
    "dashboard/ui_components.py",
    "dashboard/home.py",
    "dashboard/presentation_mode.py",
    "dashboard/pages/antigen_analysis_page.py",
    "dashboard/pages/drug_discovery_hub_page.py",
    "dashboard/pages/safety_evidence_page.py",
    "dashboard/pages/experiments_page.py",
    "dashboard/pages/reports_page.py",
    "dashboard/pages/phase51_candidate_showcase_page.py",
    "dashboard/pages/phase51_flow_lab_page.py",
    "src/visualization/phase51_charts.py",
)

EMOJI_RE = re.compile(
    "["
    "\U0001F300-\U0001FAFF"
    "\U00002600-\U000027BF"
    "\U0001F1E6-\U0001F1FF"
    "]",
    flags=re.UNICODE,
)


def test_zero_emoji_and_no_external_cdn_in_phase51_files() -> None:
    for rel in PHASE51_CODE_FILES:
        txt = (REPO_ROOT / rel).read_text(encoding="utf-8")
        assert not EMOJI_RE.search(txt), f"Emoji character found in {rel}"
        assert "fonts.googleapis.com" not in txt, f"External Google Fonts CDN in {rel}"
        assert "cdn.jsdelivr.net" not in txt, f"External CDN URL in {rel}"
        assert "unpkg.com" not in txt, f"External CDN URL in {rel}"
        assert "C:\\Users\\" not in txt, f"Hardcoded local Windows path in {rel}"


def test_no_single_sided_colored_accent_borders_on_cards_in_theme() -> None:
    css = (REPO_ROOT / "dashboard" / "theme.py").read_text(encoding="utf-8")
    css_no_spinner = re.sub(r"\.cg-loader-ring\s*\{[^}]*\}", "", css)
    for match in re.finditer(r"border-(?:left|right|top|bottom|inline|block)[^;]*;", css_no_spinner):
        decl = match.group(0)
        assert "var(--border-hairline)" in decl, f"Non-hairline single-sided border found: {decl}"


def test_six_main_navigation_sections_only() -> None:
    app_txt = (REPO_ROOT / "app.py").read_text(encoding="utf-8")
    entries = re.findall(r'st\.Page\("([^"]+)",\s*title="([^"]+)"', app_txt)
    assert len(entries) == 6, f"Expected exactly 6 top-level nav sections, got {len(entries)}: {entries}"
    titles = [t for _, t in entries]
    assert titles == [
        "Overview",
        "Antigen Analysis",
        "Drug Discovery",
        "Safety & Evidence",
        "Experiments",
        "Reports",
    ]
    for p, _ in entries:
        assert (REPO_ROOT / p).exists(), f"Missing navigation target: {p}"


def test_all_13_ui_components_exist_and_escape_html() -> None:
    required = (
        "animated_metric_card",
        "glass_panel",
        "research_status_badge",
        "candidate_card",
        "evidence_strength_indicator_html",
        "workflow_timeline",
        "scientific_chart_container",
        "animated_section_header",
        "empty_state_panel",
        "loading_indicator",
        "interactive_data_table",
        "research_module_header",
        "scientific_disclaimer",
    )
    for fn in required:
        assert callable(getattr(ui_components, fn)), f"Missing UI component: {fn}"

    badge = ui_components.research_status_badge("<script>bad</script>", "cyan")
    assert "<script>" not in badge and "&lt;script&gt;" in badge
    ev = ui_components.evidence_strength_indicator_html("L1")
    assert ev.count("cg-ev-seg ") == 8
    assert ev.count("active-rna") == 2


def test_live_platform_stats_and_five_candidates_match_phase50() -> None:
    stats = phase51_charts.load_platform_live_stats()
    assert stats["cellgemma_weight"] == 0.0
    assert stats["drug_antigen_hypotheses"] == 296
    assert stats["unique_drug_candidates"] > 0
    assert stats["datasets_inventoried"] > 0
    assert stats["genes_profiled_max"] >= 26000
    assert stats["antigen_targets_monitored"] == 10
    assert stats["experimental_status"] == "AWAITING_REAL_EXPERIMENTAL_DATA"
    assert stats["verified_artifact_hashes"] == 355

    cdf = components.load_priority_candidates_df()
    assert len(cdf) == 5
    tbl = components.format_candidate_summary_table(cdf)
    assert list(tbl.columns) == ["Drug", "Target antigen", "Evidence level", "Decision", "Main reason"]
    assert tbl["Decision"].value_counts().to_dict() == {"GO": 2, "HOLD": 2, "NO-GO": 1}


def test_all_9_offline_altair_charts_build_cleanly() -> None:
    builders = (
        phase51_charts.chart_rna_vs_abseq_gse302493,
        phase51_charts.chart_gse153697_escape,
        phase51_charts.chart_collateral_tradeoff_interactive,
        phase51_charts.chart_gse73578_patient_ms4a1,
        phase51_charts.chart_cellgemma_benchmark,
        phase51_charts.chart_p29_vs_v2_scores,
        phase51_charts.chart_safety_atlas_10antigens,
        phase51_charts.chart_probeset_forest_gse78234,
        phase51_charts.chart_l0_l7_priority_bar,
    )
    for fn in builders:
        ch = fn()
        assert ch is not None, f"{fn.__name__} returned None"
        spec = ch.to_dict()
        spec_no_schema = {k: v for k, v in spec.items() if k != "$schema"}
        raw = json.dumps(spec_no_schema)
        assert "http://" not in raw and "https://" not in raw, f"External URL in {fn.__name__}"
        assert "datasets" in spec and len(spec["datasets"]) > 0, f"Empty dataset in {fn.__name__}"


def test_invalid_file_upload_rejection_rules() -> None:
    r_exe = validate_phase50_lab_upload(b"print(1)", "bad.py", "flow")
    assert not r_exe["valid"] and r_exe["qc_status"] == "REJECTED"

    r_trav = validate_phase50_lab_upload(b"a,b\n1,2\n", "../escape.csv", "flow")
    assert not r_trav["valid"] and r_trav["qc_status"] == "REJECTED"

    r_syn = validate_phase50_lab_upload(b"a,b\n1,2\n", "SYNTHETIC_mock.csv", "flow", provenance_class="REAL_EXPERIMENTAL_DATA")
    assert not r_syn["valid"] and "SYNTHETIC" in str(r_syn["reason"]).upper()

    r_fcs = validate_phase50_lab_upload(b"NOT_AN_FCS_FILE", "sample.fcs", "flow")
    assert not r_fcs["valid"] and r_fcs["qc_status"] == "REJECTED"


def test_apptest_all_six_sections_render_cleanly() -> None:
    section_paths = (
        "app.py",
        "dashboard/pages/antigen_analysis_page.py",
        "dashboard/pages/drug_discovery_hub_page.py",
        "dashboard/pages/safety_evidence_page.py",
        "dashboard/pages/experiments_page.py",
        "dashboard/pages/reports_page.py",
    )
    for rel in section_paths:
        at = AppTest.from_file(str(REPO_ROOT / rel), default_timeout=30)
        at.run()
        assert not at.exception, f"{rel} raised: {at.exception}"

    # Verify Drug Discovery decision filter works (GO -> 2 rows).
    at_dd = AppTest.from_file(str(REPO_ROOT / "dashboard/pages/drug_discovery_hub_page.py"), default_timeout=30)
    at_dd.run()
    at_dd.selectbox[0].set_value("GO").run()
    assert not at_dd.exception
    assert "Showing 2 of 5" in " ".join(c.value for c in at_dd.caption)


def test_apptest_presentation_mode_all_6_scenes() -> None:
    assert len(SCENES) == 6
    for scene_idx in range(len(SCENES)):
        at = AppTest.from_file(str(REPO_ROOT / "app.py"), default_timeout=30)
        at.session_state["cg_presentation_mode"] = True
        at.session_state["cg_pres_scene"] = scene_idx
        at.run()
        assert not at.exception, f"Presentation scene {scene_idx} raised: {at.exception}"
        md = " ".join(m.value for m in at.markdown)
        assert f"{scene_idx + 1} / 6" in md


def test_apptest_legacy_p29_and_p46_to_p50_pages_intact() -> None:
    at_p29 = AppTest.from_file(str(REPO_ROOT / "dashboard" / "pages" / "phase29_drug_prioritization_page.py"), default_timeout=30)
    at_p29.run()
    assert not at_p29.exception

    at_u = AppTest.from_file(str(REPO_ROOT / "dashboard" / "pages" / "phase46_47_corrected_discovery_page.py"), default_timeout=30)
    at_u.run()
    assert not at_u.exception
    assert len(at_u.tabs) == 10

    for label, exp_tabs in (
        ("Phase 48 Extended Validation (6 Tabs)", 6),
        ("Phase 49 Patient, Escape & Evidence (10 Tabs)", 10),
        ("Phase 50 Experimental, Flow & CAR-T (10 Tabs)", 10),
    ):
        at_u.radio[0].set_value(label).run()
        assert not at_u.exception, f"{label} raised: {at_u.exception}"
        assert len(at_u.tabs) == exp_tabs


def test_frozen_historical_manifests_untouched() -> None:
    from src.pipeline.phase46_47.qc_controls import _extract_hash_entries
    from src.pipeline.phase49.dataset_discovery import sha256_file

    targets = sorted(
        mf for mf in (REPO_ROOT / "reports").glob("phase*/*manifest*.json")
        if mf.parent.name != "phase51"
        and (
            mf.parent.name == "phase46_47"
            or (mf.parent.name.replace("phase", "").isdigit() and int(mf.parent.name.replace("phase", "")) >= 27)
        )
    )
    for extra in (
        REPO_ROOT / "reports" / "phase28" / "phase28_provenance_report.json",
        REPO_ROOT / "reports" / "phase29" / "phase29_provenance_report.json",
    ):
        if extra.exists() and extra not in targets:
            targets.append(extra)
    assert len(targets) >= 22
    ok = bad = missing = 0
    for mp in targets:
        ents: list[tuple[str, str]] = []
        _extract_hash_entries(json.loads(mp.read_text(encoding="utf-8")), ents)
        for rel, exp in dict.fromkeys(ents):
            fp = REPO_ROOT / rel
            if not fp.exists() and (mp.parent / rel).exists():
                fp = mp.parent / rel
            if not fp.exists():
                missing += 1
            elif sha256_file(fp) == exp:
                ok += 1
            else:
                bad += 1
    assert bad == 0 and missing == 0, f"Frozen manifest integrity failure: ok={ok} bad={bad} missing={missing}"
    assert ok >= 355
