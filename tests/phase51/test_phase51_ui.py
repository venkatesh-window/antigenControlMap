"""Phase 51 tests: design-doctrine compliance, offline Altair charts, AppTest smoke & frozen manifests."""

from __future__ import annotations

import json
import re
from pathlib import Path

from streamlit.testing.v1 import AppTest

from dashboard import ui_components
from dashboard.presentation_mode import SCENES
from src.visualization import phase51_charts

REPO_ROOT = Path(__file__).resolve().parents[2]

PHASE51_CODE_FILES: tuple[str, ...] = (
    "app.py",
    "dashboard/components.py",
    "dashboard/theme.py",
    "dashboard/ui_components.py",
    "dashboard/home.py",
    "dashboard/presentation_mode.py",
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
    # Exclude the circular spinner ring (.cg-loader-ring) from card/alert accent-border check.
    css_no_spinner = re.sub(r"\.cg-loader-ring\s*\{[^}]*\}", "", css)
    # Only structural hairline dividers on stHeader (border-bottom) and stSidebar (border-right) are permitted.
    for match in re.finditer(r"border-(?:left|right|top|bottom|inline|block)[^;]*;", css_no_spinner):
        decl = match.group(0)
        assert "var(--border-hairline)" in decl, f"Non-hairline single-sided border found: {decl}"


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


def test_live_platform_stats_match_authoritative_outputs() -> None:
    stats = phase51_charts.load_platform_live_stats()
    assert stats["cellgemma_weight"] == 0.0
    assert stats["drug_antigen_hypotheses"] == 296
    assert stats["unique_drug_candidates"] > 0
    assert stats["datasets_inventoried"] > 0
    assert stats["genes_profiled_max"] >= 26000
    assert stats["antigen_targets_monitored"] == 10
    assert stats["experimental_status"] == "AWAITING_REAL_EXPERIMENTAL_DATA"
    assert stats["verified_artifact_hashes"] == 355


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
        # Strip JSON schema URI identifier (metadata only, not fetched offline by Vega-Lite).
        spec_no_schema = {k: v for k, v in spec.items() if k != "$schema"}
        raw = json.dumps(spec_no_schema)
        assert "http://" not in raw and "https://" not in raw, f"External URL in {fn.__name__}: {re.findall(r'https?://[^\" ]+', raw)}"
        assert "datasets" in spec and len(spec["datasets"]) > 0, f"Empty dataset in {fn.__name__}"


def test_all_app_navigation_pages_exist_and_are_unique() -> None:
    app_txt = (REPO_ROOT / "app.py").read_text(encoding="utf-8")
    paths = re.findall(r'st\.Page\("([^"]+)"', app_txt)
    assert len(paths) == 66, f"Expected 66 unique pages (64 legacy + 2 Phase 51), got {len(paths)}"
    assert len(set(paths)) == len(paths), "Duplicate page paths in app.py"
    for p in paths:
        assert (REPO_ROOT / p).exists(), f"Missing navigation target: {p}"


def test_apptest_app_home_and_phase51_pages_render_cleanly() -> None:
    at_app = AppTest.from_file(str(REPO_ROOT / "app.py"), default_timeout=30)
    at_app.run()
    assert not at_app.exception, f"app.py raised: {at_app.exception}"

    at_show = AppTest.from_file(str(REPO_ROOT / "dashboard" / "pages" / "phase51_candidate_showcase_page.py"), default_timeout=30)
    at_show.run()
    assert not at_show.exception, f"candidate showcase raised: {at_show.exception}"
    assert len(at_show.tabs) == 4

    at_flow = AppTest.from_file(str(REPO_ROOT / "dashboard" / "pages" / "phase51_flow_lab_page.py"), default_timeout=30)
    at_flow.run()
    assert not at_flow.exception, f"flow lab raised: {at_flow.exception}"
    assert len(at_flow.tabs) == 6
    rendered = " ".join(m.value for m in at_flow.markdown)
    assert "AWAITING_REAL_EXPERIMENTAL_DATA" in rendered


def test_apptest_presentation_mode_scenes_and_exit() -> None:
    assert len(SCENES) == 11
    for scene_idx in (0, 5, 10):
        at = AppTest.from_file(str(REPO_ROOT / "app.py"), default_timeout=30)
        at.session_state["cg_presentation_mode"] = True
        at.session_state["cg_pres_scene"] = scene_idx
        at.run()
        assert not at.exception, f"Presentation scene {scene_idx} raised: {at.exception}"
        md = " ".join(m.value for m in at.markdown)
        assert f"SCENE {scene_idx + 1:02d} / 11" in md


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
        if mf.parent.name == "phase46_47"
        or (mf.parent.name.replace("phase", "").isdigit() and int(mf.parent.name.replace("phase", "")) >= 27)
    )
    for extra in (
        REPO_ROOT / "reports" / "phase28" / "phase28_provenance_report.json",
        REPO_ROOT / "reports" / "phase29" / "phase29_provenance_report.json",
    ):
        if extra.exists() and extra not in targets:
            targets.append(extra)
    assert len(targets) >= 22, f"Expected >=22 frozen manifests (P27-P50), got {len(targets)}"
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
    assert ok >= 355, f"Expected >=355 verified artifact hashes, got {ok}"
