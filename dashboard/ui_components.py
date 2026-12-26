"""Reusable minimal UI components for the simplified Phase 51 platform.

Zero emoji, full hairline borders, HTML-escaped values, restrained typography,
and zero fabricated metrics. Preserves all 13 public component names.
"""

from __future__ import annotations

import html
from typing import Any

import pandas as pd
import streamlit as st

_BADGE_TONE_MAP: dict[str, str] = {
    "cyan": "cg-badge-cyan",
    "violet": "cg-badge-violet",
    "emerald": "cg-badge-emerald",
    "amber": "cg-badge-amber",
    "coral": "cg-badge-coral",
    "muted": "",
}


def research_status_badge(label: str, tone: str = "muted") -> str:
    """Return HTML status label (Component: ResearchStatusBadge)."""
    cls = _BADGE_TONE_MAP.get(tone, "")
    return f'<span class="cg-badge {cls}">{html.escape(label)}</span>'


def render_cinematic_hero(
    *,
    eyebrow: str,
    title: str,
    subtitle: str,
    badges: list[tuple[str, str]] | None = None,
) -> None:
    """Render a calm, restrained title header (kept backward-compatible)."""
    pills = " ".join(research_status_badge(txt, tone) for txt, tone in (badges or []))
    st.markdown(
        f"""
        <div class="cg-page-hdr">
          <div style="font-family:var(--font-mono);font-size:0.71rem;letter-spacing:0.06em;color:var(--accent-cyan);text-transform:uppercase;margin-bottom:0.35rem;">{html.escape(eyebrow)}</div>
          <h1 class="cg-page-title">{html.escape(title)}</h1>
          <p class="cg-page-sub" style="margin-bottom:0.6rem;">{html.escape(subtitle)}</p>
          <div style="display:flex;flex-wrap:wrap;gap:0.4rem;">{pills}</div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def page_header(title: str, subtitle: str) -> None:
    """Consistent compact 3-question page header: title + one-line purpose."""
    st.markdown(
        f"""
        <div class="cg-page-hdr">
          <h1 class="cg-page-title">{html.escape(title)}</h1>
          <p class="cg-page-sub">{html.escape(subtitle)}</p>
        </div>
        """,
        unsafe_allow_html=True,
    )


def animated_metric_card(
    label: str,
    value: str | int | float,
    subtitle: str,
    *,
    tone: str = "cyan",
    delay_ms: int = 0,
) -> None:
    """Render a clean minimal KPI card (Component: AnimatedMetricCard)."""
    st.markdown(
        f"""
        <div class="cg-kpi cg-kpi-{html.escape(tone)}" style="animation-delay:{int(delay_ms)}ms;">
          <div class="cg-kpi-label">{html.escape(label)}</div>
          <div class="cg-kpi-value">{html.escape(str(value))}</div>
          <div class="cg-kpi-sub">{html.escape(subtitle)}</div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def glass_panel(title: str, body_html: str, *, meta: str = "", badge: tuple[str, str] | None = None) -> None:
    """Render a quiet flat hairline-bordered panel (Component: GlassPanel)."""
    b_html = research_status_badge(badge[0], badge[1]) if badge else ""
    meta_html = f'<div class="cg-card-meta">{b_html}<span>{html.escape(meta)}</span></div>' if (meta or badge) else ""
    st.markdown(
        f"""
        <div class="cg-card">
          <div class="cg-card-title">{html.escape(title)}</div>
          {meta_html}
          <div class="cg-card-body">{body_html}</div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def evidence_strength_indicator_html(level_code: str) -> str:
    """Render L0-L7 segmented horizontal bar HTML (Component: EvidenceStrengthIndicator)."""
    try:
        lvl = max(0, min(7, int(str(level_code).lstrip("Ll")[0])))
    except (ValueError, IndexError):
        lvl = 0
    segs = []
    for i in range(8):
        if i <= lvl:
            cls = "active-rna" if i <= 2 else ("active-pdx" if i == 3 else "active-lab")
        else:
            cls = ""
        segs.append(f'<div class="cg-ev-seg {cls}" title="L{i}"></div>')
    return (
        f'<div class="cg-ev-bar">{"".join(segs)}</div>'
        '<div class="cg-ev-labels"><span>L0</span><span>L1</span><span>L2</span>'
        '<span>L3</span><span>L4</span><span>L5</span><span>L6</span><span>L7</span></div>'
    )


def candidate_card(
    *,
    drug: str,
    antigen: str,
    decision: str,
    level_code: str,
    rna_summary: str,
    model: str,
    caveat: str,
    scope: str = "Prospective Lab Test Only",
) -> None:
    """Render a concise candidate summary card (Component: CandidateCard)."""
    dec_tone = "emerald" if decision == "GO" else ("amber" if decision == "HOLD" else "coral")
    ev_html = evidence_strength_indicator_html(level_code)
    st.markdown(
        f"""
        <div class="cg-card">
          <div style="display:flex;justify-content:space-between;align-items:flex-start;gap:0.6rem;flex-wrap:wrap;margin-bottom:0.3rem;">
            <div>
              <div class="cg-card-title">{html.escape(drug)} &rarr; {html.escape(antigen)}</div>
              <div class="cg-card-meta" style="margin-bottom:0;">{html.escape(model)}</div>
            </div>
            <div>{research_status_badge(decision, dec_tone)} {research_status_badge(level_code, "cyan")}</div>
          </div>
          {ev_html}
          <div class="cg-card-body" style="margin-top:0.5rem;">
            <div><strong>RNA:</strong> {html.escape(rna_summary)}</div>
            <div style="margin-top:0.2rem;color:var(--text-muted);font-size:0.80rem;">{html.escape(scope)} &middot; {html.escape(caveat)}</div>
          </div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def workflow_timeline(stages: list[dict[str, str]]) -> None:
    """Render a clean horizontal progression row (Component: WorkflowTimeline)."""
    cards = []
    for idx, s in enumerate(stages, start=1):
        st_key = s.get("state", "await")
        tone = "emerald" if st_key == "done" else ("amber" if st_key == "partial" else "muted")
        badge = research_status_badge(s.get("badge", st_key.upper()), tone)
        cards.append(
            f"""
            <div class="cg-flow-step {html.escape(st_key)}" style="animation-delay:{idx * 25}ms;">
              <div class="cg-wf-num">STEP {idx}</div>
              <div class="cg-wf-title">{html.escape(s['title'])}</div>
              <div style="margin-bottom:0.28rem;">{badge}</div>
              <div class="cg-wf-note">{html.escape(s['detail'])}</div>
            </div>
            """
        )
    st.markdown(f'<div class="cg-flow-row">{"".join(cards)}</div>', unsafe_allow_html=True)


def animated_section_header(kicker: str, title: str, subtitle: str = "") -> None:
    """Render a calm section heading (Component: AnimatedSectionHeader)."""
    k_html = f'<div style="font-family:var(--font-mono);font-size:0.68rem;letter-spacing:0.06em;color:var(--text-muted);text-transform:uppercase;margin-bottom:0.15rem;">{html.escape(kicker)}</div>' if kicker else ""
    sub_html = f'<p class="cg-sec-sub">{html.escape(subtitle)}</p>' if subtitle else ""
    st.markdown(
        f"""
        <div class="cg-sec-hdr">
          {k_html}
          <h2 class="cg-sec-title">{html.escape(title)}</h2>
          {sub_html}
        </div>
        """,
        unsafe_allow_html=True,
    )


def research_module_header(kicker: str, title: str, subtitle: str, *, badges: list[tuple[str, str]] | None = None) -> None:
    """Render concise top-of-page module header (Component: ResearchModuleHeader)."""
    b_html = "".join(research_status_badge(t, tone) for t, tone in (badges or []))
    b_wrap = f'<div style="display:flex;flex-wrap:wrap;gap:0.4rem;margin-top:0.55rem;">{b_html}</div>' if b_html else ""
    st.markdown(
        f"""
        <div class="cg-page-hdr">
          <div style="font-family:var(--font-mono);font-size:0.69rem;letter-spacing:0.06em;color:var(--accent-cyan);text-transform:uppercase;margin-bottom:0.2rem;">{html.escape(kicker)}</div>
          <h1 class="cg-page-title">{html.escape(title)}</h1>
          <p class="cg-page-sub">{html.escape(subtitle)}</p>
          {b_wrap}
        </div>
        """,
        unsafe_allow_html=True,
    )


def empty_state_panel(title: str, subtitle: str, *, status_badge: str = "AWAITING DATA") -> None:
    """Render clean minimal empty state (Component: EmptyStatePanel)."""
    st.markdown(
        f"""
        <div class="cg-empty">
          <div style="margin-bottom:0.35rem;">{research_status_badge(status_badge, "amber")}</div>
          <div class="cg-empty-title">{html.escape(title)}</div>
          <div class="cg-empty-sub">{html.escape(subtitle)}</div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def scientific_disclaimer(text: str) -> None:
    """Render quiet full-hairline scientific notice (Component: ScientificDisclaimer)."""
    st.markdown(f'<div class="cg-disclaimer"><strong>Note:</strong> {html.escape(text)}</div>', unsafe_allow_html=True)


def loading_indicator(label: str) -> None:
    """Render lightweight CSS spinner label (Component: LoadingIndicator)."""
    st.markdown(f'<div class="cg-loader"><span class="cg-loader-ring"></span><span>{html.escape(label)}</span></div>', unsafe_allow_html=True)


def scientific_chart_container(title: str, caption: str, chart_fn: Any) -> None:
    """Wrap an interactive chart in a clean hairline-bordered panel (Component: ScientificChartContainer)."""
    with st.container(border=True):
        st.markdown(f"**{title}**")
        chart_fn()
        st.caption(caption)


def interactive_data_table(df: pd.DataFrame, *, key: str, export_name: str | None = None, search_label: str = "Filter rows") -> None:
    """Render searchable, exportable dataframe (Component: InteractiveDataTable)."""
    if df.empty:
        empty_state_panel("No rows available", "No records matched the current selection.", status_badge="EMPTY")
        return
    q = st.text_input(search_label, value="", key=f"tbl_q_{key}", placeholder="Search...")
    view = df
    if q.strip():
        mask = df.astype(str).apply(lambda col: col.str.contains(q.strip(), case=False, na=False)).any(axis=1)
        view = df[mask]
    st.dataframe(view, width="stretch", hide_index=True)
    if export_name:
        st.download_button(
            f"Download {export_name}",
            data=view.to_csv(index=False).encode("utf-8"),
            file_name=export_name,
            mime="text/csv",
            key=f"tbl_dl_{key}",
        )
