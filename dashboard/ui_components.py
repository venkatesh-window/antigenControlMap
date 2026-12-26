"""Phase 51 reusable premium UI components (13 components + cinematic molecular hero).

Zero emoji anywhere; crisp inline lucide-style SVGs, HTML-escaped values,
full hairline borders on all sides, and zero fabricated metrics.
"""

from __future__ import annotations

import html
from typing import Any

import pandas as pd
import streamlit as st

_SVG_CONSTELLATION = """
<svg class="cg-hero-svg-bg" viewBox="0 0 600 420" fill="none" xmlns="http://www.w3.org/2000/svg" aria-hidden="true">
  <defs>
    <radialGradient id="cgNodeCyan" cx="50%" cy="50%" r="50%">
      <stop offset="0%" stop-color="#22D3EE" stop-opacity="0.95"/>
      <stop offset="100%" stop-color="#22D3EE" stop-opacity="0"/>
    </radialGradient>
    <radialGradient id="cgNodeViolet" cx="50%" cy="50%" r="50%">
      <stop offset="0%" stop-color="#8B5CF6" stop-opacity="0.90"/>
      <stop offset="100%" stop-color="#8B5CF6" stop-opacity="0"/>
    </radialGradient>
  </defs>
  <g stroke="rgba(148,163,184,0.22)" stroke-width="1">
    <line x1="160" y1="120" x2="290" y2="90"/>
    <line x1="290" y1="90" x2="420" y2="145"/>
    <line x1="420" y1="145" x2="510" y2="230"/>
    <line x1="290" y1="90" x2="320" y2="210"/>
    <line x1="160" y1="120" x2="205" y2="245"/>
    <line x1="205" y1="245" x2="320" y2="210"/>
    <line x1="320" y1="210" x2="420" y2="145"/>
    <line x1="320" y1="210" x2="415" y2="305"/>
    <line x1="205" y1="245" x2="290" y2="345"/>
    <line x1="290" y1="345" x2="415" y2="305"/>
    <line x1="415" y1="305" x2="510" y2="230"/>
    <line x1="120" y1="295" x2="205" y2="245"/>
  </g>
  <g stroke="rgba(34,211,238,0.45)" stroke-width="1.3" stroke-dasharray="6 8" style="animation: cgFlowDash 2.8s linear infinite;">
    <line x1="160" y1="120" x2="320" y2="210"/>
    <line x1="320" y1="210" x2="510" y2="230"/>
    <line x1="290" y1="90" x2="415" y2="305"/>
  </g>
  <circle cx="320" cy="210" r="64" fill="url(#cgNodeCyan)" opacity="0.20"/>
  <circle cx="420" cy="145" r="52" fill="url(#cgNodeViolet)" opacity="0.22"/>
  <circle cx="160" cy="120" r="36" fill="url(#cgNodeCyan)" opacity="0.18"/>
  <circle cx="290" cy="90"  r="4.5" fill="#22D3EE"/>
  <circle cx="420" cy="145" r="5.5" fill="#A78BFA"/>
  <circle cx="320" cy="210" r="7.5" fill="#22D3EE"/>
  <circle cx="510" cy="230" r="4.5" fill="#10B981"/>
  <circle cx="205" cy="245" r="4.5" fill="#94A3B8"/>
  <circle cx="160" cy="120" r="5.0" fill="#22D3EE"/>
  <circle cx="415" cy="305" r="5.0" fill="#8B5CF6"/>
  <circle cx="290" cy="345" r="3.8" fill="#10B981"/>
  <circle cx="120" cy="295" r="3.5" fill="#94A3B8"/>
  <g font-family="ui-monospace, monospace" font-size="10" fill="rgba(226,232,240,0.68)">
    <text x="331" y="208">CD22</text>
    <text x="430" y="143">HDAC1/2</text>
    <text x="170" y="118">CD19</text>
    <text x="520" y="233">CAR-T</text>
    <text x="425" y="309">MS4A1</text>
  </g>
</svg>
"""

_BADGE_TONE_MAP: dict[str, str] = {
    "cyan": "cg-badge-cyan",
    "violet": "cg-badge-violet",
    "emerald": "cg-badge-emerald",
    "amber": "cg-badge-amber",
    "coral": "cg-badge-coral",
    "muted": "",
}


def research_status_badge(label: str, tone: str = "muted") -> str:
    """Return HTML badge string (Component: ResearchStatusBadge)."""
    cls = _BADGE_TONE_MAP.get(tone, "")
    return f'<span class="cg-badge {cls}">{html.escape(label)}</span>'


def render_cinematic_hero(
    *,
    eyebrow: str,
    title: str,
    subtitle: str,
    badges: list[tuple[str, str]] | None = None,
) -> None:
    """Render the animated molecular-constellation landing hero shell."""
    pills = "".join(research_status_badge(txt, tone) for txt, tone in (badges or []))
    st.markdown(
        f"""
        <section class="cg-hero-shell">
          {_SVG_CONSTELLATION}
          <div class="cg-hero-eyebrow"><span class="cg-live-dot"></span>{html.escape(eyebrow)}</div>
          <h1 class="cg-hero-title">{html.escape(title)}</h1>
          <p class="cg-hero-subtitle">{html.escape(subtitle)}</p>
          <div class="cg-hero-pills">{pills}</div>
        </section>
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
    """Render a glassmorphic animated KPI card (Component: AnimatedMetricCard)."""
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
    """Render a translucent hairline-bordered content panel (Component: GlassPanel)."""
    b_html = research_status_badge(badge[0], badge[1]) if badge else ""
    meta_html = f'<div class="cg-card-meta">{b_html}<span>{html.escape(meta)}</span></div>' if (meta or badge) else ""
    st.markdown(
        f"""
        <div class="cg-glass">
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
        '<div class="cg-ev-labels"><span>L0 DB</span><span>L1 RNA</span><span>L2 Rep</span>'
        '<span>L3 PDX</span><span>L4 Surf</span><span>L5 WO</span><span>L6 CAR-T</span><span>L7 Rep</span></div>'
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
    """Render a rich biotech candidate showcase card (Component: CandidateCard)."""
    dec_tone = "emerald" if decision == "GO" else ("amber" if decision == "HOLD" else "coral")
    ev_html = evidence_strength_indicator_html(level_code)
    st.markdown(
        f"""
        <div class="cg-glass">
          <div style="display:flex;justify-content:space-between;align-items:flex-start;gap:0.6rem;flex-wrap:wrap;margin-bottom:0.35rem;">
            <div>
              <div class="cg-card-title" style="font-size:1.06rem;">{html.escape(drug)} &rarr; {html.escape(antigen)}</div>
              <div class="cg-card-meta" style="margin-bottom:0;">{html.escape(model)}</div>
            </div>
            <div>{research_status_badge(decision, dec_tone)} {research_status_badge(level_code, "cyan")}</div>
          </div>
          {ev_html}
          <div class="cg-card-body" style="margin-top:0.55rem;">
            <div><strong>RNA Evidence:</strong> {html.escape(rna_summary)}</div>
            <div style="margin-top:0.25rem;"><strong>Surface / CAR-T:</strong> <span class="cg-mono">AWAITING_REAL_EXPERIMENTAL_DATA</span></div>
            <div style="margin-top:0.25rem;color:#94A3B8;font-size:0.80rem;">{html.escape(scope)} &middot; {html.escape(caveat)}</div>
          </div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def workflow_timeline(stages: list[dict[str, str]]) -> None:
    """Render the interactive multi-stage research pipeline (Component: WorkflowTimeline)."""
    cards = []
    for idx, s in enumerate(stages, start=1):
        st_key = s.get("state", "await")
        tone = "emerald" if st_key == "done" else ("amber" if st_key == "partial" else "muted")
        badge = research_status_badge(s.get("badge", st_key.upper()), tone)
        cards.append(
            f"""
            <div class="cg-wf-step {html.escape(st_key)}" style="animation-delay:{idx * 35}ms;">
              <div class="cg-wf-num">STAGE {idx:02d}</div>
              <div class="cg-wf-title">{html.escape(s['title'])}</div>
              <div style="margin-bottom:0.35rem;">{badge}</div>
              <div class="cg-wf-note">{html.escape(s['detail'])}</div>
            </div>
            """
        )
    st.markdown(f'<div class="cg-workflow-grid">{"".join(cards)}</div>', unsafe_allow_html=True)


def animated_section_header(kicker: str, title: str, subtitle: str = "") -> None:
    """Render consistent section heading hierarchy (Component: AnimatedSectionHeader)."""
    sub_html = f'<p class="cg-sec-sub">{html.escape(subtitle)}</p>' if subtitle else ""
    st.markdown(
        f"""
        <div class="cg-sec-hdr">
          <div class="cg-sec-kicker">{html.escape(kicker)}</div>
          <h2 class="cg-sec-title">{html.escape(title)}</h2>
          {sub_html}
        </div>
        """,
        unsafe_allow_html=True,
    )


def research_module_header(kicker: str, title: str, subtitle: str, *, badges: list[tuple[str, str]] | None = None) -> None:
    """Render consistent top-of-page module header (Component: ResearchModuleHeader)."""
    b_html = "".join(research_status_badge(t, tone) for t, tone in (badges or []))
    st.markdown(
        f"""
        <div class="cg-glass" style="padding:1.45rem 1.65rem;margin-bottom:1.15rem;">
          <div class="cg-sec-kicker">{html.escape(kicker)}</div>
          <h1 style="font-size:clamp(1.6rem,2.6vw,2.2rem);font-weight:740;letter-spacing:-0.025em;margin:0.15rem 0 0.45rem 0;color:#F8FAFC;">{html.escape(title)}</h1>
          <p class="cg-sec-sub" style="margin-bottom:0.75rem;">{html.escape(subtitle)}</p>
          <div style="display:flex;flex-wrap:wrap;gap:0.45rem;">{b_html}</div>
        </div>
        """,
        unsafe_allow_html=True,
    )


def empty_state_panel(title: str, subtitle: str, *, status_badge: str = "AWAITING_REAL_EXPERIMENTAL_DATA") -> None:
    """Render polished empty state panel (Component: EmptyStatePanel)."""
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
    """Render full-hairline scientific integrity banner (Component: ScientificDisclaimer)."""
    st.markdown(f'<div class="cg-disclaimer"><strong>Scientific Integrity Notice:</strong> {html.escape(text)}</div>', unsafe_allow_html=True)


def loading_indicator(label: str) -> None:
    """Render subtle lightweight CSS spinner label (Component: LoadingIndicator)."""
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
    q = st.text_input(search_label, value="", key=f"tbl_q_{key}", placeholder="Type gene, drug, dataset, or status...")
    view = df
    if q.strip():
        mask = df.astype(str).apply(lambda col: col.str.contains(q.strip(), case=False, na=False)).any(axis=1)
        view = df[mask]
    st.dataframe(view, width="stretch", hide_index=True)
    if export_name:
        st.download_button(
            f"Export {export_name}",
            data=view.to_csv(index=False).encode("utf-8"),
            file_name=export_name,
            mime="text/csv",
            key=f"tbl_dl_{key}",
        )
