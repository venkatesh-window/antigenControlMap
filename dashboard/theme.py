"""Phase 51 restrained dark scientific design system (100% offline-first).

Palette: deep charcoal-navy (#0B111E / #111827), neutral slate typography,
one primary cyan accent (#22D3EE), one secondary violet accent (#8B5CF6).
Rules: minimal full hairline borders (zero single-sided colored accent bars),
zero emoji, subtle purposeful motion only, reduced-motion safe.
"""

from __future__ import annotations

import streamlit as st

PALETTE: dict[str, str] = {
    "bg_canvas": "#0B111E",
    "bg_surface": "#111827",
    "bg_elevated": "#162032",
    "accent_cyan": "#22D3EE",
    "accent_violet": "#8B5CF6",
    "status_emerald": "#34D399",
    "status_amber": "#FBBF24",
    "status_coral": "#FB7185",
    "text_primary": "#F3F4F6",
    "text_muted": "#9CA3AF",
    "border_hairline": "rgba(148, 163, 184, 0.14)",
}

_DESIGN_SYSTEM_CSS = """
<style>
:root {
    --bg-canvas: #0B111E;
    --bg-surface: #111827;
    --bg-elevated: #162032;
    --border-hairline: rgba(148, 163, 184, 0.14);
    --border-hover: rgba(34, 211, 238, 0.34);
    --accent-cyan: #22D3EE;
    --accent-violet: #8B5CF6;
    --status-emerald: #34D399;
    --status-amber: #FBBF24;
    --status-coral: #FB7185;
    --text-primary: #F3F4F6;
    --text-muted: #9CA3AF;
    --radius-sm: 6px;
    --radius-md: 10px;
    --font-sans: "Inter", "Segoe UI", "SF Pro Text", system-ui, -apple-system, sans-serif;
    --font-mono: "JetBrains Mono", "Cascadia Code", "Consolas", ui-monospace, monospace;
}

/* ---------- Calm Canvas & Typography ---------- */
html, body, [data-testid="stAppViewContainer"] {
    background-color: var(--bg-canvas);
    color: var(--text-primary);
    font-family: var(--font-sans);
}

[data-testid="stHeader"] {
    background: rgba(11, 17, 30, 0.92);
    border-bottom: 1px solid var(--border-hairline);
}

.block-container {
    padding-top: 2rem;
    padding-bottom: 3.5rem;
    max-width: 1180px;
}

/* ---------- Minimal Sidebar ---------- */
[data-testid="stSidebar"] {
    background-color: #0E1525;
    border-right: 1px solid var(--border-hairline);
}

[data-testid="stSidebarNav"] [data-testid="stSidebarNavLink"] {
    border-radius: var(--radius-sm);
    border: 1px solid transparent;
    margin: 2px 8px;
    padding: 0.45rem 0.72rem;
    font-size: 0.88rem;
    color: var(--text-muted);
    transition: background-color 150ms ease, color 150ms ease, border-color 150ms ease;
}

[data-testid="stSidebarNav"] [data-testid="stSidebarNavLink"]:hover {
    background-color: rgba(148, 163, 184, 0.08);
    color: var(--text-primary);
}

[data-testid="stSidebarNav"] [data-testid="stSidebarNavLink"][aria-current="page"] {
    background-color: rgba(34, 211, 238, 0.10);
    border-color: rgba(34, 211, 238, 0.28);
    color: var(--text-primary);
    font-weight: 600;
}

/* ---------- Subtle Purposeful Transitions Only ---------- */
@keyframes cgEnter {
    from { opacity: 0; transform: translate3d(0, 6px, 0); }
    to   { opacity: 1; transform: translate3d(0, 0, 0); }
}

@keyframes cgSpin {
    to { transform: rotate(360deg); }
}

/* ---------- Consistent Page Header (3-question layout) ---------- */
.cg-page-hdr {
    margin: 0.25rem 0 1.4rem 0;
    animation: cgEnter 240ms ease both;
}

.cg-page-title {
    font-size: 1.65rem;
    font-weight: 680;
    letter-spacing: -0.02em;
    line-height: 1.22;
    color: var(--text-primary);
    margin: 0 0 0.3rem 0;
}

.cg-page-sub {
    font-size: 0.94rem;
    line-height: 1.5;
    color: var(--text-muted);
    margin: 0;
    max-width: 72ch;
}

.cg-sec-hdr {
    margin: 1.9rem 0 0.85rem 0;
}

.cg-sec-title {
    font-size: 1.08rem;
    font-weight: 640;
    letter-spacing: -0.01em;
    color: var(--text-primary);
    margin: 0 0 0.18rem 0;
}

.cg-sec-sub {
    font-size: 0.85rem;
    color: var(--text-muted);
    margin: 0;
}

/* ---------- Quiet Flat Cards (Full Hairline Borders Only) ---------- */
.cg-card, .cg-glass {
    background-color: var(--bg-surface);
    border: 1px solid var(--border-hairline);
    border-radius: var(--radius-md);
    padding: 1.1rem 1.2rem;
    margin-bottom: 0.75rem;
    box-shadow: 0 1px 2px rgba(0, 0, 0, 0.22);
    transition: border-color 150ms ease, background-color 150ms ease;
    animation: cgEnter 260ms ease both;
}

.cg-card:hover, .cg-glass:hover {
    border-color: var(--border-hover);
    background-color: var(--bg-elevated);
}

.cg-card-title {
    font-size: 0.95rem;
    font-weight: 630;
    color: var(--text-primary);
    margin-bottom: 0.25rem;
}

.cg-card-meta {
    font-size: 0.79rem;
    color: var(--text-muted);
    margin-bottom: 0.45rem;
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 0.4rem;
}

.cg-card-body {
    font-size: 0.87rem;
    line-height: 1.52;
    color: #D1D5DB;
}

/* ---------- KPI Metric Cards ---------- */
.cg-kpi {
    background-color: var(--bg-surface);
    border: 1px solid var(--border-hairline);
    border-radius: var(--radius-md);
    padding: 1rem 1.05rem;
    height: 100%;
    box-shadow: 0 1px 2px rgba(0, 0, 0, 0.20);
    transition: border-color 150ms ease, transform 150ms ease;
    animation: cgEnter 260ms ease both;
}

.cg-kpi:hover {
    border-color: var(--border-hover);
    transform: translateY(-1px);
}

.cg-kpi-label {
    font-size: 0.74rem;
    font-weight: 560;
    color: var(--text-muted);
    margin-bottom: 0.4rem;
}

.cg-kpi-value {
    font-size: 1.55rem;
    font-weight: 680;
    letter-spacing: -0.02em;
    line-height: 1.15;
    color: var(--text-primary);
    margin-bottom: 0.24rem;
}

.cg-kpi-cyan .cg-kpi-value   { color: var(--accent-cyan); }
.cg-kpi-violet .cg-kpi-value { color: #A78BFA; }
.cg-kpi-emerald .cg-kpi-value { color: var(--status-emerald); }
.cg-kpi-amber .cg-kpi-value  { color: var(--status-amber); }
.cg-kpi-coral .cg-kpi-value  { color: var(--status-coral); }

.cg-kpi-sub {
    font-size: 0.76rem;
    color: var(--text-muted);
    line-height: 1.35;
}

/* ---------- Restrained Status Labels ---------- */
.cg-badge {
    display: inline-flex;
    align-items: center;
    font-family: var(--font-mono);
    font-size: 0.69rem;
    font-weight: 600;
    letter-spacing: 0.03em;
    text-transform: uppercase;
    padding: 0.16rem 0.5rem;
    border-radius: var(--radius-sm);
    border: 1px solid var(--border-hairline);
    color: var(--text-muted);
    background-color: rgba(148, 163, 184, 0.07);
    white-space: nowrap;
}

.cg-badge-cyan    { color: var(--accent-cyan); border-color: rgba(34, 211, 238, 0.30); background-color: rgba(34, 211, 238, 0.08); }
.cg-badge-violet  { color: #C4B5FD; border-color: rgba(139, 92, 246, 0.32); background-color: rgba(139, 92, 246, 0.09); }
.cg-badge-emerald { color: var(--status-emerald); border-color: rgba(52, 211, 153, 0.30); background-color: rgba(52, 211, 153, 0.08); }
.cg-badge-amber   { color: var(--status-amber); border-color: rgba(251, 191, 36, 0.30); background-color: rgba(251, 191, 36, 0.08); }
.cg-badge-coral   { color: var(--status-coral); border-color: rgba(251, 113, 133, 0.30); background-color: rgba(251, 113, 133, 0.08); }

/* ---------- Horizontal Workflow Progression ---------- */
.cg-flow-row {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(145px, 1fr));
    gap: 0.65rem;
    margin: 0.6rem 0 0.9rem 0;
}

.cg-flow-step {
    background-color: var(--bg-surface);
    border: 1px solid var(--border-hairline);
    border-radius: var(--radius-md);
    padding: 0.8rem 0.88rem;
    transition: border-color 150ms ease;
    animation: cgEnter 260ms ease both;
}

.cg-flow-step:hover { border-color: var(--border-hover); }
.cg-flow-step.done  { border-color: rgba(52, 211, 153, 0.28); }
.cg-flow-step.partial { border-color: rgba(251, 191, 36, 0.28); }

.cg-wf-num {
    font-family: var(--font-mono);
    font-size: 0.67rem;
    color: var(--text-muted);
    margin-bottom: 0.22rem;
}

.cg-wf-title {
    font-size: 0.84rem;
    font-weight: 620;
    color: var(--text-primary);
    line-height: 1.28;
    margin-bottom: 0.34rem;
}

.cg-wf-note {
    font-size: 0.74rem;
    color: var(--text-muted);
    line-height: 1.35;
}

/* ---------- Evidence L0-L7 Segmented Bar ---------- */
.cg-ev-bar {
    display: flex;
    gap: 4px;
    margin: 0.5rem 0 0.3rem 0;
}

.cg-ev-seg {
    flex: 1;
    height: 6px;
    border-radius: 3px;
    background-color: rgba(148, 163, 184, 0.16);
}

.cg-ev-seg.active-rna { background-color: var(--accent-cyan); }
.cg-ev-seg.active-pdx { background-color: var(--accent-violet); }
.cg-ev-seg.active-lab { background-color: var(--status-emerald); }

.cg-ev-labels {
    display: flex;
    justify-content: space-between;
    font-family: var(--font-mono);
    font-size: 0.66rem;
    color: var(--text-muted);
}

/* ---------- Empty State, Notice & Loader ---------- */
.cg-empty {
    background-color: var(--bg-surface);
    border: 1px dashed rgba(148, 163, 184, 0.26);
    border-radius: var(--radius-md);
    padding: 1.65rem 1.3rem;
    text-align: center;
    margin: 0.65rem 0;
}

.cg-empty-title {
    font-size: 0.94rem;
    font-weight: 620;
    color: var(--text-primary);
    margin: 0.45rem 0 0.25rem 0;
}

.cg-empty-sub {
    font-size: 0.83rem;
    color: var(--text-muted);
    max-width: 56ch;
    margin: 0 auto;
    line-height: 1.48;
}

.cg-disclaimer {
    background-color: var(--bg-surface);
    border: 1px solid rgba(251, 191, 36, 0.26);
    border-radius: var(--radius-sm);
    padding: 0.7rem 0.92rem;
    font-size: 0.81rem;
    color: #D1D5DB;
    line-height: 1.48;
    margin: 0.6rem 0 1rem 0;
}

.cg-loader {
    display: inline-flex;
    align-items: center;
    gap: 0.5rem;
    font-family: var(--font-mono);
    font-size: 0.76rem;
    color: var(--accent-cyan);
}

.cg-loader-ring {
    width: 14px;
    height: 14px;
    border-radius: 50%;
    border: 2px solid rgba(34, 211, 238, 0.20);
    border-top-color: var(--accent-cyan);
    animation: cgSpin 0.85s linear infinite;
}

.cg-mono {
    font-family: var(--font-mono);
    font-size: 0.82rem;
}

/* ---------- Native Widget Polish ---------- */
[data-testid="stMetric"] {
    background-color: var(--bg-surface);
    border: 1px solid var(--border-hairline);
    border-radius: var(--radius-md);
    padding: 0.8rem 0.92rem;
}

button[kind="primary"], .stButton > button[kind="primary"] {
    background-color: var(--accent-cyan);
    color: #06141D;
    font-weight: 640;
    border: 1px solid var(--accent-cyan);
    border-radius: var(--radius-sm);
    transition: opacity 150ms ease, transform 150ms ease;
}

button[kind="primary"]:hover {
    opacity: 0.90;
    transform: translateY(-1px);
}

.stButton > button {
    border-radius: var(--radius-sm);
    border: 1px solid var(--border-hairline);
    transition: border-color 150ms ease, background-color 150ms ease;
}

.stButton > button:hover {
    border-color: var(--border-hover);
}

[data-testid="stDataFrame"] {
    border: 1px solid var(--border-hairline);
    border-radius: var(--radius-sm);
    overflow: hidden;
}

[data-testid="stExpander"] {
    background-color: rgba(17, 24, 39, 0.65);
    border: 1px solid var(--border-hairline);
    border-radius: var(--radius-md);
}

/* ---------- Responsive ---------- */
@media (max-width: 900px) {
    .block-container {
        padding-top: 1.15rem;
        padding-left: 1rem;
        padding-right: 1rem;
    }
    .cg-page-title { font-size: 1.38rem; }
}

/* ---------- Reduced Motion Safety ---------- */
@media (prefers-reduced-motion: reduce) {
    *, *::before, *::after {
        animation-duration: 0.01ms !important;
        animation-iteration-count: 1 !important;
        transition-duration: 0.01ms !important;
    }
}
</style>
"""

_PRESENTATION_MODE_CSS = """
<style>
[data-testid="stSidebar"],
[data-testid="stSidebarCollapsedControl"],
[data-testid="stToolbar"],
footer {
    display: none !important;
}
.block-container {
    max-width: 1520px !important;
    padding: 1.6rem 2.6rem 2.4rem 2.6rem !important;
}
.cg-pres-meta {
    font-family: var(--font-mono);
    font-size: 0.75rem;
    letter-spacing: 0.06em;
    color: var(--accent-cyan);
}
</style>
"""


def inject_design_system() -> None:
    """Inject the unified Phase 51 simplified dark design system."""
    st.markdown(_DESIGN_SYSTEM_CSS, unsafe_allow_html=True)


def inject_presentation_chrome() -> None:
    """Hide navigation chrome cleanly during 1920x1080 Presentation Mode."""
    st.markdown(_PRESENTATION_MODE_CSS, unsafe_allow_html=True)
