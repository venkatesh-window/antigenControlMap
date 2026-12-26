"""Phase 51 single-source-of-truth dark biotechnology design system (100% offline-first).

Palette: deep midnight navy, electric cyan, violet, emerald, amber, coral red.
Design rules: full hairline borders on all sides (zero single-sided accent bars),
zero emoji, reduced-motion support, and 60 FPS GPU-composited transforms only.
"""

from __future__ import annotations

import streamlit as st

PALETTE: dict[str, str] = {
    "bg_void": "#060B18",
    "bg_surface": "#0D1528",
    "bg_elevated": "#111C36",
    "accent_cyan": "#22D3EE",
    "accent_violet": "#8B5CF6",
    "status_emerald": "#10B981",
    "status_amber": "#F59E0B",
    "status_coral": "#F43F5E",
    "text_primary": "#F1F5F9",
    "text_muted": "#94A3B8",
    "border_hairline": "rgba(148, 163, 184, 0.16)",
}

# Reusable CSS injected once from app.py (and safely callable on standalone pages).
_DESIGN_SYSTEM_CSS = """
<style>
:root {
    --bg-void: #060B18;
    --bg-surface: #0D1528;
    --bg-elevated: #111C36;
    --bg-glass: rgba(13, 21, 40, 0.72);
    --bg-glass-hover: rgba(17, 28, 54, 0.88);
    --border-hairline: rgba(148, 163, 184, 0.16);
    --border-cyan: rgba(34, 211, 238, 0.34);
    --border-violet: rgba(139, 92, 246, 0.34);
    --accent-cyan: #22D3EE;
    --accent-violet: #8B5CF6;
    --status-emerald: #10B981;
    --status-amber: #F59E0B;
    --status-coral: #F43F5E;
    --text-primary: #F1F5F9;
    --text-muted: #94A3B8;
    --radius-sm: 8px;
    --radius-md: 12px;
    --radius-lg: 18px;
    --font-sans: "Inter", "Segoe UI", "SF Pro Display", system-ui, -apple-system, sans-serif;
    --font-mono: "JetBrains Mono", "Cascadia Code", "Consolas", ui-monospace, monospace;
}

/* ---------- Global Canvas & Atmospheric Backdrop ---------- */
html, body, [data-testid="stAppViewContainer"] {
    background-color: var(--bg-void);
    color: var(--text-primary);
    font-family: var(--font-sans);
}

[data-testid="stAppViewContainer"] {
    background-image:
        radial-gradient(ellipse 68% 46% at 14% 6%, rgba(34, 211, 238, 0.08), transparent 60%),
        radial-gradient(ellipse 56% 42% at 88% 12%, rgba(139, 92, 246, 0.09), transparent 58%),
        radial-gradient(ellipse 50% 45% at 50% 96%, rgba(16, 185, 129, 0.04), transparent 62%);
    background-attachment: fixed;
}

[data-testid="stHeader"] {
    background: rgba(6, 11, 24, 0.72);
    backdrop-filter: blur(12px);
    border-bottom: 1px solid var(--border-hairline);
}

.block-container {
    padding-top: 1.8rem;
    padding-bottom: 3.5rem;
    max-width: 1480px;
}

/* ---------- Sleek Sidebar Navigation ---------- */
[data-testid="stSidebar"] {
    background: rgba(8, 14, 29, 0.94);
    border-right: 1px solid var(--border-hairline);
    backdrop-filter: blur(14px);
}

[data-testid="stSidebarNav"] [data-testid="stSidebarNavLink"] {
    border-radius: var(--radius-sm);
    border: 1px solid transparent;
    margin: 2px 6px;
    padding: 0.36rem 0.65rem;
    transition: background-color 180ms ease, border-color 180ms ease, transform 180ms ease;
    font-size: 0.85rem;
}

[data-testid="stSidebarNav"] [data-testid="stSidebarNavLink"]:hover {
    background: rgba(34, 211, 238, 0.08);
    border-color: rgba(34, 211, 238, 0.22);
    transform: translateX(2px);
}

[data-testid="stSidebarNav"] [data-testid="stSidebarNavLink"][aria-current="page"] {
    background: linear-gradient(90deg, rgba(34, 211, 238, 0.14), rgba(139, 92, 246, 0.10));
    border-color: rgba(34, 211, 238, 0.38);
    color: var(--text-primary);
    font-weight: 600;
}

[data-testid="stSidebarNavSeparator"],
[data-testid="stNavSectionHeader"] {
    color: var(--text-muted);
    font-size: 0.72rem;
    letter-spacing: 0.08em;
    text-transform: uppercase;
    font-weight: 650;
}

/* ---------- Keyframe Choreography ---------- */
@keyframes cgFadeSlideUp {
    from { opacity: 0; transform: translate3d(0, 14px, 0); }
    to   { opacity: 1; transform: translate3d(0, 0, 0); }
}

@keyframes cgFloatSlow {
    0%, 100% { transform: translate3d(0, 0, 0); }
    50%      { transform: translate3d(0, -10px, 0); }
}

@keyframes cgDriftX {
    0%, 100% { transform: translate3d(0, 0, 0) scale(1); }
    50%      { transform: translate3d(12px, -6px, 0) scale(1.03); }
}

@keyframes cgPulseDot {
    0%, 100% { opacity: 0.55; transform: scale(1); }
    50%      { opacity: 1; transform: scale(1.3); }
}

@keyframes cgShimmer {
    0%   { background-position: -200% 0; }
    100% { background-position: 200% 0; }
}

@keyframes cgFlowDash {
    to { stroke-dashoffset: -28; }
}

/* ---------- Hero Landing Canvas ---------- */
.cg-hero-shell {
    position: relative;
    overflow: hidden;
    border-radius: var(--radius-lg);
    border: 1px solid var(--border-hairline);
    background: linear-gradient(135deg, rgba(13, 21, 40, 0.90) 0%, rgba(11, 18, 36, 0.85) 55%, rgba(20, 18, 46, 0.86) 100%);
    padding: 2.8rem 2.6rem 2.3rem 2.6rem;
    margin-bottom: 1.5rem;
    box-shadow: 0 24px 60px rgba(0, 0, 0, 0.42);
    animation: cgFadeSlideUp 520ms cubic-bezier(0.22, 1, 0.36, 1) both;
}

.cg-hero-shell::before {
    content: "";
    position: absolute;
    inset: 0;
    background: linear-gradient(110deg, transparent 35%, rgba(34, 211, 238, 0.05) 50%, rgba(139, 92, 246, 0.05) 56%, transparent 72%);
    background-size: 220% 100%;
    animation: cgShimmer 9s linear infinite;
    pointer-events: none;
}

.cg-hero-svg-bg {
    position: absolute;
    top: -10%;
    right: -4%;
    width: min(56%, 640px);
    height: 120%;
    opacity: 0.72;
    pointer-events: none;
    animation: cgFloatSlow 11s ease-in-out infinite;
}

.cg-hero-eyebrow {
    display: inline-flex;
    align-items: center;
    gap: 0.5rem;
    font-family: var(--font-mono);
    font-size: 0.74rem;
    letter-spacing: 0.09em;
    text-transform: uppercase;
    color: var(--accent-cyan);
    border: 1px solid var(--border-cyan);
    background: rgba(34, 211, 238, 0.08);
    padding: 0.28rem 0.72rem;
    border-radius: 999px;
    margin-bottom: 1rem;
    position: relative;
    z-index: 2;
}

.cg-live-dot {
    width: 7px;
    height: 7px;
    border-radius: 50%;
    background: var(--accent-cyan);
    display: inline-block;
    animation: cgPulseDot 2.4s ease-in-out infinite;
}

.cg-hero-title {
    position: relative;
    z-index: 2;
    font-size: clamp(2.1rem, 3.6vw, 3.25rem);
    font-weight: 760;
    letter-spacing: -0.03em;
    line-height: 1.08;
    max-width: 22ch;
    margin: 0 0 0.9rem 0;
    background: linear-gradient(110deg, #F8FAFC 0%, #E0F2FE 52%, #C4B5FD 100%);
    -webkit-background-clip: text;
    background-clip: text;
    color: transparent;
}

.cg-hero-subtitle {
    position: relative;
    z-index: 2;
    font-size: 1.03rem;
    line-height: 1.62;
    color: var(--text-muted);
    max-width: 66ch;
    margin: 0 0 1.4rem 0;
}

.cg-hero-pills {
    position: relative;
    z-index: 2;
    display: flex;
    flex-wrap: wrap;
    gap: 0.55rem;
}

/* ---------- Reusable Glass Panels & Cards (Full Hairline Borders Only) ---------- */
.cg-glass, .cg-card {
    background: var(--bg-glass);
    backdrop-filter: blur(14px);
    border: 1px solid var(--border-hairline);
    border-radius: var(--radius-md);
    padding: 1.15rem 1.25rem;
    margin-bottom: 0.85rem;
    transition: transform 200ms ease, border-color 200ms ease, background-color 200ms ease;
    animation: cgFadeSlideUp 460ms cubic-bezier(0.22, 1, 0.36, 1) both;
}

.cg-glass:hover, .cg-card:hover {
    transform: translateY(-2px);
    border-color: var(--border-cyan);
    background: var(--bg-glass-hover);
}

.cg-card-title {
    font-size: 0.98rem;
    font-weight: 660;
    color: var(--text-primary);
    margin-bottom: 0.28rem;
}

.cg-card-meta {
    font-size: 0.8rem;
    color: var(--text-muted);
    margin-bottom: 0.45rem;
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 0.45rem;
}

.cg-card-body {
    font-size: 0.89rem;
    line-height: 1.54;
    color: rgba(226, 232, 240, 0.9);
}

/* ---------- Animated KPI Metric Cards ---------- */
.cg-kpi {
    background: linear-gradient(155deg, rgba(15, 25, 48, 0.84), rgba(10, 17, 34, 0.78));
    border: 1px solid var(--border-hairline);
    border-radius: var(--radius-md);
    padding: 1.1rem 1.15rem;
    position: relative;
    overflow: hidden;
    height: 100%;
    transition: transform 200ms ease, border-color 220ms ease;
    animation: cgFadeSlideUp 480ms cubic-bezier(0.22, 1, 0.36, 1) both;
}

.cg-kpi:hover {
    transform: translateY(-3px);
    border-color: var(--border-cyan);
}

.cg-kpi-label {
    font-size: 0.73rem;
    font-weight: 600;
    letter-spacing: 0.06em;
    text-transform: uppercase;
    color: var(--text-muted);
    margin-bottom: 0.45rem;
}

.cg-kpi-value {
    font-family: var(--font-sans);
    font-size: clamp(1.5rem, 2.3vw, 2.05rem);
    font-weight: 760;
    letter-spacing: -0.025em;
    line-height: 1.1;
    color: var(--text-primary);
    margin-bottom: 0.32rem;
}

.cg-kpi-cyan .cg-kpi-value   { color: var(--accent-cyan); }
.cg-kpi-violet .cg-kpi-value { color: #A78BFA; }
.cg-kpi-emerald .cg-kpi-value { color: var(--status-emerald); }
.cg-kpi-amber .cg-kpi-value  { color: var(--status-amber); }
.cg-kpi-coral .cg-kpi-value  { color: var(--status-coral); }

.cg-kpi-sub {
    font-size: 0.78rem;
    color: var(--text-muted);
    line-height: 1.38;
}

/* ---------- Status Badges ---------- */
.cg-badge {
    display: inline-flex;
    align-items: center;
    gap: 0.32rem;
    font-family: var(--font-mono);
    font-size: 0.71rem;
    font-weight: 600;
    letter-spacing: 0.04em;
    text-transform: uppercase;
    padding: 0.18rem 0.56rem;
    border-radius: 999px;
    border: 1px solid var(--border-hairline);
    color: var(--text-muted);
    background: rgba(148, 163, 184, 0.08);
    white-space: nowrap;
}

.cg-badge-cyan, .cg-badge-accent {
    color: var(--accent-cyan);
    border-color: rgba(34, 211, 238, 0.38);
    background: rgba(34, 211, 238, 0.10);
}

.cg-badge-violet {
    color: #C4B5FD;
    border-color: rgba(139, 92, 246, 0.42);
    background: rgba(139, 92, 246, 0.12);
}

.cg-badge-emerald {
    color: #34D399;
    border-color: rgba(16, 185, 129, 0.42);
    background: rgba(16, 185, 129, 0.11);
}

.cg-badge-amber, .cg-badge-warn {
    color: #FBBF24;
    border-color: rgba(245, 158, 11, 0.44);
    background: rgba(245, 158, 11, 0.11);
}

.cg-badge-coral {
    color: #FB7185;
    border-color: rgba(244, 63, 94, 0.44);
    background: rgba(244, 63, 94, 0.11);
}

/* ---------- Evidence L0-L7 Segmented Indicator ---------- */
.cg-ev-bar {
    display: flex;
    gap: 4px;
    margin: 0.55rem 0 0.35rem 0;
}

.cg-ev-seg {
    flex: 1;
    height: 7px;
    border-radius: 999px;
    background: rgba(148, 163, 184, 0.16);
    border: 1px solid rgba(148, 163, 184, 0.12);
}

.cg-ev-seg.active-rna   { background: linear-gradient(90deg, #22D3EE, #38BDF8); border-color: rgba(34, 211, 238, 0.55); }
.cg-ev-seg.active-pdx   { background: linear-gradient(90deg, #8B5CF6, #A78BFA); border-color: rgba(139, 92, 246, 0.55); }
.cg-ev-seg.active-lab   { background: linear-gradient(90deg, #10B981, #34D399); border-color: rgba(16, 185, 129, 0.55); }

.cg-ev-labels {
    display: flex;
    justify-content: space-between;
    font-family: var(--font-mono);
    font-size: 0.66rem;
    color: var(--text-muted);
}

/* ---------- Interactive 9-Stage Workflow Timeline ---------- */
.cg-workflow-grid {
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(150px, 1fr));
    gap: 0.65rem;
    margin: 0.8rem 0 1.2rem 0;
}

.cg-wf-step {
    background: var(--bg-glass);
    border: 1px solid var(--border-hairline);
    border-radius: var(--radius-md);
    padding: 0.82rem 0.88rem;
    transition: transform 200ms ease, border-color 200ms ease;
    animation: cgFadeSlideUp 460ms ease both;
}

.cg-wf-step:hover {
    transform: translateY(-2px);
    border-color: var(--border-cyan);
}

.cg-wf-step.done    { border-color: rgba(16, 185, 129, 0.34); }
.cg-wf-step.partial { border-color: rgba(245, 158, 11, 0.34); }
.cg-wf-step.await   { border-color: rgba(148, 163, 184, 0.22); }

.cg-wf-num {
    font-family: var(--font-mono);
    font-size: 0.68rem;
    color: var(--text-muted);
    letter-spacing: 0.06em;
    margin-bottom: 0.28rem;
}

.cg-wf-title {
    font-size: 0.84rem;
    font-weight: 650;
    color: var(--text-primary);
    line-height: 1.28;
    margin-bottom: 0.38rem;
}

.cg-wf-note {
    font-size: 0.72rem;
    color: var(--text-muted);
    line-height: 1.35;
}

/* ---------- Section & Module Headers ---------- */
.cg-sec-hdr {
    margin: 1.5rem 0 0.75rem 0;
    animation: cgFadeSlideUp 400ms ease both;
}

.cg-sec-kicker {
    font-family: var(--font-mono);
    font-size: 0.71rem;
    letter-spacing: 0.1em;
    text-transform: uppercase;
    color: var(--accent-cyan);
    margin-bottom: 0.22rem;
}

.cg-sec-title {
    font-size: clamp(1.22rem, 1.85vw, 1.58rem);
    font-weight: 700;
    letter-spacing: -0.02em;
    color: var(--text-primary);
    margin: 0 0 0.2rem 0;
}

.cg-sec-sub {
    font-size: 0.88rem;
    color: var(--text-muted);
    max-width: 78ch;
    margin: 0;
}

/* ---------- Empty State & Scientific Disclaimer ---------- */
.cg-empty {
    background: rgba(13, 21, 40, 0.62);
    border: 1px dashed rgba(148, 163, 184, 0.30);
    border-radius: var(--radius-md);
    padding: 1.8rem 1.4rem;
    text-align: center;
    margin: 0.75rem 0;
}

.cg-empty-title {
    font-size: 0.98rem;
    font-weight: 650;
    color: var(--text-primary);
    margin: 0.45rem 0 0.3rem 0;
}

.cg-empty-sub {
    font-size: 0.84rem;
    color: var(--text-muted);
    max-width: 58ch;
    margin: 0 auto;
    line-height: 1.5;
}

.cg-disclaimer {
    background: rgba(15, 23, 42, 0.72);
    border: 1px solid rgba(245, 158, 11, 0.30);
    border-radius: var(--radius-sm);
    padding: 0.72rem 0.95rem;
    font-size: 0.80rem;
    color: rgba(226, 232, 240, 0.90);
    line-height: 1.5;
    margin: 0.6rem 0 1.0rem 0;
}

.cg-mono {
    font-family: var(--font-mono);
    font-size: 0.82rem;
}

/* ---------- Streamlit Native Widget Polish ---------- */
[data-testid="stMetric"] {
    background: var(--bg-glass);
    border: 1px solid var(--border-hairline);
    border-radius: var(--radius-md);
    padding: 0.82rem 0.95rem;
    transition: border-color 180ms ease;
}

[data-testid="stMetric"]:hover {
    border-color: var(--border-cyan);
}

button[kind="primary"], .stButton > button[kind="primary"] {
    background: linear-gradient(135deg, #0891B2, #22D3EE);
    color: #04111D;
    font-weight: 680;
    border: 1px solid rgba(34, 211, 238, 0.6);
    border-radius: var(--radius-sm);
    transition: transform 160ms ease, filter 160ms ease;
}

button[kind="primary"]:hover {
    transform: translateY(-1px);
    filter: brightness(1.08);
}

.stButton > button {
    border-radius: var(--radius-sm);
    border: 1px solid var(--border-hairline);
    transition: border-color 160ms ease, background-color 160ms ease;
}

.stButton > button:hover {
    border-color: var(--border-cyan);
}

[data-testid="stTabs"] button[role="tab"] {
    font-size: 0.83rem;
    padding: 0.5rem 0.78rem;
    transition: color 160ms ease;
}

[data-testid="stTabs"] button[role="tab"][aria-selected="true"] {
    color: var(--accent-cyan);
    font-weight: 650;
}

[data-testid="stDataFrame"] {
    border: 1px solid var(--border-hairline);
    border-radius: var(--radius-sm);
    overflow: hidden;
}

.cg-loader {
    display: inline-flex;
    align-items: center;
    gap: 0.55rem;
    font-family: var(--font-mono);
    font-size: 0.76rem;
    color: var(--accent-cyan);
}

.cg-loader-ring {
    width: 14px;
    height: 14px;
    border-radius: 50%;
    border: 2px solid rgba(34, 211, 238, 0.22);
    border-top-color: var(--accent-cyan);
    animation: cgSpin 0.9s linear infinite;
}

@keyframes cgSpin { to { transform: rotate(360deg); } }

/* ---------- Responsive Breakpoints ---------- */
@media (max-width: 900px) {
    .cg-hero-shell { padding: 1.6rem 1.25rem; }
    .cg-hero-svg-bg { opacity: 0.28; width: 100%; }
    .block-container { padding-top: 1.1rem; }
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
    max-width: 1760px !important;
    padding: 1.2rem 2.4rem 2.4rem 2.4rem !important;
}
.cg-pres-stage {
    font-family: var(--font-mono);
    font-size: 0.76rem;
    letter-spacing: 0.08em;
    color: var(--accent-cyan);
}
</style>
"""


def inject_design_system() -> None:
    """Inject the unified Phase 51 dark biotechnology CSS theme once per page render."""
    st.markdown(_DESIGN_SYSTEM_CSS, unsafe_allow_html=True)


def inject_presentation_chrome() -> None:
    """Hide sidebar and clutter cleanly while Presentation Mode is active."""
    st.markdown(_PRESENTATION_MODE_CSS, unsafe_allow_html=True)
