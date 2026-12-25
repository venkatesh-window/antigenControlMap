"""Publication-grade 300-DPI figures for Phase 29 biological evidence integration.

Every figure uses strict modality separation, va='top' subtitles, zero emojis, and explicit
non-biological/no-surface-restoration disclaimers.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.pipeline.phase29.inventory import ALL_10_ANTIGENS, CORE_5_ANTIGENS

DISCLAIMER = (
    "Computational evidence integration only | CellGemma weight = 0.0 (0/13 B-ALL decoders) | "
    "Post-treatment surface-protein restoration = NOT EXPERIMENTALLY MEASURED"
)


def _save(fig: plt.Figure, out_path: Path) -> Path:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out_path


def _clean_ax(ax: plt.Axes, grid_axis: str = "y") -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#94a3b8")
    ax.spines["bottom"].set_color("#94a3b8")
    ax.tick_params(colors="#1e293b", labelsize=8.2)
    ax.grid(axis=grid_axis, color="#e2e8f0", linewidth=0.7, linestyle="--", alpha=0.85)
    ax.set_axisbelow(True)


def generate_phase29_figures(
    *,
    summary_df: pd.DataFrame,
    rna_df: pd.DataFrame,
    protein_df: pd.DataFrame,
    cellgemma_df: pd.DataFrame,
    p28_target_qc_df: pd.DataFrame,
    prio_df: pd.DataFrame,
    watch_df: pd.DataFrame,
    safety_df: pd.DataFrame,
    secondary_risk_df: pd.DataFrame,
    figures_dir: Path,
) -> list[Path]:
    """Generate all six 300-DPI Phase 29 figures."""
    figures_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []

    # ── Fig 1: Evidence availability matrix (10 antigens x 9 evidence layers) ──
    layers = [
        "GSE214319\nPyDESeq2 (n=2)",
        "GSE78234\nRMA (n=4)",
        "GSE272398\nRSEM (n=3)",
        "E-MTAB-13204\nscRNA (n=1)",
        "Mendeley\nAbSeq (base)",
        "PXD016800\nSurf (base)",
        "CCLE Lysate\n(NOT surf)",
        "CellGemma OOC\n(weight=0)",
        "Post-Tx Surf\nRestoration",
    ]
    # Codes: 0=NOT_EXP_MEASURED, 1=ABSENT/NOT_TESTED, 2=TOTAL_LYSATE/OOC_ONLY, 3=BASELINE_ONLY, 4=RNA_TESTED
    mat1 = np.zeros((len(ALL_10_ANTIGENS), len(layers)), dtype=int)
    s_idx = summary_df.set_index("target_antigen")
    for i, ag in enumerate(ALL_10_ANTIGENS):
        r = s_idx.loc[ag]
        mat1[i, 0] = 4 if str(r["gse214319_dex_pydeseq2_summary"]) != "NOT_TESTED" else 1
        mat1[i, 1] = 4 if str(r["gse78234_panobinostat_rma_summary"]) != "NOT_TESTED" else 1
        mat1[i, 2] = 4 if str(r["gse272398_znf217ko_rsem_summary"]) != "NOT_TESTED" else 1
        mat1[i, 3] = 4 if str(r["emtab13204_cropseq_nonk_n1_summary"]) != "NOT_TESTED" else 1
        mat1[i, 4] = 3 if "PRESENT" in str(r["baseline_mendeley_abseq_status"]) else 1
        mat1[i, 5] = 3 if "PRESENT" in str(r["baseline_pxd016800_surfaceome_status"]) else 1
        mat1[i, 6] = 2 if "PRESENT" in str(r["baseline_ccle_total_lysate_not_surface"]) or "ONLY(" in str(r["baseline_ccle_total_lysate_not_surface"]) else 1
        n_cg = int(r["cellgemma_ooc_targets_up"]) + int(r["cellgemma_ooc_targets_down"]) + int(r["cellgemma_ooc_targets_both_self_overlap"])
        mat1[i, 7] = 2 if n_cg > 0 else 1
        mat1[i, 8] = 0  # ALWAYS NOT EXPERIMENTALLY MEASURED

    cmap1 = matplotlib.colors.ListedColormap(["#b91c1c", "#e2e8f0", "#d97706", "#0f766e", "#1d4e89"])
    norm1 = matplotlib.colors.BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5, 4.5], cmap1.N)
    fig, ax = plt.subplots(figsize=(13.6, 6.4))
    ax.imshow(mat1, aspect="auto", cmap=cmap1, norm=norm1)
    ax.set_xticks(np.arange(len(layers)))
    ax.set_xticklabels(layers, fontsize=8.0)
    ax.set_yticks(np.arange(len(ALL_10_ANTIGENS)))
    ax.set_yticklabels([f"{g} (Core)" if g in CORE_5_ANTIGENS else g for g in ALL_10_ANTIGENS], fontsize=8.5)
    ax.set_xticks(np.arange(-0.5, len(layers), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(ALL_10_ANTIGENS), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.2)
    ax.tick_params(which="minor", bottom=False, left=False)
    labels_txt = {0: "NONE", 1: "-", 2: "OOC/LYS", 3: "BASE", 4: "RNA"}
    for i in range(mat1.shape[0]):
        for j in range(mat1.shape[1]):
            code = mat1[i, j]
            tc = "white" if code in (0, 2, 3, 4) else "#475569"
            lbl = ("LYSATE" if j == 6 else "OOC (w=0)") if code == 2 else labels_txt[code]
            ax.text(j, i, lbl, ha="center", va="center", fontsize=6.6, fontweight="bold", color=tc)
    h1 = [
        mpatches.Patch(color="#1d4e89", label="RNA assay available (not surface)"),
        mpatches.Patch(color="#0f766e", label="Baseline surface protein only"),
        mpatches.Patch(color="#d97706", label="Total lysate (NOT surf) / CellGemma OOC (w=0)"),
        mpatches.Patch(color="#e2e8f0", label="Not tested / absent in panel"),
        mpatches.Patch(color="#b91c1c", label="NOT experimentally measured (blocks HIGH)"),
    ]
    ax.legend(handles=h1, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=3, fontsize=7.9)
    fig.suptitle("Phase 29: Local Evidence Availability Matrix Across 10 CAR-T Target Antigens", fontsize=12.5, fontweight="bold", y=0.985)
    fig.text(0.5, 0.935, DISCLAIMER, ha="center", va="top", fontsize=8.2, color="#475569")
    fig.subplots_adjust(top=0.79, left=0.12, right=0.98, bottom=0.13)
    written.append(_save(fig, figures_dir / "fig1_evidence_availability_heatmap.png"))

    # ── Fig 2: Strictly faceted RNA evidence by modality (NEVER pooled!) ──
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 8.6))
    x5 = np.arange(len(CORE_5_ANTIGENS))

    # Panel A: GSE214319 PyDESeq2 (n=2 vs 2)
    ax = axes[0, 0]
    py = rna_df[(rna_df["dataset_id"] == "GSE214319") & (rna_df["is_primary_for_dataset"] == True)]  # noqa: E712
    w = 0.25
    for k, (cl_name, col) in enumerate([("NALM6", "#1d4e89"), ("REH", "#64748b"), ("REH-GCR", "#b23a48")]):
        vals = []
        for ag in CORE_5_ANTIGENS:
            sub = py[(py["canonical_cell_line"] == cl_name) & (py["target_gene"] == ag)]
            v = pd.to_numeric(sub["effect_size"], errors="coerce").iloc[0] if not sub.empty else np.nan
            vals.append(0.0 if pd.isna(v) else float(v))
        ax.bar(x5 + (k - 1) * w, vals, width=w, color=col, label=cl_name)
    ax.axhline(0, color="#334155", linewidth=0.9)
    ax.set_xticks(x5)
    ax.set_xticklabels(CORE_5_ANTIGENS, fontsize=8.5)
    ax.set_ylabel("DESeq2 log2FC (independent scale)", fontsize=8.6)
    ax.set_ylim(-2.9, 4.7)
    ax.set_title("A. GSE214319 Dexamethasone PyDESeq2 (n=2 vs 2; CD276 filtered)", fontsize=9.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.8, loc="upper right", ncol=3)
    _clean_ax(ax)

    # Panel B: GSE78234 Panobinostat RMA (n=4 vs 4; B-ALL only shown separately from Jurkat!)
    ax = axes[0, 1]
    rm = rna_df[(rna_df["dataset_id"] == "GSE78234") & (rna_df["is_b_all"] == True)]  # noqa: E712
    for k, (cl_name, col) in enumerate([("KOPN-8", "#0f766e"), ("REH", "#64748b"), ("SEM", "#c2410c")]):
        vals = []
        for ag in CORE_5_ANTIGENS:
            sub = rm[(rm["canonical_cell_line"] == cl_name) & (rm["target_gene"] == ag)]
            v = pd.to_numeric(sub["effect_size"], errors="coerce").iloc[0] if not sub.empty else np.nan
            vals.append(0.0 if pd.isna(v) else float(v))
        ax.bar(x5 + (k - 1) * w, vals, width=w, color=col, label=cl_name)
    ax.axhline(0, color="#334155", linewidth=0.9)
    ax.set_xticks(x5)
    ax.set_xticklabels(CORE_5_ANTIGENS, fontsize=8.5)
    ax.set_ylabel("Delta RMA log2 (independent scale)", fontsize=8.6)
    ax.set_title("B. GSE78234 Panobinostat GPL570 RMA (n=4 vs 4; Jurkat excluded)", fontsize=9.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.8, loc="upper right", ncol=3)
    _clean_ax(ax)

    # Panel C: GSE272398 ZNF217 KO RSEM-DESeq2 in KOPN-8
    ax = axes[1, 0]
    zf_df = rna_df[rna_df["dataset_id"] == "GSE272398"]
    perts = sorted(zf_df["perturbation"].astype(str).unique().tolist())
    w2 = 0.34
    cols2 = ["#1e40af", "#60a5fa"]
    for k, pt in enumerate(perts[:2]):
        vals = []
        for ag in CORE_5_ANTIGENS:
            sub = zf_df[(zf_df["perturbation"] == pt) & (zf_df["target_gene"] == ag)]
            v = pd.to_numeric(sub["effect_size"], errors="coerce").iloc[0] if not sub.empty else np.nan
            vals.append(0.0 if pd.isna(v) else float(v))
        ax.bar(x5 + (k - 0.5) * w2, vals, width=w2, color=cols2[k], label=pt.replace("_vs_sgScramble", ""))
    ax.axhline(0, color="#334155", linewidth=0.9)
    ax.set_xticks(x5)
    ax.set_xticklabels(CORE_5_ANTIGENS, fontsize=8.5)
    ax.set_ylabel("RSEM-DESeq2 log2FC (independent scale)", fontsize=8.6)
    ax.set_ylim(-2.7, 0.65)
    ax.set_title("C. GSE272398 ZNF217 KO in KOPN-8 (n=3 vs 3)", fontsize=9.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.8, loc="upper left", ncol=2)
    _clean_ax(ax)

    # Panel D: E-MTAB-13204 NALM6 noNK descriptive n=1 range across 17 targets
    ax = axes[1, 1]
    cr_df = rna_df[rna_df["dataset_id"] == "E-MTAB-13204_syn53165493"]
    for i, ag in enumerate(CORE_5_ANTIGENS):
        vals = pd.to_numeric(cr_df[cr_df["target_gene"] == ag]["effect_size"], errors="coerce").dropna().to_numpy()
        if len(vals) > 0:
            jitter = np.linspace(-0.18, 0.18, len(vals))
            ax.scatter(np.full(len(vals), i) + jitter, vals, color="#475569", s=22, alpha=0.8, edgecolors="white", linewidths=0.4)
            ax.hlines(float(np.median(vals)), i - 0.25, i + 0.25, color="#b23a48", linewidth=1.8)
    ax.axhline(0, color="#334155", linewidth=0.9)
    ax.set_xticks(x5)
    ax.set_xticklabels(CORE_5_ANTIGENS, fontsize=8.5)
    ax.set_ylabel("Delta log1p CP10K (n=1 descriptive)", fontsize=8.6)
    ax.set_title("D. E-MTAB-13204 NALM6 noNK (17 KO targets; 1 pooled lane)", fontsize=9.5, fontweight="bold")
    _clean_ax(ax)

    fig.suptitle("Phase 29: B-ALL RNA Evidence Strictly Faceted by Modality (Zero Cross-Modal Pooling)", fontsize=12.5, fontweight="bold", y=0.985)
    fig.text(0.5, 0.942, f"{DISCLAIMER}\nEach panel retains its own assay unit and scale; RNA upregulation != surface-antigen restoration", ha="center", va="top", fontsize=8.1, color="#475569")
    fig.subplots_adjust(top=0.85, hspace=0.33, wspace=0.22, bottom=0.08)
    written.append(_save(fig, figures_dir / "fig2_rna_evidence_by_modality_facet.png"))

    # ── Fig 3: Mendeley paired diagnosis->relapse RNA vs surface AbSeq decoupling ──
    mp = protein_df[protein_df["dataset_id"] == "MENDELEY_X6KKJP7XYV_PRE_VS_RELAPSE"].copy()
    fig, ax = plt.subplots(figsize=(10.2, 5.6))
    patients = mp["sample_or_group"].tolist()
    xp = np.arange(len(patients))
    w3 = 0.34
    rna_d = mp["paired_rna_mean_log1p"].astype(float).to_numpy()
    ab_d = mp["baseline_abundance_value"].astype(float).to_numpy()
    b1 = ax.bar(xp - w3 / 2, rna_d, width=w3, color="#1d4e89", label="CD19 mRNA delta (mean log1p)")
    b2 = ax.bar(xp + w3 / 2, ab_d, width=w3, color="#b23a48", label="CD19 Surface AbSeq delta (mean CLR)")
    for rect, v in zip(b1, rna_d, strict=True):
        ax.text(rect.get_x() + rect.get_width() / 2, v + (0.06 if v >= 0 else -0.09), f"{v:+.3f}", ha="center", va="bottom" if v >= 0 else "top", fontsize=8.0, color="#0f172a")
    for rect, v in zip(b2, ab_d, strict=True):
        ax.text(rect.get_x() + rect.get_width() / 2, v - 0.08, f"{v:+.3f}", ha="center", va="top", fontsize=8.0, color="#7f1d1d", fontweight="bold")
    ax.axhline(0, color="#334155", linewidth=1.0)
    ax.set_xticks(xp)
    ax.set_xticklabels(patients, fontsize=9.2)
    ax.set_ylabel("Relapse minus Diagnosis (unit-specific scale)", fontsize=9.2)
    ax.set_ylim(-3.55, 0.75)
    ax.legend(frameon=False, loc="upper right", fontsize=8.5)
    _clean_ax(ax)
    fig.suptitle("Phase 29: Baseline Paired RNA vs Surface CD19 AbSeq Decoupling (Mendeley n=3 Patients)", fontsize=12.2, fontweight="bold", y=0.98)
    fig.text(0.5, 0.925, "Observational relapse collapse ONLY (NOT drug rescue) — demonstrates why RNA changes never prove surface CD19 restoration", ha="center", va="top", fontsize=8.3, color="#475569")
    fig.subplots_adjust(top=0.83, bottom=0.14)
    written.append(_save(fig, figures_dir / "fig3_baseline_rna_vs_abseq_decoupling.png"))

    # ── Fig 4: CellGemma Stage 1 technical emissions vs Stage C/Core-5 (QC-annotated, w=0.0) ──
    key_genes = ["CD19", "CD22", "MS4A1", "CD33", "CD276", "CD79A", "HLA-DRA", "HLA-DPA1", "HLA-DPB1", "HLA-DRB5", "HLA-DMA", "HLA-DQB1", "HLA-DRB1", "SRSF3", "MYB", "NUDT21", "STAT1", "TMEM131L"]
    tqc = p28_target_qc_df.sort_values("fold_index").reset_index(drop=True)
    y_lbls = []
    for r in tqc.itertuples():
        tags = []
        if bool(r.potentially_truncated):
            tags.append("*")
        elif int(r.raw_parsed_down_count) == 0:
            tags.append("0D")
        sfx = f" [{','.join(tags)}]" if tags else ""
        y_lbls.append(f"{r.library_target_symbol}{sfx}")

    mat4 = np.zeros((len(tqc), len(key_genes)), dtype=int)
    cg_live = cellgemma_df[cellgemma_df["perturbation_target_library"] != "NONE_OF_17_TARGETS"]
    t_row = {str(r.library_target_symbol).upper(): i for i, r in enumerate(tqc.itertuples())}
    g_col = {g: j for j, g in enumerate(key_genes)}
    for r in cg_live.itertuples():
        ti = t_row.get(str(r.perturbation_target_library).upper())
        gj = g_col.get(str(r.emitted_gene).upper())
        if ti is not None and gj is not None:
            d = str(r.emission_direction)
            mat4[ti, gj] = 2 if d == "BOTH_UP_AND_DOWN_SELF_OVERLAP" else (1 if d == "EMITTED_UP_TOKEN" else -1)

    cmap4 = matplotlib.colors.ListedColormap(["#b23a48", "#f1f5f9", "#1d4e89", "#d97706"])
    norm4 = matplotlib.colors.BoundaryNorm([-1.5, -0.5, 0.5, 1.5, 2.5], cmap4.N)
    fig, ax = plt.subplots(figsize=(14.0, 7.6))
    ax.imshow(mat4, aspect="auto", cmap=cmap4, norm=norm4)
    ax.set_xticks(np.arange(len(key_genes)))
    ax.set_xticklabels(key_genes, rotation=45, ha="right", fontsize=8.2)
    ax.set_yticks(np.arange(len(y_lbls)))
    ax.set_yticklabels(y_lbls, fontsize=8.1)
    ax.set_xticks(np.arange(-0.5, len(key_genes), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(y_lbls), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.0)
    ax.tick_params(which="minor", bottom=False, left=False)
    for ti in range(mat4.shape[0]):
        for gj in range(mat4.shape[1]):
            if mat4[ti, gj] == 2:
                ax.text(gj, ti, "U/D", ha="center", va="center", fontsize=6.2, fontweight="bold", color="white")
    h4 = [
        mpatches.Patch(color="#1d4e89", label="Emitted UP token (w=0)"),
        mpatches.Patch(color="#b23a48", label="Emitted DOWN token (w=0)"),
        mpatches.Patch(color="#d97706", label="BOTH UP & DOWN same target (U/D)"),
        mpatches.Patch(facecolor="#f1f5f9", edgecolor="#94a3b8", label="Not emitted (CD19/CD33/CD276 = 0/17)"),
    ]
    ax.legend(handles=h4, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.09), ncol=4, fontsize=8.0)
    fig.suptitle("Phase 29: CellGemma Stage 1 Technical Emissions vs Core-5 & Stage C Targets (cellgemma_weight = 0.0)", fontsize=12.0, fontweight="bold", y=0.985)
    fig.text(0.5, 0.935, "Out-of-context decoder (0/13 B-ALL matched) — NOT biological evidence | [*] potentially truncated (11/17) | [0D] early stop 0 DOWN (6/17)", ha="center", va="top", fontsize=8.1, color="#475569")
    fig.subplots_adjust(top=0.82, bottom=0.17, left=0.11, right=0.98)
    written.append(_save(fig, figures_dir / "fig4_cellgemma_stage1_qc_vs_stage_c_overlap.png"))

    # ── Fig 5: Hypothesis confidence tiers & uncertainty-flag prevalence ──
    all_h = pd.concat([prio_df, watch_df], ignore_index=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.8))
    tiers = ["HIGH\n(blocked)", "MODERATE", "LOW", "INSUFFICIENT\nEVIDENCE"]
    p_cnts = [
        0,
        int((prio_df["confidence_tier"] == "MODERATE").sum()),
        int((prio_df["confidence_tier"] == "LOW").sum()),
        int((prio_df["confidence_tier"] == "INSUFFICIENT_EVIDENCE").sum()),
    ]
    w_cnts = [
        0,
        int((watch_df["confidence_tier"] == "MODERATE").sum()),
        int((watch_df["confidence_tier"] == "LOW").sum()),
        int((watch_df["confidence_tier"] == "INSUFFICIENT_EVIDENCE").sum()),
    ]
    xt = np.arange(len(tiers))
    ax1.bar(xt, p_cnts, color="#1d4e89", width=0.58, label="Prioritization queue")
    ax1.bar(xt, w_cnts, bottom=p_cnts, color="#b23a48", width=0.58, label="Adverse / unresolved watchlist")
    for i, (pc, wc) in enumerate(zip(p_cnts, w_cnts, strict=True)):
        tot = pc + wc
        ax1.text(i, tot + 1.5, str(tot), ha="center", va="bottom", fontsize=8.4, fontweight="bold", color="#0f172a")
    ax1.set_xticks(xt)
    ax1.set_xticklabels(tiers, fontsize=8.4)
    ax1.set_ylabel("Number of hypothesis rows", fontsize=9.0)
    ax1.set_ylim(0, max(max(p + w for p, w in zip(p_cnts, w_cnts, strict=True)) * 1.18, 10))
    ax1.set_title("A. Confidence Tiers (HIGH Strictly Blocked)", fontsize=9.8, fontweight="bold")
    ax1.legend(frameon=False, fontsize=8.1, loc="upper left")
    _clean_ax(ax1)

    fc = Counter()
    for fs in all_h["uncertainty_flags"].dropna().astype(str):
        for f in fs.split(";"):
            if f:
                fc[f] += 1
    top_f = fc.most_common(10)[::-1]
    fy = np.arange(len(top_f))
    ax2.barh(fy, [v for _, v in top_f], color="#475569", height=0.68)
    for i, (_, v) in enumerate(top_f):
        ax2.text(v + 1.0, i, str(v), va="center", ha="left", fontsize=7.8, color="#0f172a")
    ax2.set_yticks(fy)
    ax2.set_yticklabels(
        [
            k.replace("FLAG_", "")
            .replace("PATHWAY_LEADING_EDGE_NOT_PROVEN_ANTIGEN_REGULATOR", "PATHWAY_EDGE_NOT_PROVEN_REG")
            .replace("POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED", "POST_TX_SURFACE_NOT_MEASURED")
            .replace("SINGLE_DATASET_N2_SUBLINES_NOT_INDEPENDENT", "SINGLE_DS_N2_NOT_INDEPENDENT")
            .replace("SAME_DATASET_CD19_OR_CD22_RNA_DOWN", "SAME_DS_CD19_CD22_DOWN")
            for k, _ in top_f
        ],
        fontsize=7.1,
    )
    ax2.set_xlabel("Hypotheses carrying flag", fontsize=9.0)
    ax2.set_xlim(0, max(v for _, v in top_f) * 1.18 if top_f else 10)
    ax2.set_title("B. Top Uncertainty Flags Across All Hypotheses", fontsize=9.8, fontweight="bold")
    _clean_ax(ax2, grid_axis="x")

    fig.suptitle("Phase 29: Conservative Hypothesis Tiering and Uncertainty Profile", fontsize=12.4, fontweight="bold", y=0.985)
    fig.text(0.5, 0.928, DISCLAIMER, ha="center", va="top", fontsize=8.2, color="#475569")
    fig.subplots_adjust(top=0.81, wspace=0.72, bottom=0.14)
    written.append(_save(fig, figures_dir / "fig5_hypothesis_tier_and_uncertainty_profile.png"))

    # ── Fig 6: Normal-tissue safety (GTEx v8) & secondary-antigen collateral risk ──
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 6.2))
    sf_sub = safety_df[safety_df["in_gtex_v8_panel"] == True].copy()  # noqa: E712
    sf_sub["gtex_non_lymphoid_ge_10_tpm"] = pd.to_numeric(sf_sub["gtex_non_lymphoid_ge_10_tpm"], errors="coerce")
    sf_sub = sf_sub.sort_values(["gtex_non_lymphoid_ge_10_tpm", "gene_symbol"], ascending=[True, True])
    yg = np.arange(len(sf_sub))
    scols = ["#b91c1c" if v >= 20 else ("#d97706" if v >= 5 else "#0f766e") for v in sf_sub["gtex_non_lymphoid_ge_10_tpm"]]
    ax1.barh(yg, sf_sub["gtex_non_lymphoid_ge_10_tpm"], color=scols, height=0.72)
    ax1.set_yticks(yg)
    ax1.set_yticklabels(sf_sub["gene_symbol"].tolist(), fontsize=7.8)
    ax1.set_xlabel("GTEx v8 non-lymphoid tissues >= 10 TPM (of 54)", fontsize=8.6)
    ax1.set_title("A. Baseline Normal-Tissue Expression Breadth (22 Panel Genes)", fontsize=9.6, fontweight="bold")
    _clean_ax(ax1, grid_axis="x")

    sr = secondary_risk_df[secondary_risk_df["secondary_antigen_risk_score_0_to_1"].notna()].copy()
    sr = sr.sort_values("secondary_antigen_risk_score_0_to_1", ascending=True)
    ys = np.arange(len(sr))
    rcols = ["#b91c1c" if v >= 0.8 else ("#d97706" if v > 0 else "#0f766e") for v in sr["secondary_antigen_risk_score_0_to_1"]]
    short_lbl = [str(c).replace("Phase7_", "").replace("_LinePseudobulk_BALL", "").replace("_LinePseudobulk_KMT2A_ALL", "").replace("_LinePseudobulk_BCP_ALL", "") for c in sr["contrast"]]
    ax2.barh(ys, sr["secondary_antigen_risk_score_0_to_1"], color=rcols, height=0.66)
    for i, r in enumerate(sr.itertuples()):
        note = ""
        if str(r.checkpoint_induction_flags) not in ("none", "nan"):
            note = f" [{r.checkpoint_induction_flags}]"
        ax2.text(float(r.secondary_antigen_risk_score_0_to_1) + 0.02, i, f"{float(r.secondary_antigen_risk_score_0_to_1):.2f}{note}", va="center", ha="left", fontsize=7.0, color="#0f172a")
    ax2.set_yticks(ys)
    ax2.set_yticklabels(short_lbl, fontsize=7.5)
    ax2.set_xlabel("Phase 14 RNA secondary-antigen collateral risk (0-1)", fontsize=8.6)
    ax2.set_xlim(0, 1.38)
    ax2.set_title("B. Secondary-Antigen Escape & Checkpoint RNA Risk", fontsize=9.6, fontweight="bold")
    _clean_ax(ax2, grid_axis="x")

    fig.suptitle("Phase 29: Normal-Tissue Safety Breadth and Secondary-Antigen Escape Risk", fontsize=12.4, fontweight="bold", y=0.985)
    fig.text(0.5, 0.928, "Baseline GTEx v8 RNA specificity & Phase 14 RNA collateral loss only — NOT clinical toxicity or post-treatment surface verification", ha="center", va="top", fontsize=8.1, color="#475569")
    fig.subplots_adjust(top=0.82, wspace=0.72, bottom=0.11, left=0.09, right=0.97)
    written.append(_save(fig, figures_dir / "fig6_safety_and_collateral_risk_matrix.png"))

    return written
