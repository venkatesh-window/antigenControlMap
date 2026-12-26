"""Publication-grade Phase 49 matplotlib figures generated strictly from verified real data."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _style_ax(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=8.5)


def generate_phase49_figures(
    fig_dir: Path,
    *,
    hdaci_comp_df: pd.DataFrame,
    ent_scatter_df: pd.DataFrame,
    ent_rom_df: pd.DataFrame,
    traj_df: pd.DataFrame,
    sc_co_df: pd.DataFrame,
    lodo_df: pd.DataFrame,
    probe_df: pd.DataFrame,
    safety_df: pd.DataFrame,
    ent_summary: dict,
    rom_summary: dict,
) -> list[str]:
    """Generate 6 PNG figures directly from real Phase 49 outputs (zero fabricated points)."""
    fig_dir.mkdir(parents=True, exist_ok=True)
    saved: list[str] = []

    # Fig 1: Class-I vs Pan-HDACi Core-5 + B-Lineage/Stress Heatmap (strictly labeled by platform & n)
    if not hdaci_comp_df.empty:
        df = hdaci_comp_df.copy()
        df["col_label"] = df["drug"].str[:6] + "\n" + df["model"].str.replace("_bortezomib_resistant", "_res", regex=False) + "\n(" + df["replicates"].astype(str) + ")"
        gene_order = [g for g in ("CD19", "CD22", "MS4A1", "CD33", "CD276", "PAX5", "EBF1", "IKZF1", "CDKN1A", "PMAIP1", "MYC", "MKI67") if g in set(df["target_gene"])]
        piv = df.pivot_table(index="target_gene", columns="col_label", values="effect_log2", aggfunc="first").reindex(gene_order)
        # Keep Class-I first
        class_map = df.groupby("col_label")["hdaci_class"].first().to_dict()
        ordered_cols = sorted(piv.columns, key=lambda c: (0 if class_map.get(c) == "CLASS_I_SELECTIVE" else 1, c))
        piv = piv[ordered_cols]

        fig, ax = plt.subplots(figsize=(max(11, 0.95 * len(piv.columns)), 6.2))
        mat = piv.to_numpy(dtype=float)
        im = ax.imshow(np.clip(mat, -3.0, 3.0), cmap="RdBu_r", vmin=-3.0, vmax=3.0, aspect="auto")
        ax.set_xticks(range(len(piv.columns)))
        ax.set_xticklabels(piv.columns, rotation=35, ha="right", fontsize=7.5)
        ax.set_yticks(range(len(piv.index)))
        ax.set_yticklabels(piv.index, fontsize=9)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                if np.isfinite(mat[i, j]):
                    val = mat[i, j]
                    ax.text(j, i, f"{val:+.2f}", ha="center", va="center", fontsize=6.5, color="white" if abs(val) > 1.7 else "black")
        cb = fig.colorbar(im, ax=ax, shrink=0.8)
        cb.set_label("log2 FC (within-study scale; NOT pooled)", fontsize=8.5)
        ax.set_title("Phase 49: Class-I vs Pan-HDACi RNA Effects Across B-ALL Models (RNA ONLY, NOT Surface Protein)", fontsize=10.5, pad=10)
        fig.tight_layout()
        p = fig_dir / "fig1_hdaci_class_comparison_heatmap.png"
        fig.savefig(p, dpi=150)
        plt.close(fig)
        saved.append(p.name)

    # Fig 2: Entinostat vs ARID5B-KO & Entinostat vs Romidepsin (matched expressed genes, zero causal claim)
    if not ent_scatter_df.empty:
        fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.9))
        # Left: Entinostat vs ARID5B-KO
        ax = axes[0]
        ax.scatter(ent_scatter_df["arid5b_ko_lfc"], ent_scatter_df["entinostat_lfc"], s=4, alpha=0.22, color="#4C72B0", rasterized=True)
        for g, color, off in [
            ("CD22", "#C44E52", (6, -12)),
            ("CD19", "#55A868", (6, 4)),
            ("PAX5", "#8172B3", (6, 4)),
            ("CDKN1A", "#DD8452", (-42, 8)),
            ("PMAIP1", "#CCB974", (-44, -12)),
        ]:
            sub = ent_scatter_df[ent_scatter_df["gene_symbol"] == g]
            if not sub.empty:
                x, y = float(sub["arid5b_ko_lfc"].iloc[0]), float(sub["entinostat_lfc"].iloc[0])
                ax.scatter([x], [y], s=42, color=color, edgecolor="black", linewidth=0.6, zorder=5)
                ax.annotate(g, (x, y), xytext=off, textcoords="offset points", fontsize=8, fontweight="bold")
        ax.axhline(0, color="gray", lw=0.7, ls="--")
        ax.axvline(0, color="gray", lw=0.7, ls="--")
        ax.set_xlabel("ARID5B-KO vs WT log2(norm+1) FC")
        ax.set_ylabel("Entinostat 500 nM vs DMSO log2(norm+1) FC")
        ax.set_title(f"Entinostat vs ARID5B-KO (GSE297397, NALM6)\nrho={ent_summary.get('arid5b_spearman_rho')}, null={ent_summary.get('arid5b_null_mean_rho')}, perm p={ent_summary.get('arid5b_perm_p')}\n(Correlation != mediation)", fontsize=8.8)
        _style_ax(ax)

        # Right: Entinostat vs Romidepsin
        ax2 = axes[1]
        if not ent_rom_df.empty:
            ax2.scatter(ent_rom_df["romidepsin_lfc"], ent_rom_df["entinostat_lfc"], s=4, alpha=0.22, color="#55A868", rasterized=True)
            for g, color, off in [
                ("CD22", "#C44E52", (6, -12)),
                ("CD19", "#4C72B0", (6, 4)),
                ("PAX5", "#8172B3", (6, 4)),
                ("CDKN1A", "#DD8452", (-40, 9)),
                ("PMAIP1", "#CCB974", (-44, -12)),
            ]:
                sub = ent_rom_df[ent_rom_df["gene_symbol"] == g]
                if not sub.empty:
                    x, y = float(sub["romidepsin_lfc"].iloc[0]), float(sub["entinostat_lfc"].iloc[0])
                    ax2.scatter([x], [y], s=42, color=color, edgecolor="black", linewidth=0.6, zorder=5)
                    ax2.annotate(g, (x, y), xytext=off, textcoords="offset points", fontsize=8, fontweight="bold")
            ax2.set_title(f"Entinostat (GSE297397) vs Romidepsin (GSE234091)\nNALM6 WT matched >=1 FPKM: n={rom_summary.get('ent_rom_n_matched')}\nrho={rom_summary.get('ent_rom_spearman_rho')}, perm p={rom_summary.get('ent_rom_perm_p')} (Unpooled)", fontsize=8.8)
        else:
            ax2.text(0.5, 0.5, "Matched dataset missing", ha="center", va="center")
        ax2.axhline(0, color="gray", lw=0.7, ls="--")
        ax2.axvline(0, color="gray", lw=0.7, ls="--")
        ax2.set_xlabel("Romidepsin 2 nM 16 h log2(FPKM+1) FC")
        ax2.set_ylabel("Entinostat 500 nM 24 h log2(norm+1) FC")
        _style_ax(ax2)

        fig.tight_layout()
        p = fig_dir / "fig2_entinostat_arid5b_romidepsin_concordance.png"
        fig.savefig(p, dpi=150)
        plt.close(fig)
        saved.append(p.name)

    # Fig 3: GSE73578 Primary Childhood B-ALL Patient Paired Trajectories (0 -> 6 -> 24 h)
    if not traj_df.empty:
        fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), sharey=True)
        for ax, gene in zip(axes, ("MS4A1", "CD19")):
            sub = traj_df[traj_df["target_gene"] == gene]
            for pid, pdf in sub.groupby("patient_id"):
                pts = [(0, 0.0)]
                for tp, x in [("6h", 6), ("24h", 24)]:
                    r = pdf[pdf["time_point"] == tp]
                    if not r.empty:
                        pts.append((x, float(r["delta_log2_vs_0h"].iloc[0])))
                if len(pts) >= 2:
                    xs, ys = zip(*pts)
                    ax.plot(xs, ys, color="#4C72B0" if gene == "MS4A1" else "#8172B3", alpha=0.35, lw=1.0)
            meds = [(0, 0.0)]
            for tp, x in [("6h", 6), ("24h", 24)]:
                r = sub[sub["time_point"] == tp]
                if not r.empty:
                    meds.append((x, float(r["delta_log2_vs_0h"].median())))
            mx, my = zip(*meds)
            ax.plot(mx, my, color="#C44E52", lw=2.5, marker="o", label="Patient median")
            ax.axhline(0, color="gray", lw=0.8, ls="--")
            ax.set_xticks([0, 6, 24])
            ax.set_xticklabels(["0 h", "6 h", "24 h"])
            ax.set_title(f"GSE73578 Primary B-ALL GC: {gene}\n(n={sub['patient_id'].nunique()} paired patients; RNA ONLY)", fontsize=9.5)
            ax.set_xlabel("Time after glucocorticoid initiation")
            if gene == "MS4A1":
                ax.set_ylabel("Paired delta log2 RMA vs 0 h")
            ax.legend(fontsize=8, frameon=False)
            _style_ax(ax)
        fig.tight_layout()
        p = fig_dir / "fig3_gse73578_patient_gc_trajectories.png"
        fig.savefig(p, dpi=150)
        plt.close(fig)
        saved.append(p.name)

    # Fig 4: GSE153697 FACS-sorted hash.ID antigen-zero fractions (n=1 patient, dropout caveat!)
    if not sc_co_df.empty:
        hsub = sc_co_df[sc_co_df["grouping_type"] == "FACS_HASH_POPULATION"].sort_values("group_name")
        if not hsub.empty:
            fig, ax = plt.subplots(figsize=(8.8, 4.8))
            x = np.arange(len(hsub))
            w = 0.25
            ax.bar(x - w, hsub["pct_cd19_zero"], w, label="CD19 RNA = 0", color="#4C72B0")
            ax.bar(x, hsub["pct_cd22_zero"], w, label="CD22 RNA = 0", color="#DD8452")
            ax.bar(x + w, hsub["pct_double_zero_19_22"], w, label="CD19=0 & CD22=0", color="#C44E52")
            labels = [f"{r.group_name}\n(n={r.n_cells} cells)" for r in hsub.itertuples()]
            ax.set_xticks(x)
            ax.set_xticklabels(labels, fontsize=8.5)
            ax.set_ylabel("% cells with zero scRNA counts\n(dropout inflates % == 0; NOT surface %!)")
            ax.set_ylim(0, 108)
            ax.set_title("GSE153697 Pre/Post-CART19 Sorted Populations (n=1 Patient — Zero RNA != Bio-Negative Surface)", fontsize=9.8)
            ax.legend(fontsize=8.2, frameon=False)
            _style_ax(ax)
            fig.tight_layout()
            p = fig_dir / "fig4_gse153697_hash_escape_dropout_caveat.png"
            fig.savefig(p, dpi=150)
            plt.close(fig)
            saved.append(p.name)

    # Fig 5: Panobinostat MS4A1 Probeset Forest Plot (GSE78234) + LOCO Sensitivity
    if not probe_df.empty:
        ms_prb = probe_df[probe_df["target_gene"] == "MS4A1"].copy()
        if not ms_prb.empty:
            ms_prb["lbl"] = ms_prb["cell_line"] + " | " + ms_prb["probe_id"]
            ms_prb = ms_prb.sort_values("effect_log2")
            fig, ax = plt.subplots(figsize=(8.6, max(4.2, 0.36 * len(ms_prb))))
            y = np.arange(len(ms_prb))
            colors = ["#C44E52" if "KOPN" in cl else "#4C72B0" for cl in ms_prb["cell_line"]]
            for i, r in enumerate(ms_prb.itertuples()):
                ax.errorbar(r.effect_log2, i, xerr=[[r.effect_log2 - r.ci95_low], [r.ci95_high - r.effect_log2]], fmt="o", color=colors[i], capsize=3, ms=5.5)
            ax.axvline(0, color="gray", lw=0.8, ls="--")
            ax.set_yticks(y)
            ax.set_yticklabels(ms_prb["lbl"], fontsize=8)
            ax.set_xlabel("Panobinostat vs Ctrl delta log2 RMA (95% CI, GSE78234)")
            ax.set_title("GSE78234 MS4A1 Probeset-Level Forest Plot: KOPN-8 (red) Drives Entire Signal", fontsize=9.8)
            _style_ax(ax)
            fig.tight_layout()
            p = fig_dir / "fig5_panobinostat_ms4a1_probeset_forest.png"
            fig.savefig(p, dpi=150)
            plt.close(fig)
            saved.append(p.name)

    # Fig 6: Expanded 10-Antigen Normal-Tissue Safety Profile (GTEx Non-Lymphoid + HPA Myeloid DC RNA)
    if not safety_df.empty:
        fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.5), sharey=True)
        sdf = safety_df.copy()
        y = np.arange(len(sdf))
        g_raw = pd.to_numeric(sdf["gtex_non_lymphoid_ge10_tpm_of_51"], errors="coerce")
        m_raw = pd.to_numeric(sdf["hpa_myeloid_dc_max_ntpm"], errors="coerce")
        g_vals = g_raw.fillna(0.0)
        m_vals = m_raw.fillna(0.0)

        axes[0].barh(y, g_vals, color=["#C44E52" if (pd.notna(gv) and gv >= 10) else "#4C72B0" for gv in g_raw])
        for i, gv in enumerate(g_raw):
            if pd.isna(gv):
                axes[0].text(0.6, i, "N/A (not in GTEx table)", va="center", ha="left", fontsize=7.2, color="#555555", style="italic")
        axes[0].set_yticks(y)
        axes[0].set_yticklabels(sdf["gene_symbol"], fontsize=8.8)
        axes[0].set_xlim(0, max(40.0, float(g_vals.max()) * 1.12))
        axes[0].set_xlabel("GTEx v8 non-lymphoid tissues >=10 TPM (of 51)")
        axes[0].set_title("Non-Lymphoid Normal-Tissue RNA Breadth", fontsize=9.5)
        _style_ax(axes[0])

        axes[1].barh(y, m_vals, color=["#C44E52" if g == "CD33" else "#55A868" for g in sdf["gene_symbol"]])
        for i, mv in enumerate(m_raw):
            if pd.isna(mv):
                axes[1].text(3.0, i, "N/A (not in local HPA myeloid)", va="center", ha="left", fontsize=7.2, color="#555555", style="italic")
        axes[1].set_xlim(0, max(230.0, float(m_vals.max()) * 1.1))
        axes[1].set_xlabel("HPA max myeloid/DC RNA (nTPM)")
        axes[1].set_title("Myeloid / DC Expression (CD33 Priority Risk!)", fontsize=9.5)
        _style_ax(axes[1])

        fig.suptitle("Phase 49 Normal-Tissue Safety Context (RNA Only — NOT Proven Surface Protein or Clinical Toxicity)", fontsize=10.2)
        fig.tight_layout(rect=[0, 0, 1, 0.94])
        p = fig_dir / "fig6_expanded_10antigen_safety_rna.png"
        fig.savefig(p, dpi=150)
        plt.close(fig)
        saved.append(p.name)

    return saved
