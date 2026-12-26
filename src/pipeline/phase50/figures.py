"""Phase 50 real-data publication figures (zero fabricated flow/CAR-T results)."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _clean_ax(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=8.5)


def generate_phase50_figures(
    fig_dir: Path,
    *,
    rna_prot_df: pd.DataFrame,
    collateral_df: pd.DataFrame,
    decisions_df: pd.DataFrame,
) -> list[str]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    saved: list[str] = []

    # Fig 1: Real GSE302493 Baseline scRNA vs BD AbSeq Surface Detection (21,522 cells, n=1 PDLTC)
    ab = rna_prot_df[rna_prot_df["dataset_id"] == "GSE302493"].copy()
    if not ab.empty:
        ab["lbl"] = ab["feature_or_clone"].str.split("|").str[0]
        ab = ab.dropna(subset=["rna_pct_pos_or_level", "protein_pct_pos_or_level"])
        fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6))
        x = np.arange(len(ab))
        w = 0.36
        axes[0].bar(x - w / 2, ab["rna_pct_pos_or_level"], w, color="#4C72B0", label="scRNA WTA % > 0")
        axes[0].bar(x + w / 2, ab["protein_pct_pos_or_level"], w, color="#C44E52", label="BD AbSeq Surface % > 0")
        axes[0].set_xticks(x)
        axes[0].set_xticklabels(ab["lbl"], rotation=25, ha="right", fontsize=8)
        axes[0].set_ylabel("% cells detected (>0 mols)")
        axes[0].set_ylim(0, 112)
        axes[0].set_title("GSE302493 Baseline RNA vs Surface AbSeq\n(n=1 PDLTC, 21,522 cells; NOT Post-Drug!)", fontsize=9.4)
        axes[0].legend(fontsize=8, frameon=False)
        _clean_ax(axes[0])

        rhos = ab["rna_vs_protein_spearman_rho"].fillna(0.0)
        axes[1].barh(x, rhos, color="#55A868")
        axes[1].set_yticks(x)
        axes[1].set_yticklabels(ab["lbl"], fontsize=8)
        axes[1].set_xlabel("Single-cell paired Spearman rho (RNA vs AbSeq)")
        axes[1].axvline(0, color="gray", lw=0.8, ls="--")
        axes[1].set_xlim(-0.05, 0.50)
        axes[1].set_title("Per-Cell RNA-Surface Correlation\n(Weak-to-moderate rho: RNA != Surface Protein)", fontsize=9.4)
        _clean_ax(axes[1])

        fig.tight_layout()
        p = fig_dir / "fig1_phase50_real_rna_vs_abseq_decoupling.png"
        fig.savefig(p, dpi=150)
        plt.close(fig)
        saved.append(p.name)

    # Fig 2: Collateral Antigen vs B-Cell Identity Tradeoff (CD22 delta vs PAX5 / CD19 delta across real HDACi arms!)
    if not collateral_df.empty:
        sub = collateral_df.dropna(subset=["CD22", "PAX5"]).copy()
        if not sub.empty:
            fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6))
            for ax, xcol, xlabel in [
                (axes[0], "PAX5", "PAX5 delta log2 FC (B-cell identity)"),
                (axes[1], "CD19", "CD19 delta log2 FC (primary CAR-T antigen)"),
            ]:
                ss = sub.dropna(subset=[xcol])
                for idx_pt, r in enumerate(ss.itertuples()):
                    col = "#55A868" if r.hdaci_class == "CLASS_I_SELECTIVE" else "#C44E52"
                    mk = "o" if "n=1" not in str(r.replicates) else "X"
                    xv = float(getattr(r, xcol))
                    yv = float(r.CD22)
                    ax.scatter([xv], [yv], s=65 if mk == "o" else 80, color=col, marker=mk, edgecolor="black", linewidth=0.5, zorder=4)
                    d_s = str(r.drug)[:5].replace("ROMID", "Rom").replace("Entin", "Ent").replace("Givin", "Giv").replace("Panob", "Pano").replace("PANOB", "Pano").replace("Vorin", "Vor").replace("VORIN", "Vor")
                    m_s = str(r.model).replace("NALM6_WT (ROM+AraC)", "N6W+A").replace("NALM6_WT", "N6W").replace("NALM6_TP53KO", "N6KO").replace("RCH-ACV_TP53KO", "RCH").replace("5_CRLF2r_PDXs", "PDX5").replace("RS4;11_bortezomib_resistant", "RS4r").replace("SEM_bortezomib_resistant", "SEMr").replace("3_primary_ALL_pairs", "1oALL").replace("TOM-1", "TOM1").replace("NALM6", "N6")
                    lbl = f"{d_s}:{m_s}"
                    # Spread crowded labels cleanly
                    offsets = {
                        "Ent:N6": (-34, 6),
                        "ROM+A:N6W": (-48, 8),
                        "Rom:N6W": (6, 7),
                        "Rom:N6KO": (-48, -10),
                        "Pano:TOM1": (6, -9),
                        "Rom:RCH": (-38, -10),
                        "Giv:PDX5": (6, 6),
                        "Pano:SEMr": (-48, -10),
                        "Vor:SEMr": (6, 4),
                        "Pano:RS4r": (8, 5),
                        "Vor:RS4r": (8, -9),
                        "Vor:1oALL": (-44, -8),
                    }
                    off = offsets.get(lbl, (5, 4 if idx_pt % 2 == 0 else -9))
                    ax.annotate(lbl, (xv, yv), xytext=off, textcoords="offset points", fontsize=6.6, fontweight="bold" if "Ent" in lbl else "normal")
                ax.axhline(0.585, color="#4C72B0", lw=0.8, ls=":", label="CD22 >= +0.585 target")
                ax.axvline(-0.5, color="#C44E52", lw=0.8, ls=":", label=f"{xcol} <= -0.5 warning")
                ax.axhline(0, color="gray", lw=0.7, ls="--")
                ax.axvline(0, color="gray", lw=0.7, ls="--")
                ax.set_xlabel(xlabel)
                ax.set_ylabel("CD22 delta log2 FC")
                ax.set_title(f"CD22 Gain vs {xcol} Collateral Risk\n(Green=Class-I, Red=Pan-HDACi, X=n=1 exp.)", fontsize=9.2)
                ax.legend(fontsize=7.3, frameon=False, loc="upper left")
                _clean_ax(ax)
            fig.tight_layout()
            p = fig_dir / "fig2_phase50_collateral_identity_tradeoff.png"
            fig.savefig(p, dpi=150)
            plt.close(fig)
            saved.append(p.name)

    # Fig 3: Phase 50 L0-L7 Readiness Gap Chart (Truthful Current State — ZERO L4-L7 Data Yet!)
    if not decisions_df.empty:
        fig, ax = plt.subplots(figsize=(9.2, 4.2))
        y = np.arange(len(decisions_df))
        lvls = [int(str(c)[1]) for c in decisions_df["evidence_level_code"]]
        colors = [{"GO": "#55A868", "HOLD": "#DD8452", "NO-GO": "#C44E52"}.get(d, "#4C72B0") for d in decisions_df["decision"]]
        ax.barh(y, [max(0.15, v) for v in lvls], color=colors, edgecolor="black", linewidth=0.5)
        for i, v in enumerate(lvls):
            ax.text(max(0.15, v) + 0.1, i, f"L{v} | {decisions_df.iloc[i]['decision']} (Surface/CAR-T: AWAITING DATA)", va="center", fontsize=7.6)
        ax.axvline(4.0, color="#C44E52", lw=1.2, ls="--", label="L4: Post-tx surface protein threshold")
        ax.axvline(6.0, color="#4C72B0", lw=1.2, ls="--", label="L6: Functional CAR-T threshold")
        ax.set_yticks(y)
        ax.set_yticklabels([f"{r.drug.split()[0]} -> {r.target_antigen}" for r in decisions_df.itertuples()], fontsize=8.8)
        ax.set_xlim(0, 7.6)
        ax.set_xticks(range(8))
        ax.set_xticklabels([f"L{i}" for i in range(8)])
        ax.set_xlabel("Phase 50 Evidence Level (L0=DB ... L4=Surface ... L5=Washout ... L6=CAR-T ... L7=Repl.)")
        ax.set_title("Phase 50 Priority Candidates: Current Evidence Ceiling vs Experimental Proof Required", fontsize=9.8)
        ax.legend(fontsize=7.8, frameon=False, loc="lower right")
        _clean_ax(ax)
        fig.tight_layout()
        p = fig_dir / "fig3_phase50_l0_l7_readiness_gap.png"
        fig.savefig(p, dpi=150)
        plt.close(fig)
        saved.append(p.name)

    return saved
