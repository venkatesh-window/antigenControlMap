"""Phase 15 two-route drug validation, Monte Carlo random baseline & leave-one-out ablations."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from config.settings import AppSettings, get_settings


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _route2_score(
    row: pd.Series,
    *,
    w_reg: float = 0.55,
    w_safe: float = 0.25,
    w_exp: float = 0.15,
    w_pen: float = 0.30,
    use_chembl_moa: bool = True,
    use_safety: bool = True,
    use_sec_penalty: bool = True,
    use_exp_bonus: bool = True,
    cap: float = 0.50,
) -> float:
    reg = row.get("regulator_drug_route_score")
    if pd.isna(reg):
        return np.nan
    eff_reg = float(reg)
    if not use_chembl_moa:
        # Collapse ChEMBL-derived MoA differentiation to uniform neutral hypothesis score 0.25
        eff_reg = 0.25
    safe = float(row["normal_tissue_safety_score"]) if (use_safety and pd.notna(row.get("normal_tissue_safety_score"))) else 0.30
    sec = float(row["secondary_antigen_risk_score"]) if (use_sec_penalty and pd.notna(row.get("secondary_antigen_risk_score"))) else 0.0
    lfc = row.get("ball_cd19_rna_lfc")
    fdr = row.get("ball_cd19_fdr")
    exp_b = (w_exp if (use_exp_bonus and pd.notna(lfc) and float(lfc) > 0.0 and pd.notna(fdr) and float(fdr) < 0.05) else 0.0)
    raw = w_reg * eff_reg + (w_safe * safe if use_safety else 0.0) + exp_b - w_pen * sec
    return round(max(0.0, min(cap, raw)), 4)


def run_monte_carlo_random_baseline(
    n_items: int,
    target_indices: list[int],
    *,
    n_draws: int = 10000,
    seeds: tuple[int, ...] = (42, 123, 2026),
) -> dict[str, Any]:
    """Compute exact-style Monte Carlo random Top-5 and Top-10 hit rates & empirical p-values."""
    k_tgt = len(target_indices)
    if n_items == 0 or k_tgt == 0:
        return {"n_items": n_items, "k_targets": k_tgt, "status": "empty"}
    tgt_set = set(target_indices)
    obs_top5 = sum(1 for i in tgt_set if i < 5)
    obs_top10 = sum(1 for i in tgt_set if i < 10)
    per_seed = {}
    all_t5, all_t10 = [], []
    for sd in seeds:
        rng = np.random.default_rng(sd)
        t5 = np.empty(n_draws, dtype=int)
        t10 = np.empty(n_draws, dtype=int)
        for d in range(n_draws):
            perm = rng.choice(n_items, size=min(10, n_items), replace=False)
            t5[d] = sum(1 for x in perm[:5] if int(x) in tgt_set)
            t10[d] = sum(1 for x in perm if int(x) in tgt_set)
        per_seed[f"seed_{sd}"] = {
            "mean_top5_hits": round(float(t5.mean()), 4),
            "mean_top10_hits": round(float(t10.mean()), 4),
            "p_top5_ge_obs": round(float(np.mean(t5 >= obs_top5)), 4),
            "p_top10_ge_obs": round(float(np.mean(t10 >= obs_top10)), 4),
        }
        all_t5.append(t5)
        all_t10.append(t10)
    cat5 = np.concatenate(all_t5)
    cat10 = np.concatenate(all_t10)
    return {
        "n_items": n_items,
        "k_targets": k_tgt,
        "n_draws_per_seed": n_draws,
        "total_draws": int(len(cat5)),
        "observed_top5_hits": obs_top5,
        "observed_top10_hits": obs_top10,
        "random_mean_top5_hits": round(float(cat5.mean()), 4),
        "random_top5_ci95": [round(float(np.percentile(cat5, 2.5)), 2), round(float(np.percentile(cat5, 97.5)), 2)],
        "random_mean_top10_hits": round(float(cat10.mean()), 4),
        "random_top10_ci95": [round(float(np.percentile(cat10, 2.5)), 2), round(float(np.percentile(cat10, 97.5)), 2)],
        "empirical_p_top5_ge_obs": round(float(np.mean(cat5 >= obs_top5)), 4),
        "empirical_p_top10_ge_obs": round(float(np.mean(cat10 >= obs_top10)), 4),
        "expected_hypergeom_top5": round(k_tgt * min(5, n_items) / n_items, 4),
        "expected_hypergeom_top10": round(k_tgt * min(10, n_items) / n_items, 4),
        "per_seed": per_seed,
    }


def run_phase15_drug_route_comparison(settings: AppSettings | None = None) -> dict[str, Any]:
    """Compare Route 1 (CellGemma NOT EXECUTED + empirical RNA), Route 2 (85 drugs), random MC & ablations."""
    cfg = settings or get_settings()
    out_dir = cfg.reports_dir / "phase15"
    out_dir.mkdir(parents=True, exist_ok=True)

    d14_p = cfg.reports_dir / "phase14" / "phase14_two_route_drug_ranking.csv"
    reg_p = cfg.reports_dir / "phase14" / "phase14_regulator_ranking.csv"
    ab_p = cfg.reports_dir / "phase14" / "antigenbench.csv"
    d14 = pd.read_csv(d14_p) if d14_p.exists() else pd.DataFrame()
    reg_df = pd.read_csv(reg_p) if reg_p.exists() else pd.DataFrame()
    ab_df = pd.read_csv(ab_p) if ab_p.exists() else pd.DataFrame()

    if d14.empty:
        return {"error": "Missing phase14_two_route_drug_ranking.csv"}

    # 1. Unified Route 1 vs Route 2 comparison table (all 85 compounds)
    comp_rows = []
    for _, r in d14.iterrows():
        has_emp_ball = pd.notna(r.get("ball_cd19_rna_lfc"))
        emp_sig = bool(has_emp_ball and pd.notna(r.get("ball_cd19_fdr")) and float(r["ball_cd19_fdr"]) < 0.05 and float(r["ball_cd19_rna_lfc"]) > 0)
        comp_rows.append({
            "phase14_drug_rank": int(r["phase14_drug_rank"]),
            "compound_name": r["compound_name"],
            "target_gene": r["target_gene"],
            "chembl_id": r.get("chembl_id"),
            "chembl_action_types": r.get("chembl_action_types"),
            "route1_cellgemma_status": "NOT EXECUTED",
            "route1_cellgemma_direct_score": np.nan,
            "route1_empirical_ball_cohort": r.get("ball_cohort_tested"),
            "route1_empirical_cd19_rna_lfc": r.get("ball_cd19_rna_lfc"),
            "route1_empirical_cd19_bh_fdr": r.get("ball_cd19_fdr"),
            "route1_empirical_sig_cd19_rescue": emp_sig,
            "route2_regulator_drug_score": r.get("regulator_drug_route_score"),
            "route2_overall_confidence": r.get("overall_confidence_0_to_1"),
            "two_route_agreement_tier": r.get("two_route_agreement_tier"),
            "secondary_antigen_risk_class": r.get("secondary_antigen_risk_class"),
            "validated_cd19_treatment": False,
        })
    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(out_dir / "phase15_drug_route_comparison.csv", index=False)

    # 2. Monte Carlo random baselines (separating Grade A verified regulators vs Grade C drug hypotheses!)
    drug_names = d14["compound_name"].astype(str).str.upper().tolist()
    bench_drugs_grade_c = ["PEVONEDISTAT", "IBRUTINIB", "INGENOL MEBUTATE"]
    d_idx = [drug_names.index(x) for x in bench_drugs_grade_c if x in drug_names]
    mc_drugs = run_monte_carlo_random_baseline(len(d14), d_idx, n_draws=10000, seeds=(42, 123, 2026))

    reg_names = reg_df["gene_symbol"].astype(str).str.upper().tolist() if not reg_df.empty else []
    r_idx_all = [reg_names.index(x) for x in ("NUDT21", "ZNF143", "CUL1", "CD81", "BTK") if x in reg_names]
    r_idx_grade_a = [reg_names.index(x) for x in ("NUDT21", "ZNF143") if x in reg_names]
    mc_regs_all = run_monte_carlo_random_baseline(len(reg_df), r_idx_all, n_draws=10000, seeds=(42, 123, 2026))
    mc_regs_grade_a = run_monte_carlo_random_baseline(len(reg_df), r_idx_grade_a, n_draws=10000, seeds=(42, 123, 2026))

    # 3. Route 2 drug leave-one-component-out ablations (85 compounds)
    base_scores = pd.to_numeric(d14["overall_confidence_0_to_1"], errors="coerce")
    base_ranks = base_scores.rank(ascending=False, na_option="bottom")
    drug_ablation_specs = [
        ("full_route2_baseline", {}),
        ("ablate_chembl_moa_differentiation", {"use_chembl_moa": False}),
        ("ablate_normal_tissue_safety", {"use_safety": False}),
        ("ablate_secondary_antigen_penalty", {"use_sec_penalty": False}),
        ("ablate_empirical_exp_bonus", {"use_exp_bonus": False}),
        ("equal_weights_reg_safety", {"w_reg": 0.40, "w_safe": 0.40}),
        ("safety_heavy_weights", {"w_reg": 0.30, "w_safe": 0.50}),
    ]
    abl_rows: list[dict[str, Any]] = []
    for name, kw in drug_ablation_specs:
        sc = pd.Series([_route2_score(r, **kw) for _, r in d14.iterrows()], index=d14.index, dtype=float)
        rk = sc.rank(ascending=False, na_option="bottom", method="min")
        rho = float(spearmanr(base_ranks, rk).statistic)
        t5 = sum(1 for i in d_idx if rk.iloc[i] <= 5)
        t10 = sum(1 for i in d_idx if rk.iloc[i] <= 10)
        top3 = d14.assign(_s=sc).sort_values(["_s", "phase14_drug_rank"], ascending=[False, True], na_position="last").head(3)["compound_name"].tolist()
        abl_rows.append({
            "entity": "drug_route2_85",
            "ablation": name,
            "spearman_rho_vs_full": round(rho, 4),
            "bench_top5_hits": f"{t5}/{len(d_idx)}",
            "bench_top10_hits": f"{t10}/{len(d_idx)}",
            "ibru_rank": int(rk.iloc[drug_names.index("IBRUTINIB")]) if "IBRUTINIB" in drug_names else None,
            "pevo_rank": int(rk.iloc[drug_names.index("PEVONEDISTAT")]) if "PEVONEDISTAT" in drug_names else None,
            "ingenol_rank": int(rk.iloc[drug_names.index("INGENOL MEBUTATE")]) if "INGENOL MEBUTATE" in drug_names else None,
            "top3_compounds": "; ".join(top3),
        })

    # Also add Six-Pillar regulator leave-one-pillar-out ablation table (21 regulators)
    if not reg_df.empty:
        pcols = ["p1_mechanism", "p2_regulator", "p3_protein", "p4_safety", "p5_escape", "p6_validation"]
        pw = np.array([0.15, 0.25, 0.15, 0.20, 0.10, 0.15])
        base_r = reg_df["phase14_index"].rank(ascending=False, method="min")
        for i, drop_c in enumerate(["none"] + pcols):
            mask = np.ones(6, dtype=bool)
            if i > 0:
                mask[i - 1] = False
            wsub = pw[mask] / pw[mask].sum()
            sc = np.array([min(0.70, float(np.sum(wsub * np.array([row[c] for c in pcols])[mask]))) for _, row in reg_df.iterrows()])
            rk = pd.Series(sc).rank(ascending=False, method="min")
            rho = float(spearmanr(base_r, rk).statistic)
            t5_all = sum(1 for idx in r_idx_all if rk.iloc[idx] <= 5)
            t10_all = sum(1 for idx in r_idx_all if rk.iloc[idx] <= 10)
            t5_ga = sum(1 for idx in r_idx_grade_a if rk.iloc[idx] <= 5)
            top3 = reg_df.assign(_s=sc).sort_values(["_s", "phase14_rank"], ascending=[False, True]).head(3)["gene_symbol"].tolist()
            abl_rows.append({
                "entity": "regulator_6pillar_21",
                "ablation": "full_6pillar" if drop_c == "none" else f"drop_{drop_c}",
                "spearman_rho_vs_full": round(rho, 4),
                "bench_top5_hits": f"{t5_all}/{len(r_idx_all)} (GradeA {t5_ga}/{len(r_idx_grade_a)})",
                "bench_top10_hits": f"{t10_all}/{len(r_idx_all)}",
                "ibru_rank": None,
                "pevo_rank": None,
                "ingenol_rank": None,
                "top3_compounds": "; ".join(top3),
            })

    abl_df = pd.DataFrame(abl_rows)
    abl_df.to_csv(out_dir / "phase15_drug_ablation_study.csv", index=False)

    mc_payload = {
        "generated_at_utc": _utc_now(),
        "route1_cellgemma_status": "NOT EXECUTED",
        "route1_empirical_ball_sig_cd19_rescue_count": int(comp_df["route1_empirical_sig_cd19_rescue"].sum()),
        "route2_tier_counts": d14["two_route_agreement_tier"].value_counts().to_dict(),
        "mc_drugs_grade_c_85": mc_drugs,
        "mc_regulators_all5_21": mc_regs_all,
        "mc_regulators_grade_a_2_21": mc_regs_grade_a,
        "important_caveat": (
            "Drug benchmark hits (IBRUTINIB, PEVONEDISTAT, INGENOL MEBUTATE) are Grade-C mechanistic hypotheses — "
            "NOT validated CD19-restoring drugs. Their elevated Route 2 ranks reflect ChEMBL MoA annotation completeness "
            "(circularity risk demonstrated by ablate_chembl_moa_differentiation!)."
        ),
        "antigenbench_records": int(len(ab_df)),
    }
    (out_dir / "phase15_random_baseline_mc.json").write_text(json.dumps(mc_payload, indent=2) + "\n", encoding="utf-8")
    return mc_payload


if __name__ == "__main__":
    print(json.dumps(run_phase15_drug_route_comparison(), indent=2))
