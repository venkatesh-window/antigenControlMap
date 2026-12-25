"""Pre-registered Phase 37 statistical analysis engine aligned with Phase 36 SAP.

Design rules:
- Strictly separates cell lines (never pools KOPN-8/NALM6/REH/SEM into one omnibus p-value).
- Uses paired t-test ONLY when genuine ``pairing_id`` links biological replicates across arms.
- Always reports Welch's t-test and exact Wilcoxon signed-rank sensitivity checks alongside paired tests.
- Never treats technical replicates as biological replicates or missing values as zero.
- Never switches statistical tests post hoc to chase significance.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.formula.api import mixedlm
from statsmodels.stats.multitest import multipletests

from .qc import QCBundle
from .schemas import MIN_BIO_REPS_FOR_TEST, PRIMARY_TARGET_ANTIGENS


@dataclass
class StatsBundle:
    """Strictly separated statistical tables across Tiers A–D."""

    rna_stats: pd.DataFrame
    surface_stats: pd.DataFrame
    cell_health_summary: pd.DataFrame
    cart_stats: pd.DataFrame
    assumptions_and_notes: list[str] = field(default_factory=list)


def _hedges_gz(diffs: np.ndarray) -> float:
    n = len(diffs)
    if n < 2:
        return float("nan")
    sd = float(np.std(diffs, ddof=1))
    if sd == 0.0:
        return float("nan")
    dz = float(np.mean(diffs)) / sd
    j_corr = 1.0 - (3.0 / (4.0 * (n - 1) - 1.0)) if n > 2 else 1.0
    return dz * j_corr


def _safe_mean_ci(vals: np.ndarray, confidence: float = 0.95) -> tuple[float, float]:
    n = len(vals)
    if n < 2:
        return float("nan"), float("nan")
    mean = float(np.mean(vals))
    se = float(np.std(vals, ddof=1)) / np.sqrt(n)
    if se == 0.0:
        return mean, mean
    tcrit = float(stats.t.ppf((1.0 + confidence) / 2.0, df=n - 1))
    return mean - tcrit * se, mean + tcrit * se


def _welch_ci(trt: np.ndarray, veh: np.ndarray, confidence: float = 0.95) -> tuple[float, float]:
    n1, n2 = len(trt), len(veh)
    if n1 < 2 or n2 < 2:
        return float("nan"), float("nan")
    v1 = float(np.var(trt, ddof=1))
    v2 = float(np.var(veh, ddof=1))
    se2 = v1 / n1 + v2 / n2
    diff = float(np.mean(trt) - np.mean(veh))
    if se2 == 0.0:
        return diff, diff
    denom = ((v1 / n1) ** 2) / (n1 - 1) + ((v2 / n2) ** 2) / (n2 - 1)
    df = (se2 ** 2) / denom if denom > 0 else float(n1 + n2 - 2)
    tcrit = float(stats.t.ppf((1.0 + confidence) / 2.0, df=df))
    se = np.sqrt(se2)
    return diff - tcrit * se, diff + tcrit * se


def _run_two_arm_contrast(
    trt_df: pd.DataFrame,
    veh_df: pd.DataFrame,
    value_col: str,
    *,
    invert_diff: bool = False,
) -> dict[str, Any]:
    """Run paired t (if genuinely paired n>=3) or Welch t (if unpaired), plus sensitivity checks."""
    trt_clean = trt_df.dropna(subset=[value_col]).copy()
    veh_clean = veh_df.dropna(subset=[value_col]).copy()
    notes: list[str] = []

    # Collapse strictly by unique (bio_rep_id, pairing_id) in case multiple rows remain
    trt_grp = trt_clean.groupby(["bio_rep_id", "pairing_id"], as_index=False)[value_col].mean()
    veh_grp = veh_clean.groupby(["bio_rep_id", "pairing_id"], as_index=False)[value_col].mean()

    n_trt = int(trt_grp["bio_rep_id"].nunique())
    n_veh = int(veh_grp["bio_rep_id"].nunique())
    trt_vals = trt_grp[value_col].to_numpy(dtype=float)
    veh_vals = veh_grp[value_col].to_numpy(dtype=float)

    veh_by_pair = veh_grp.groupby("pairing_id")[value_col].mean().to_dict()
    trt_by_pair = trt_grp.groupby("pairing_id")[value_col].mean().to_dict()
    shared_pairs = sorted(set(veh_by_pair) & set(trt_by_pair))
    n_pairs = len(shared_pairs)

    sign = -1.0 if invert_diff else 1.0
    out: dict[str, Any] = {
        "n_treated_bio_reps": n_trt,
        "n_vehicle_bio_reps": n_veh,
        "n_genuine_pairs": n_pairs,
        "mean_treated": float(np.mean(trt_vals)) if len(trt_vals) else float("nan"),
        "sd_treated": float(np.std(trt_vals, ddof=1)) if len(trt_vals) >= 2 else float("nan"),
        "mean_vehicle": float(np.mean(veh_vals)) if len(veh_vals) else float("nan"),
        "sd_vehicle": float(np.std(veh_vals, ddof=1)) if len(veh_vals) >= 2 else float("nan"),
        "diff_treated_minus_veh": float("nan"),
        "ci95_low": float("nan"),
        "ci95_high": float("nan"),
        "hedges_gz": float("nan"),
        "primary_test": "INSUFFICIENT_SAMPLE_SIZE",
        "stat_primary": float("nan"),
        "p_primary": float("nan"),
        "p_paired_t": float("nan"),
        "p_welch_t": float("nan"),
        "p_wilcoxon_exact": float("nan"),
        "assumptions_note": "",
    }

    if n_pairs >= MIN_BIO_REPS_FOR_TEST:
        x_t = np.array([trt_by_pair[k] for k in shared_pairs], dtype=float)
        x_v = np.array([veh_by_pair[k] for k in shared_pairs], dtype=float)
        diffs = sign * (x_t - x_v)
        out["diff_treated_minus_veh"] = float(np.mean(diffs))
        lo, hi = _safe_mean_ci(diffs)
        out["ci95_low"], out["ci95_high"] = lo, hi
        out["hedges_gz"] = _hedges_gz(diffs)
        out["primary_test"] = "paired_t_two_sided"

        if np.allclose(diffs, 0.0):
            out["stat_primary"] = 0.0
            out["p_paired_t"] = 1.0
            out["p_wilcoxon_exact"] = 1.0
            notes.append("ZERO_VARIANCE_ZERO_DIFF")
        elif float(np.std(diffs, ddof=1)) == 0.0:
            out["stat_primary"] = float("inf") if float(np.mean(diffs)) > 0 else float("-inf")
            out["p_paired_t"] = 0.0
            w_res = stats.wilcoxon(diffs, method="exact")
            out["p_wilcoxon_exact"] = float(w_res.pvalue)
            notes.append("ZERO_VARIANCE_CONSTANT_SHIFT")
        else:
            t_res = stats.ttest_rel(x_t, x_v)
            out["stat_primary"] = float(sign * t_res.statistic)
            out["p_paired_t"] = float(t_res.pvalue)
            w_res = stats.wilcoxon(diffs, method="exact")
            out["p_wilcoxon_exact"] = float(w_res.pvalue)
        out["p_primary"] = out["p_paired_t"]

        # Unpaired Welch sensitivity check (never replaces primary!)
        if n_trt >= 2 and n_veh >= 2:
            if np.allclose(trt_vals, veh_vals[0] if len(veh_vals) else 0.0) and np.std(veh_vals) == 0.0:
                out["p_welch_t"] = 1.0
            else:
                wt = stats.ttest_ind(trt_vals, veh_vals, equal_var=False)
                out["p_welch_t"] = float(wt.pvalue)
        if n_pairs == 4:
            notes.append("EXACT_WILCOXON_MIN_P_AT_N4_IS_0_125")
        if n_pairs == 3:
            notes.append("EXACT_WILCOXON_MIN_P_AT_N3_IS_0_250")

    elif n_trt >= MIN_BIO_REPS_FOR_TEST and n_veh >= MIN_BIO_REPS_FOR_TEST:
        notes.append("NO_GENUINE_PAIRING_USING_WELCH_UNPAIRED")
        out["primary_test"] = "welch_t_two_sided_unpaired"
        diff_mean = sign * float(np.mean(trt_vals) - np.mean(veh_vals))
        out["diff_treated_minus_veh"] = diff_mean
        lo, hi = _welch_ci(sign * trt_vals, sign * veh_vals)
        out["ci95_low"], out["ci95_high"] = lo, hi
        if np.std(trt_vals, ddof=1) == 0.0 and np.std(veh_vals, ddof=1) == 0.0:
            out["stat_primary"] = 0.0 if diff_mean == 0.0 else float("inf")
            out["p_welch_t"] = 1.0 if diff_mean == 0.0 else 0.0
            notes.append("ZERO_VARIANCE_CONSTANT_SERIES")
        else:
            wt = stats.ttest_ind(trt_vals, veh_vals, equal_var=False)
            out["stat_primary"] = float(sign * wt.statistic)
            out["p_welch_t"] = float(wt.pvalue)
        out["p_primary"] = out["p_welch_t"]
    else:
        notes.append(f"INSUFFICIENT_N_LT_{MIN_BIO_REPS_FOR_TEST}")
        if len(trt_vals) and len(veh_vals):
            out["diff_treated_minus_veh"] = sign * float(np.mean(trt_vals) - np.mean(veh_vals))

    out["assumptions_note"] = ";".join(notes)
    return out


def _apply_mtc(df: pd.DataFrame, family_col: str, target_col: str) -> pd.DataFrame:
    """Apply Benjamini-Hochberg FDR across each family and Holm across co-primary antigens."""
    if df.empty:
        df["q_bh_fdr"] = pd.Series(dtype=float)
        df["p_holm_coprimary"] = pd.Series(dtype=float)
        df["mtc_family_size"] = pd.Series(dtype=int)
        return df

    df = df.copy()
    df["q_bh_fdr"] = float("nan")
    df["p_holm_coprimary"] = float("nan")
    df["mtc_family_size"] = 0

    for _, grp_idx in df.groupby(family_col).groups.items():
        idx_list = list(grp_idx)
        valid_idx = [i for i in idx_list if pd.notna(df.at[i, "p_primary"])]
        m = len(valid_idx)
        for i in idx_list:
            df.at[i, "mtc_family_size"] = m
        if m > 0:
            pvals = np.array([float(df.at[i, "p_primary"]) for i in valid_idx], dtype=float)
            _, q_bh, _, _ = multipletests(pvals, alpha=0.05, method="fdr_bh")
            for i, q in zip(valid_idx, q_bh):
                df.at[i, "q_bh_fdr"] = float(q)

        # Co-primary Holm family (Panobinostat -> CD22, MS4A1) within cell line
        cop_idx = [i for i in valid_idx if str(df.at[i, target_col]).upper() in PRIMARY_TARGET_ANTIGENS]
        if cop_idx:
            cpvals = np.array([float(df.at[i, "p_primary"]) for i in cop_idx], dtype=float)
            _, p_holm, _, _ = multipletests(cpvals, alpha=0.05, method="holm")
            for i, ph in zip(cop_idx, p_holm):
                df.at[i, "p_holm_coprimary"] = float(ph)

    return df


def _analyze_rna(rna_clean: pd.DataFrame) -> pd.DataFrame:
    if rna_clean.empty:
        return pd.DataFrame()
    rows: list[dict[str, Any]] = []
    for (cl, gene), grp in rna_clean.groupby(["cell_line_canon", "gene_symbol_canon"]):
        trt = grp[grp["condition_role"] == "PANOBINOSTAT"]
        veh = grp[grp["condition_role"] == "VEHICLE"]
        # invert_diff=True so diff = -(dCq_treated - dCq_vehicle) = -ddCq = log2FC
        res = _run_two_arm_contrast(trt, veh, "delta_cq", invert_diff=True)
        log2fc = res["diff_treated_minus_veh"]
        rows.append({
            "cell_line": cl,
            "target_gene": gene,
            "modality": "TIER_A_RNA_RTQPCR",
            "metric": "log2FC_neg_ddCq",
            "n_treated_bio_reps": res["n_treated_bio_reps"],
            "n_vehicle_bio_reps": res["n_vehicle_bio_reps"],
            "n_genuine_pairs": res["n_genuine_pairs"],
            "mean_dcq_treated": res["mean_treated"],
            "sd_dcq_treated": res["sd_treated"],
            "mean_dcq_vehicle": res["mean_vehicle"],
            "sd_dcq_vehicle": res["sd_vehicle"],
            "log2fc_rna": log2fc,
            "fold_change_rna": float(2.0 ** log2fc) if pd.notna(log2fc) else float("nan"),
            "ci95_low": res["ci95_low"],
            "ci95_high": res["ci95_high"],
            "hedges_gz": res["hedges_gz"],
            "primary_test": res["primary_test"],
            "stat_primary": res["stat_primary"],
            "p_primary": res["p_primary"],
            "p_paired_t": res["p_paired_t"],
            "p_welch_t": res["p_welch_t"],
            "p_wilcoxon_exact": res["p_wilcoxon_exact"],
            "assumptions_note": res["assumptions_note"],
        })
    df = pd.DataFrame(rows)
    return _apply_mtc(df, "cell_line", "target_gene")


def _analyze_surface(surf_clean: pd.DataFrame) -> pd.DataFrame:
    if surf_clean.empty:
        return pd.DataFrame()
    rows: list[dict[str, Any]] = []
    for (cl, ag), grp in surf_clean.groupby(["cell_line_canon", "target_antigen_canon"]):
        trt = grp[grp["condition_role"] == "PANOBINOSTAT"]
        veh = grp[grp["condition_role"] == "VEHICLE"]
        n_mesf_trt = int(trt["log2_mesf_bgsub"].notna().sum())
        n_mesf_veh = int(veh["log2_mesf_bgsub"].notna().sum())
        n_uncal = int((grp["mesf_calibration_status"] == "MISSING_CALIBRATION_NOT_ZERO").sum())

        # MESF contrast (strictly separate from missing calibration!)
        mesf_res = _run_two_arm_contrast(trt, veh, "log2_mesf_bgsub", invert_diff=False)
        pct_res = _run_two_arm_contrast(trt, veh, "pct_positive_fmo", invert_diff=False)
        fsc_res = _run_two_arm_contrast(trt, veh, "fsc_norm_density_recomputed", invert_diff=False)

        # Pick primary metric WITHOUT chasing significance: prefer calibrated MESF whenever >=3 pairs/reps exist
        if mesf_res["primary_test"] != "INSUFFICIENT_SAMPLE_SIZE":
            primary_metric = "log2_mesf_bgsub"
            p_primary = mesf_res["p_primary"]
            primary_test = mesf_res["primary_test"]
        else:
            primary_metric = "pct_positive_fmo"
            p_primary = pct_res["p_primary"]
            primary_test = pct_res["primary_test"]

        cal_status = (
            "MESF_CALIBRATED"
            if n_mesf_trt > 0 and n_mesf_veh > 0
            else "MISSING_CALIBRATION_NOT_ZERO"
        )
        raw_mesf_diff = (
            float(trt["mesf_bgsub"].dropna().mean() - veh["mesf_bgsub"].dropna().mean())
            if trt["mesf_bgsub"].notna().any() and veh["mesf_bgsub"].notna().any()
            else float("nan")
        )
        rows.append({
            "cell_line": cl,
            "target_antigen": ag,
            "modality": "TIER_B_SURFACE_FLOW",
            "mesf_calibration_status": cal_status,
            "rows_missing_mesf_calibration": n_uncal,
            "primary_metric": primary_metric,
            "n_treated_bio_reps": max(mesf_res["n_treated_bio_reps"], pct_res["n_treated_bio_reps"]),
            "n_vehicle_bio_reps": max(mesf_res["n_vehicle_bio_reps"], pct_res["n_vehicle_bio_reps"]),
            "n_genuine_pairs": max(mesf_res["n_genuine_pairs"], pct_res["n_genuine_pairs"]),
            "mesf_log2fc": mesf_res["diff_treated_minus_veh"],
            "mesf_fold_change": (
                float(2.0 ** mesf_res["diff_treated_minus_veh"])
                if pd.notna(mesf_res["diff_treated_minus_veh"])
                else float("nan")
            ),
            "mesf_ci95_low": mesf_res["ci95_low"],
            "mesf_ci95_high": mesf_res["ci95_high"],
            "mesf_delta_molecules": raw_mesf_diff,
            "mesf_p_paired_t": mesf_res["p_paired_t"],
            "mesf_p_welch_t": mesf_res["p_welch_t"],
            "mesf_p_wilcoxon_exact": mesf_res["p_wilcoxon_exact"],
            "mesf_hedges_gz": mesf_res["hedges_gz"],
            "pct_pos_mean_treated": pct_res["mean_treated"],
            "pct_pos_mean_vehicle": pct_res["mean_vehicle"],
            "pct_pos_delta_pp": pct_res["diff_treated_minus_veh"],
            "pct_pos_ci95_low": pct_res["ci95_low"],
            "pct_pos_ci95_high": pct_res["ci95_high"],
            "pct_pos_p_primary": pct_res["p_primary"],
            "fsc_norm_density_diff": fsc_res["diff_treated_minus_veh"],
            "fsc_density_concordant": (
                bool(fsc_res["diff_treated_minus_veh"] >= 0.0)
                if pd.notna(fsc_res["diff_treated_minus_veh"])
                else None
            ),
            "primary_test": primary_test,
            "p_primary": p_primary,
            "assumptions_note": ";".join(
                x for x in (mesf_res["assumptions_note"], pct_res["assumptions_note"]) if x
            ),
        })
    df = pd.DataFrame(rows)
    return _apply_mtc(df, "cell_line", "target_antigen")


def _summarize_cell_health(ch_raw: pd.DataFrame) -> pd.DataFrame:
    if ch_raw is None or ch_raw.empty:
        return pd.DataFrame()
    rows: list[dict[str, Any]] = []
    for (cl, role), grp in ch_raw.groupby(["cell_line_canon", "condition_role"]):
        annv = grp["annv_neg_7aad_neg_pct"].dropna()
        ctg = grp["ctg_pct_vehicle"].dropna()
        early = grp["early_apop_pct"].dropna()
        late = grp["late_apop_pct"].dropna()
        rows.append({
            "cell_line": cl,
            "condition_role": role,
            "n_bio_reps": int(grp["bio_rep_id"].nunique()),
            "annv_live_mean_pct": float(annv.mean()) if not annv.empty else float("nan"),
            "annv_live_min_pct": float(annv.min()) if not annv.empty else float("nan"),
            "ctg_mean_pct_veh": float(ctg.mean()) if not ctg.empty else float("nan"),
            "ctg_min_pct_veh": float(ctg.min()) if not ctg.empty else float("nan"),
            "early_apop_mean_pct": float(early.mean()) if not early.empty else float("nan"),
            "late_apop_mean_pct": float(late.mean()) if not late.empty else float("nan"),
            "n_ge_70_pass": int(((annv >= 70.0) if not annv.empty else pd.Series([], dtype=bool)).sum()),
            "all_reps_ge_70_pass": bool((annv >= 70.0).all() and ((ctg >= 70.0).all() if not ctg.empty else True))
            if not annv.empty
            else bool((ctg >= 70.0).all()) if not ctg.empty else False,
        })
    return pd.DataFrame(rows)


def _parent_cell_line(raw: object) -> str:
    """Strip isogenic ``_KO-NEG`` suffix so KO-NEG specificity controls pair with their parent line."""
    s = str(raw or "").strip().upper()
    for suffix in ("_KO-NEG", "_KO_NEG", "-KO-NEG", "-KO_NEG"):
        if s.endswith(suffix):
            return s[: -len(suffix)]
    return s


def _analyze_cart(cart_clean: pd.DataFrame, notes: list[str]) -> pd.DataFrame:
    if cart_clean.empty:
        return pd.DataFrame()

    df_in = cart_clean.copy()
    df_in["parent_cell_line"] = df_in["cell_line_canon"].map(_parent_cell_line)
    rows: list[dict[str, Any]] = []
    for (cl, ag), grp in df_in.groupby(["parent_cell_line", "target_antigen_canon"]):
        wt = grp[(~grp["is_ko_neg_target_resolved"]) & (grp["effector_type_canon"].isin({"CART", "UTD"})) & (grp["et_ratio_num"] > 0)].copy()
        ko = grp[(grp["is_ko_neg_target_resolved"]) & (grp["effector_type_canon"].isin({"CART", "UTD"})) & (grp["et_ratio_num"] > 0)].copy()

        donors = sorted({str(d).strip() for d in wt["donor_id"].dropna()})
        n_donors = len(donors)
        has_cart = bool((wt["effector_type_canon"] == "CART").any())
        has_utd = bool((wt["effector_type_canon"] == "UTD").any())
        has_pano = bool((wt["condition_role"] == "PANOBINOSTAT").any())
        has_veh = bool((wt["condition_role"] == "VEHICLE").any())
        has_ko = not ko.empty

        # Donor-level difference-in-differences summary: (PANO CART-UTD) - (VEH CART-UTD)
        donor_dids: list[float] = []
        wt_excess_pano: list[float] = []
        wt_excess_veh: list[float] = []
        for d in donors:
            sub = wt[wt["donor_id"].astype(str).str.strip() == d]
            p_c = sub[(sub["condition_role"] == "PANOBINOSTAT") & (sub["effector_type_canon"] == "CART")]["pct_specific_lysis"].mean()
            p_u = sub[(sub["condition_role"] == "PANOBINOSTAT") & (sub["effector_type_canon"] == "UTD")]["pct_specific_lysis"].mean()
            v_c = sub[(sub["condition_role"] == "VEHICLE") & (sub["effector_type_canon"] == "CART")]["pct_specific_lysis"].mean()
            v_u = sub[(sub["condition_role"] == "VEHICLE") & (sub["effector_type_canon"] == "UTD")]["pct_specific_lysis"].mean()
            if pd.notna(p_c) and pd.notna(p_u):
                wt_excess_pano.append(float(p_c - p_u))
            if pd.notna(v_c) and pd.notna(v_u):
                wt_excess_veh.append(float(v_c - v_u))
            if all(pd.notna(x) for x in (p_c, p_u, v_c, v_u)):
                donor_dids.append(float((p_c - p_u) - (v_c - v_u)))

        # KO-NEG specificity excess lysis (CART - UTD)
        ko_excess = float("nan")
        if has_ko and (ko["effector_type_canon"] == "CART").any() and (ko["effector_type_canon"] == "UTD").any():
            ko_c = ko[ko["effector_type_canon"] == "CART"]["pct_specific_lysis"].mean()
            ko_u = ko[ko["effector_type_canon"] == "UTD"]["pct_specific_lysis"].mean()
            ko_excess = float(ko_c - ko_u)

        model_name = "INSUFFICIENT_DESIGN"
        converged = False
        interaction_est = float("nan")
        interaction_ci_low = float("nan")
        interaction_ci_high = float("nan")
        p_interaction = float("nan")
        conv_note = ""

        if n_donors >= 2 and has_cart and has_utd and has_pano and has_veh and len(wt) >= 12:
            wt = wt.copy()
            wt["is_pano"] = (wt["condition_role"] == "PANOBINOSTAT").astype(float)
            wt["is_cart"] = (wt["effector_type_canon"] == "CART").astype(float)
            wt["donor_grp"] = wt["donor_id"].astype(str).str.strip()
            try:
                model = mixedlm(
                    "pct_specific_lysis ~ is_pano * is_cart + et_ratio_num",
                    data=wt,
                    groups=wt["donor_grp"],
                )
                fit = model.fit(reml=False, maxiter=200)
                model_name = "mixedlm_random_intercept_donor"
                converged = bool(getattr(fit, "converged", False))
                term = "is_pano:is_cart"
                if term in fit.params.index:
                    interaction_est = float(fit.params[term])
                    ci = fit.conf_int()
                    interaction_ci_low = float(ci.loc[term, 0])
                    interaction_ci_high = float(ci.loc[term, 1])
                    p_interaction = float(fit.pvalues[term])
                if not converged:
                    conv_note = "MIXEDLM_DID_NOT_CONVERGE"
                    notes.append(f"CAR-T {cl} {ag}: mixedlm failed to converge; inspect donor-level DiD.")
            except Exception as exc:
                model_name = "mixedlm_failed"
                converged = False
                conv_note = f"MIXEDLM_ERROR:{type(exc).__name__}"
                notes.append(f"CAR-T {cl} {ag}: mixedlm error ({exc}).")
        else:
            conv_note = "INSUFFICIENT_DONORS_CONTROLS_OR_ROWS"

        rows.append({
            "cell_line": cl,
            "target_antigen": ag,
            "modality": "TIER_D_CART_FUNCTIONAL",
            "n_donors": n_donors,
            "n_wt_rows": int(len(wt)),
            "n_ko_neg_rows": int(len(ko)),
            "has_utd_control": has_utd,
            "has_ko_neg_control": has_ko,
            "mean_wt_excess_lysis_pano_pp": float(np.mean(wt_excess_pano)) if wt_excess_pano else float("nan"),
            "mean_wt_excess_lysis_veh_pp": float(np.mean(wt_excess_veh)) if wt_excess_veh else float("nan"),
            "mean_donor_did_pp": float(np.mean(donor_dids)) if donor_dids else float("nan"),
            "donors_positive_did": int(sum(1 for x in donor_dids if x > 0.0)),
            "ko_neg_excess_lysis_pp": ko_excess,
            "model_name": model_name,
            "model_converged": converged,
            "interaction_pano_x_cart_pp": interaction_est,
            "ci95_low": interaction_ci_low,
            "ci95_high": interaction_ci_high,
            "p_primary": p_interaction,
            "assumptions_note": conv_note,
        })

    df = pd.DataFrame(rows)
    return _apply_mtc(df, "cell_line", "target_antigen")


def run_preregistered_statistics(
    qc: QCBundle,
    raw_cell_health: pd.DataFrame | None = None,
) -> StatsBundle:
    """Execute pre-registered Phase 36 statistical analyses strictly per tier and cell line."""
    notes: list[str] = []
    rna_stats = _analyze_rna(qc.rna_clean)
    surf_stats = _analyze_surface(qc.surface_clean)
    ch_sum = _summarize_cell_health(raw_cell_health if raw_cell_health is not None else qc.cell_health_clean)
    cart_stats = _analyze_cart(qc.cart_clean, notes)

    notes.append("Cell lines are analyzed strictly separately; zero cross-line omnibus pooling performed.")
    notes.append("Missing values and failed QC records are never imputed as zero.")
    return StatsBundle(
        rna_stats=rna_stats,
        surface_stats=surf_stats,
        cell_health_summary=ch_sum,
        cart_stats=cart_stats,
        assumptions_and_notes=notes,
    )
