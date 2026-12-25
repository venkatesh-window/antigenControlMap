"""Deterministic synthetic fixture builder strictly for Phase 37 software tests.

ALL values produced here are SYNTHETIC_TEST_FIXTURE numbers (NOT biological evidence).
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd

DUMMY_FCS_SHA = "0" * 64


def _write_sha256sums(folder: Path, filenames: list[str]) -> dict[str, str]:
    hashes: dict[str, str] = {}
    lines: list[str] = []
    for name in sorted(filenames):
        fp = folder / name
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        hashes[name] = h
        lines.append(f"{h}  {name}")
    (folder / "sha256sums.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return hashes


def write_synthetic_package(
    dest: Path,
    *,
    scenario: str = "success",
    n_pairs: int = 4,
    include_cart: bool = True,
    genuine_pairing: bool = True,
    cell_line: str = "KOPN-8",
    low_viability: bool = False,
    missing_mesf_cal: bool = False,
    include_qc_defects: bool = False,
    include_ko_neg: bool = True,
    include_utd: bool = True,
    n_donors: int = 2,
    collateral_cd33_drop: bool = False,
) -> dict[str, str]:
    """Generate a deterministic SYNTHETIC_TEST_FIXTURE package inside ``dest``."""
    dest.mkdir(parents=True, exist_ok=True)
    # scenario presets:
    # - "success": RNA UP + Surface UP + Viable + CAR-T PASS -> SUCCESS
    # - "rna_only": RNA UP + Surface FLAT + Viable -> PARTIAL_SUCCESS (NEVER SUCCESS)
    # - "failure": RNA FLAT + Surface FLAT + Viable (n=4) -> FAILURE
    # - "surface_only_no_cart": RNA UP + Surface UP + Viable (no CAR-T) -> PARTIAL_SUCCESS
    rna_up = scenario in {"success", "rna_only", "surface_only_no_cart"}
    surf_up = scenario in {"success", "surface_only_no_cart"}
    cart_pass = scenario == "success"

    track_rows: list[dict[str, object]] = []
    rna_rows: list[dict[str, object]] = []
    flow_rows: list[dict[str, object]] = []
    ch_rows: list[dict[str, object]] = []
    cart_rows: list[dict[str, object]] = []

    jitter = [-0.08, 0.05, -0.03, 0.06, -0.02, 0.04]
    genes = ["CD22", "MS4A1", "CD19", "CD33"]

    for i in range(n_pairs):
        br_t = f"BR{i + 1}"
        br_v = f"BR{i + 1}" if genuine_pairing else f"BRV{i + 1}"
        pair_t = f"{cell_line}_B01_BR{i + 1}" if genuine_pairing else f"UNP_T_{i + 1}"
        pair_v = f"{cell_line}_B01_BR{i + 1}" if genuine_pairing else f"UNP_V_{i + 1}"
        sid_v = f"{cell_line}_VEH_{i + 1}"
        sid_t = f"{cell_line}_PANO_{i + 1}"
        j = jitter[i % len(jitter)]

        for sid, br, pid, cond, dose in [
            (sid_v, br_v, pair_v, "VEH-DMSO", 0.0),
            (sid_t, br_t, pair_t, "PANO", 5.0),
        ]:
            track_rows.append({
                "blind_run_id": f"SYN-{sid}",
                "sample_id": sid,
                "pairing_id": pid,
                "cell_line": cell_line,
                "passage": 6 + i,
                "batch_id": "B01",
                "bio_rep_id": br,
                "condition": cond,
                "dose_nM": dose,
                "time_h": 24.0,
                "washout_h": 0.0,
                "drug_lot": "SYN_LOT_0",
                "dmso_pct": 0.05,
                "plate_well": f"B{i + 2}",
                "operator": "SYNTHETIC_FIXTURE",
                "date_utc": "2026-12-25",
                "qc_pass_flag": True,
                "notes": "SYNTHETIC_TEST_FIXTURE",
            })

            # Cell health
            live = 88.0 + j * 10 if (cond == "VEH-DMSO" or not low_viability) else 52.0 + j * 5
            ctg = 100.0 if cond == "VEH-DMSO" else (86.0 + j * 15 if not low_viability else 50.0)
            ch_rows.append({
                "blind_run_id": f"SYN-{sid}",
                "sample_id": sid,
                "pairing_id": pid,
                "cell_line": cell_line,
                "bio_rep_id": br,
                "condition": cond,
                "dose_nM": dose,
                "time_h": 24.0,
                "ctg_pct_vehicle": round(ctg, 2),
                "annv_neg_7aad_neg_pct": round(live, 2),
                "early_apop_pct": round((100.0 - live) * 0.6, 2),
                "late_apop_pct": round((100.0 - live) * 0.4, 2),
                "live_cells_per_ml": 500000.0 if live >= 70 else 210000.0,
                "proliferation_ratio_vs_veh": 1.0 if cond == "VEH-DMSO" else (0.85 if live >= 70 else 0.4),
                "viability_gate_ge_70_pass": bool(live >= 70.0 and ctg >= 70.0),
                "qc_notes": "SYNTHETIC_TEST_FIXTURE",
            })

            # RNA RT-qPCR
            ref_cq = 20.0
            for g in genes:
                base_cq = {"CD22": 24.0, "MS4A1": 29.0, "CD19": 23.0, "CD33": 26.0}[g]
                # Lower Cq = higher RNA (-ddCq > 0)
                shift = 0.0
                if cond == "PANO" and rna_up and g in {"CD22", "MS4A1"}:
                    shift = -1.6 if g == "CD22" else -2.5
                elif cond == "PANO" and g == "CD33" and collateral_cd33_drop:
                    shift = 1.2
                mean_cq = base_cq + shift + j * 1.1
                undet = bool(include_qc_defects and i == 0 and cond == "PANO" and g == "CD19")
                tech_sd_bad = bool(include_qc_defects and i == 1 and cond == "PANO" and g == "CD33")
                c1 = mean_cq - (0.45 if tech_sd_bad else 0.05)
                c2 = mean_cq
                c3 = mean_cq + (0.45 if tech_sd_bad else 0.05)
                rna_rows.append({
                    "blind_run_id": f"SYN-{sid}",
                    "sample_id": sid,
                    "pairing_id": pid,
                    "cell_line": cell_line,
                    "bio_rep_id": br,
                    "condition": cond,
                    "dose_nM": dose,
                    "time_h": 24.0,
                    "gene_symbol": g,
                    "tech_rep_cq_1": float("nan") if undet else round(c1, 4),
                    "tech_rep_cq_2": float("nan") if undet else round(c2, 4),
                    "tech_rep_cq_3": float("nan") if undet else round(c3, 4),
                    "mean_cq": float("nan") if undet else round(mean_cq, 4),
                    "sd_cq": float("nan") if undet else round(0.45 if tech_sd_bad else 0.05, 4),
                    "ref_geomean_cq": ref_cq,
                    "delta_cq": float("nan") if undet else round(mean_cq - ref_cq, 4),
                    "undetermined_flag": undet,
                    "reference_genes": "TBP;HPRT1",
                    "qc_notes": "SYNTHETIC_TEST_FIXTURE",
                })

            # Surface Flow
            for ag in genes:
                base_mesf = {"CD22": 2000.0, "MS4A1": 300.0, "CD19": 5000.0, "CD33": 1200.0}[ag]
                base_pct = {"CD22": 45.0, "MS4A1": 8.0, "CD19": 92.0, "CD33": 35.0}[ag]
                mult = 1.0
                dpct = 0.0
                if cond == "PANO" and surf_up and ag == "CD22":
                    mult = 2.6 + j
                    dpct = 28.0 + j * 12
                elif cond == "PANO" and surf_up and ag == "MS4A1":
                    mult = 4.2 + j
                    dpct = 40.0 + j * 15
                elif cond == "PANO" and collateral_cd33_drop and ag == "CD33":
                    mult = 0.45 + j * 0.2
                    dpct = -15.0 + j * 5
                else:
                    mult = 1.0 + j * 0.4
                    dpct = j * 6

                mesf_val = float("nan") if missing_mesf_cal else round(max(10.0, base_mesf * mult), 2)
                pct_val = round(min(99.0, max(1.0, base_pct + dpct)), 2)
                fsc_val = 100000.0
                low_ev = bool(include_qc_defects and i == 0 and cond == "PANO" and ag == "CD19")
                ab_fail = bool(include_qc_defects and i == 1 and cond == "PANO" and ag == "CD33")
                flow_rows.append({
                    "blind_run_id": f"SYN-{sid}",
                    "sample_id": sid,
                    "pairing_id": pid,
                    "cell_line": cell_line,
                    "bio_rep_id": br,
                    "condition": cond,
                    "dose_nM": dose,
                    "time_h": 24.0,
                    "washout_h": 24.0,
                    "target_antigen": ag,
                    "antibody_clone": {"CD19": "FMC63", "CD22": "HIB22", "MS4A1": "2H7", "CD33": "WM53"}[ag],
                    "fluorophore": "PE",
                    "live_singlet_events": 4500 if low_ev else 25000,
                    "pct_positive_fmo": pct_val,
                    "gmfi_raw": round(500.0 * mult, 2),
                    "gmfi_isotype_or_fmo": 50.0,
                    "mesf_bgsub": mesf_val,
                    "median_fsc_a": fsc_val,
                    "fsc_normalized_density_index": (
                        float("nan") if missing_mesf_cal else (mesf_val / (fsc_val ** 2))
                    ),
                    "fcs_filename": f"{sid}_{ag}.fcs",
                    "fcs_sha256": DUMMY_FCS_SHA,
                    "viability_dye_gated": True,
                    "singlet_gated": True,
                    "fmo_control_present": True,
                    "isotype_control_present": True,
                    "ab_pos_control_pass": not ab_fail,
                    "ko_neg_control_pass": True,
                    "compensation_applied": True,
                    "mesf_calibration_performed": not missing_mesf_cal,
                    "qc_notes": "SYNTHETIC_TEST_FIXTURE",
                })

    # Optional CAR-T cytotoxicity
    if include_cart:
        # Register KO-NEG sample IDs in tracking log if enabled
        ko_sid = f"{cell_line}_KONEG_PANO"
        if include_ko_neg:
            track_rows.append({
                "blind_run_id": f"SYN-{ko_sid}",
                "sample_id": ko_sid,
                "pairing_id": f"{cell_line}_KONEG",
                "cell_line": f"{cell_line}_KO-NEG",
                "passage": 6,
                "batch_id": "B01",
                "bio_rep_id": "BR1",
                "condition": "PANO",
                "dose_nM": 5.0,
                "time_h": 24.0,
                "washout_h": 24.0,
                "drug_lot": "SYN_LOT_0",
                "dmso_pct": 0.05,
                "plate_well": "D1",
                "operator": "SYNTHETIC_FIXTURE",
                "date_utc": "2026-12-25",
                "qc_pass_flag": True,
                "is_ko_neg_target": True,
                "notes": "SYNTHETIC_TEST_FIXTURE",
            })

        donors = [f"DONOR_{d + 1}" for d in range(n_donors)]
        effectors = ["CART"] + (["UTD"] if include_utd else [])
        for ag in ["CD22", "MS4A1"]:
            for d_idx, donor in enumerate(donors):
                for eff in effectors:
                    for et_str, et_num in [("0.5:1", 0.5), ("1:1", 1.0), ("2:1", 2.0)]:
                        for i in range(min(n_pairs, 3)):
                            for cond, sid, pid in [
                                ("VEH-DMSO", f"{cell_line}_VEH_{i + 1}", f"{cell_line}_B01_BR{i + 1}" if genuine_pairing else f"UNP_V_{i + 1}"),
                                ("PANO", f"{cell_line}_PANO_{i + 1}", f"{cell_line}_B01_BR{i + 1}" if genuine_pairing else f"UNP_T_{i + 1}"),
                            ]:
                                base_lysis = 5.0 + 3.0 * et_num + d_idx * 1.5 + i * 0.6
                                if eff == "CART":
                                    if cond == "PANO" and cart_pass:
                                        lysis = base_lysis + 36.0 + 6.0 * et_num
                                    elif cond == "VEH-DMSO":
                                        lysis = base_lysis + 12.0 + 2.0 * et_num
                                    else:
                                        lysis = base_lysis + 11.0 + 2.0 * et_num
                                else:
                                    lysis = base_lysis + (1.0 if cond == "PANO" else 0.0)
                                cart_rows.append({
                                    "blind_run_id": f"SYN-CT-{sid}-{donor}-{eff}-{et_str}",
                                    "sample_id": sid,
                                    "pairing_id": pid,
                                    "cell_line": cell_line,
                                    "target_antigen": ag,
                                    "bio_rep_id": f"BR{i + 1}" if (cond == "PANO" or genuine_pairing) else f"BRV{i + 1}",
                                    "donor_id": donor,
                                    "effector_type": eff,
                                    "car_transduction_pct": 55.0 if eff == "CART" else 0.0,
                                    "et_ratio": et_str,
                                    "coculture_h": 24.0,
                                    "pre_coculture_mesf": 5200.0 if (cond == "PANO" and surf_up) else 2000.0,
                                    "pct_specific_lysis": round(min(98.0, lysis), 2),
                                    "ifng_pg_ml": round(800.0 if (eff == "CART" and cond == "PANO" and cart_pass) else 90.0, 1),
                                    "il2_pg_ml": round(250.0 if (eff == "CART" and cond == "PANO" and cart_pass) else 35.0, 1),
                                    "is_ko_neg_target": False,
                                    "washout_supernatant_safe": True,
                                    "qc_notes": "SYNTHETIC_TEST_FIXTURE",
                                })
                        if include_ko_neg and et_str in {"1:1", "2:1"}:
                            ko_lysis = 8.0 + d_idx * 0.5 if eff == "CART" else 6.0 + d_idx * 0.5
                            cart_rows.append({
                                "blind_run_id": f"SYN-KO-{ag}-{donor}-{eff}-{et_str}",
                                "sample_id": ko_sid,
                                "pairing_id": f"{cell_line}_KONEG",
                                "cell_line": f"{cell_line}_KO-NEG",
                                "target_antigen": ag,
                                "bio_rep_id": "BR1",
                                "donor_id": donor,
                                "effector_type": eff,
                                "car_transduction_pct": 55.0 if eff == "CART" else 0.0,
                                "et_ratio": et_str,
                                "coculture_h": 24.0,
                                "pre_coculture_mesf": 25.0,
                                "pct_specific_lysis": round(ko_lysis, 2),
                                "ifng_pg_ml": 25.0,
                                "il2_pg_ml": 10.0,
                                "is_ko_neg_target": True,
                                "washout_supernatant_safe": True,
                                "qc_notes": "SYNTHETIC_TEST_FIXTURE KO-NEG",
                            })

    written: list[str] = []
    for name, rows in [
        ("sample_tracking_log.csv", track_rows),
        ("rna_rtqpcr_results.csv", rna_rows),
        ("surface_flow_results.csv", flow_rows),
        ("cell_health_results.csv", ch_rows),
    ]:
        pd.DataFrame(rows).to_csv(dest / name, index=False)
        written.append(name)

    if include_cart:
        pd.DataFrame(cart_rows).to_csv(dest / "cart_cytotoxicity_results.csv", index=False)
        written.append("cart_cytotoxicity_results.csv")

    return _write_sha256sums(dest, written)
