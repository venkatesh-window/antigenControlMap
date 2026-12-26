"""Phase 50 pure-Python FCS 2.0/3.0/3.1 parser, compensation/gating QC, bead calibration & bio-rep aggregation.

Zero external flow dependencies required. Strictly distinguishes uncalibrated fluorescence intensity
(MFI/gMFI) from bead-calibrated surface-antigen density (MESF/ABC). Never fabricates measurements.
"""

from __future__ import annotations

import struct
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from src.pipeline.phase46_47.public_datasets import _ci95_diff, bh_fdr

CORE_FLOW_TARGETS: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276")
EXTRA_FLOW_TARGETS: tuple[str, ...] = ("CD79A", "CD72", "CD81", "CD38", "GPNMB")
ALL_FLOW_TARGETS: tuple[str, ...] = CORE_FLOW_TARGETS + EXTRA_FLOW_TARGETS


def parse_fcs_file(path: Path | str, *, max_events: int | None = None) -> dict[str, Any]:
    """Parse an FCS 2.0/3.0/3.1 binary file (HEADER, TEXT metadata, spillover matrix & DATA segment)."""
    fp = Path(path)
    raw = fp.read_bytes()
    if len(raw) < 58:
        raise ValueError(f"Invalid FCS file '{fp.name}': shorter than 58-byte header ({len(raw)} bytes).")
    version = raw[0:6].decode("ascii", errors="replace").strip()
    if not version.startswith("FCS"):
        raise ValueError(f"Invalid FCS signature '{version}' in '{fp.name}'.")

    def _hdr_int(start: int, end: int) -> int:
        s = raw[start:end].decode("ascii", errors="replace").strip()
        return int(s) if s else 0

    text_start = _hdr_int(10, 18)
    text_end = _hdr_int(18, 26)
    data_start = _hdr_int(26, 34)
    data_end = _hdr_int(34, 42)
    if text_start <= 0 or text_end <= text_start or text_end >= len(raw):
        raise ValueError(f"Invalid TEXT segment offsets ({text_start}..{text_end}) in '{fp.name}'.")

    text_blob = raw[text_start:text_end + 1].decode("latin-1", errors="replace")
    delim = text_blob[0]
    parts = text_blob[1:].split(delim)
    meta: dict[str, str] = {}
    for i in range(0, len(parts) - 1, 2):
        k = parts[i].strip().upper()
        if k:
            meta[k] = parts[i + 1].strip()

    # FCS 3.0/3.1 large-file offsets override header zeros
    if data_start == 0 and "$BEGINDATA" in meta:
        data_start = int(meta["$BEGINDATA"])
    if data_end == 0 and "$ENDDATA" in meta:
        data_end = int(meta["$ENDDATA"])

    n_par = int(meta.get("$PAR", 0))
    n_tot = int(meta.get("$TOT", 0))
    dtype_code = meta.get("$DATATYPE", "").upper()
    byte_ord = meta.get("$BYTEORD", "1,2,3,4").replace(" ", "")
    endian = "<" if byte_ord.startswith("1,2") else ">"

    channels = [meta.get(f"$P{i}N", f"P{i}") for i in range(1, n_par + 1)]
    stains = [meta.get(f"$P{i}S", "") for i in range(1, n_par + 1)]
    ranges = [float(meta.get(f"$P{i}R", "0") or 0) for i in range(1, n_par + 1)]
    bits = [int(meta.get(f"$P{i}B", "32") or 32) for i in range(1, n_par + 1)]

    if dtype_code not in {"F", "D", "I"}:
        raise ValueError(f"Unsupported FCS $DATATYPE='{dtype_code}' (expected F, D, or I).")
    if n_par <= 0 or data_start <= 0 or data_end < data_start or data_end >= len(raw):
        raise ValueError(f"Invalid FCS DATA segment ({data_start}..{data_end}) for $PAR={n_par}.")

    data_bytes = raw[data_start:data_end + 1]
    if dtype_code == "F":
        arr = np.frombuffer(data_bytes, dtype=np.dtype(f"{endian}f4"))
    elif dtype_code == "D":
        arr = np.frombuffer(data_bytes, dtype=np.dtype(f"{endian}f8"))
    else:
        if len(set(bits)) != 1 or bits[0] not in (8, 16, 32):
            raise ValueError(f"Unsupported mixed/non-standard integer bit widths: {bits}")
        np_t = {8: "u1", 16: f"{endian}u2", 32: f"{endian}u4"}[bits[0]]
        arr = np.frombuffer(data_bytes, dtype=np.dtype(np_t)).astype(np.float64)

    expected_vals = n_tot * n_par
    if arr.size < expected_vals:
        raise ValueError(f"Truncated FCS DATA segment: got {arr.size} values, expected {expected_vals}.")
    mat = arr[:expected_vals].reshape((n_tot, n_par))
    if max_events is not None and mat.shape[0] > max_events:
        mat = mat[:max_events]

    events_df = pd.DataFrame(mat, columns=channels)
    spill_raw = meta.get("$SPILLOVER") or meta.get("SPILLOVER") or meta.get("$SPILL") or meta.get("SPILL") or meta.get("$COMP") or ""
    spill_info = validate_compensation_matrix(spill_raw)

    return {
        "filename": fp.name,
        "fcs_version": version,
        "n_events": int(n_tot),
        "n_events_loaded": int(len(events_df)),
        "n_params": n_par,
        "datatype": dtype_code,
        "byte_order": byte_ord,
        "cytometer": meta.get("$CYT", ""),
        "institution": meta.get("$INST", ""),
        "date": meta.get("$DATE", ""),
        "channels": channels,
        "stains": stains,
        "ranges": ranges,
        "spillover_validation": spill_info,
        "metadata": meta,
        "events": events_df,
    }


def write_fcs_3_1_file(path: Path | str, events_df: pd.DataFrame, *, spillover: str = "", cytometer: str = "TestCytometer") -> Path:
    """Write a compliant FCS 3.1 float32 file (used strictly by automated unit tests)."""
    fp = Path(path)
    n_tot, n_par = events_df.shape
    kv: dict[str, str] = {
        "$BEGINANALYSIS": "0", "$ENDANALYSIS": "0",
        "$BEGINSTEXT": "0", "$ENDSTEXT": "0",
        "$BYTEORD": "1,2,3,4", "$DATATYPE": "F", "$MODE": "L",
        "$NEXTDATA": "0", "$PAR": str(n_par), "$TOT": str(n_tot),
        "$CYT": cytometer, "$DATE": "26-DEC-2026",
    }
    if spillover:
        kv["$SPILLOVER"] = spillover
    for i, col in enumerate(events_df.columns, start=1):
        kv[f"$P{i}N"] = str(col)
        kv[f"$P{i}S"] = str(col)
        kv[f"$P{i}B"] = "32"
        kv[f"$P{i}E"] = "0,0"
        kv[f"$P{i}R"] = str(int(max(262144, float(np.nanmax(events_df[col].to_numpy(dtype=float))) + 100)))

    # First pass to compute exact byte lengths
    data_bytes = events_df.to_numpy(dtype="<f4").tobytes()
    delim = "/"
    def _build_text(d_start: int, d_end: int) -> bytes:
        d = dict(kv)
        d["$BEGINDATA"] = str(d_start)
        d["$ENDDATA"] = str(d_end)
        return (delim + delim.join(f"{k}{delim}{v}" for k, v in d.items()) + delim).encode("latin-1")

    t_start = 256
    tmp_t = _build_text(0, 0)
    t_end = t_start + len(tmp_t) - 1
    d_start = max(t_end + 1, 1024)
    d_end = d_start + len(data_bytes) - 1
    text_bytes = _build_text(d_start, d_end)
    t_end = t_start + len(text_bytes) - 1
    if t_end >= d_start:
        d_start = t_end + 16
        d_end = d_start + len(data_bytes) - 1
        text_bytes = _build_text(d_start, d_end)
        t_end = t_start + len(text_bytes) - 1

    hdr = f"FCS3.1    {t_start:8d}{t_end:8d}{d_start:8d}{d_end:8d}{0:8d}{0:8d}".encode("ascii")
    buf = bytearray(d_end + 1)
    buf[0:len(hdr)] = hdr
    buf[t_start:t_end + 1] = text_bytes
    buf[d_start:d_end + 1] = data_bytes
    fp.write_bytes(bytes(buf))
    return fp


def validate_compensation_matrix(spill_str: str) -> dict[str, Any]:
    """Parse and validate FCS $SPILLOVER / SPILL string (square, finite, diagonal~1, invertible)."""
    s = (spill_str or "").strip()
    if not s:
        return {"present": False, "valid": False, "reason": "NO_SPILLOVER_MATRIX_PRESENT", "channels": [], "matrix": None}
    toks = [t.strip() for t in s.split(",") if t.strip() != ""]
    try:
        k = int(toks[0])
    except (ValueError, IndexError):
        return {"present": True, "valid": False, "reason": "MALFORMED_SPILLOVER_HEADER", "channels": [], "matrix": None}
    expected = 1 + k + k * k
    if k <= 0 or len(toks) != expected:
        return {"present": True, "valid": False, "reason": f"SPILLOVER_SIZE_MISMATCH_GOT_{len(toks)}_EXP_{expected}", "channels": [], "matrix": None}
    chans = toks[1:1 + k]
    try:
        mat = np.array([float(x) for x in toks[1 + k:]], dtype=float).reshape((k, k))
    except ValueError:
        return {"present": True, "valid": False, "reason": "NON_NUMERIC_SPILLOVER_ENTRY", "channels": chans, "matrix": None}
    if not np.all(np.isfinite(mat)):
        return {"present": True, "valid": False, "reason": "NON_FINITE_SPILLOVER_ENTRY", "channels": chans, "matrix": None}
    diag_ok = bool(np.allclose(np.diag(mat), 1.0, atol=0.05))
    try:
        cond = float(np.linalg.cond(mat))
        inv_ok = bool(np.isfinite(cond) and cond < 1e4)
    except np.linalg.LinAlgError:
        cond = float("inf")
        inv_ok = False
    valid = diag_ok and inv_ok
    return {
        "present": True,
        "valid": valid,
        "reason": "OK" if valid else ("BAD_DIAGONAL" if not diag_ok else "SINGULAR_OR_ILL_CONDITIONED"),
        "channels": chans,
        "condition_number": round(cond, 3) if np.isfinite(cond) else None,
        "matrix": mat.tolist(),
    }


def apply_compensation(events_df: pd.DataFrame, spill_info: dict[str, Any]) -> pd.DataFrame:
    """Apply inverse spillover compensation strictly when matrix is valid and channels exist."""
    if not spill_info.get("valid"):
        raise ValueError(f"Refusing compensation: invalid matrix ({spill_info.get('reason')}).")
    chans = spill_info["channels"]
    missing = [c for c in chans if c not in events_df.columns]
    if missing:
        raise ValueError(f"Compensation channels missing from events table: {missing}")
    mat = np.asarray(spill_info["matrix"], dtype=float)
    inv = np.linalg.inv(mat)
    out = events_df.copy()
    raw = out[chans].to_numpy(dtype=float)
    out[chans] = raw @ inv
    return out


def gate_live_singlets_and_quantify(
    events_df: pd.DataFrame,
    *,
    target_channel: str,
    fsc_a_col: str = "FSC-A",
    fsc_h_col: str = "FSC-H",
    viability_col: str | None = "LIVE_DEAD",
    viability_max_dead_threshold: float | None = 1000.0,
    fmo_threshold: float | None = None,
    unstained_median: float = 0.0,
    singlet_ratio_bounds: tuple[float, float] = (0.75, 1.35),
    min_live_singlets: int = 10_000,
) -> dict[str, Any]:
    """Perform transparent singlet + live/dead gating and report %+ and MFI (NOT calibrated MESF!)."""
    if target_channel not in events_df.columns:
        raise ValueError(f"Target channel '{target_channel}' not in events table.")
    n_raw = len(events_df)
    if n_raw == 0:
        return {"qc_pass": False, "reason": "ZERO_EVENTS", "n_raw": 0, "n_live_singlets": 0}

    singlet_mask = np.ones(n_raw, dtype=bool)
    if fsc_a_col in events_df.columns and fsc_h_col in events_df.columns:
        fa = events_df[fsc_a_col].to_numpy(dtype=float)
        fh = events_df[fsc_h_col].to_numpy(dtype=float)
        ratio = np.divide(fa, fh, out=np.full_like(fa, np.nan), where=(fh > 0))
        singlet_mask = np.isfinite(ratio) & (ratio >= singlet_ratio_bounds[0]) & (ratio <= singlet_ratio_bounds[1])

    live_mask = np.ones(n_raw, dtype=bool)
    if viability_col and viability_col in events_df.columns and viability_max_dead_threshold is not None:
        live_mask = events_df[viability_col].to_numpy(dtype=float) <= viability_max_dead_threshold

    gated = events_df[singlet_mask & live_mask]
    n_singlet = int(singlet_mask.sum())
    n_live_singlet = int(len(gated))
    viab_pct = round(100.0 * n_live_singlet / max(n_singlet, 1), 2)
    vals = gated[target_channel].to_numpy(dtype=float)
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return {"qc_pass": False, "reason": "ZERO_FINITE_GATED_EVENTS", "n_raw": n_raw, "n_live_singlets": 0}

    mfi = float(np.median(vals))
    bg_sub_mfi = mfi - float(unstained_median)
    pct_pos = round(100.0 * float(np.mean(vals > fmo_threshold)), 2) if fmo_threshold is not None else None
    qc_pass = (n_live_singlet >= min_live_singlets) and (viab_pct >= 70.0) and (fmo_threshold is not None)
    return {
        "qc_pass": qc_pass,
        "n_raw": n_raw,
        "n_singlets": n_singlet,
        "n_live_singlets": n_live_singlet,
        "live_singlet_viability_pct": viab_pct,
        "mfi_raw": round(mfi, 3),
        "mfi_bg_subtracted": round(bg_sub_mfi, 3),
        "pct_positive_vs_fmo": pct_pos,
        "measurement_type": "ORDINARY_FLUORESCENCE_INTENSITY_NOT_CALIBRATED_MESF",
    }


def fit_mesf_bead_calibration(bead_mfi: list[float], bead_mesf: list[float], *, min_r2: float = 0.98) -> dict[str, Any]:
    """Fit log10(MFI) -> log10(MESF) Quantibrite/MESF calibration regression with R^2 QC gate."""
    x_raw = np.asarray(bead_mfi, dtype=float)
    y_raw = np.asarray(bead_mesf, dtype=float)
    ok = np.isfinite(x_raw) & np.isfinite(y_raw) & (x_raw > 0) & (y_raw > 0)
    if int(ok.sum()) < 3:
        return {"valid": False, "error": "Need >=3 positive bead populations for MESF calibration."}
    lx, ly = np.log10(x_raw[ok]), np.log10(y_raw[ok])
    res = stats.linregress(lx, ly)
    r2 = float(res.rvalue ** 2)
    return {
        "valid": bool(r2 >= min_r2 and res.slope > 0),
        "slope": round(float(res.slope), 5),
        "intercept": round(float(res.intercept), 5),
        "r_squared": round(r2, 5),
        "n_bead_pops": int(ok.sum()),
        "error": None if (r2 >= min_r2 and res.slope > 0) else f"Bead calibration failed QC (R^2={r2:.4f} < {min_r2} or non-positive slope).",
    }


def convert_mfi_to_mesf(mfi_bg_sub: float, calibration: dict[str, Any]) -> float | None:
    """Convert background-subtracted MFI to calibrated MESF ONLY when bead calibration passes QC."""
    if not calibration.get("valid") or not np.isfinite(mfi_bg_sub) or mfi_bg_sub <= 0:
        return None
    log_mesf = float(calibration["intercept"]) + float(calibration["slope"]) * float(np.log10(mfi_bg_sub))
    return round(float(10.0 ** log_mesf), 1)


def aggregate_flow_biological_replicates(flow_df: pd.DataFrame) -> pd.DataFrame:
    """Aggregate technical wells to biological replicates FIRST, then test treated vs vehicle (no pseudoreplication!)."""
    req = {"cell_line", "drug", "dose_nm", "time_h", "condition", "bio_rep_id", "target_antigen", "pct_positive", "mfi_bg_sub"}
    miss = sorted(req - set(flow_df.columns))
    if miss or flow_df.empty:
        return pd.DataFrame()
    d = flow_df.copy()
    has_mesf = "calibrated_mesf" in d.columns and d["calibrated_mesf"].notna().any()
    val_col = "calibrated_mesf" if has_mesf else "mfi_bg_sub"
    agg_cols = {val_col: "mean", "pct_positive": "mean"}
    if "viability_pct" in d.columns:
        agg_cols["viability_pct"] = "mean"

    # Collapse any technical replicates within each biological replicate first!
    bio = d.groupby(["cell_line", "drug", "dose_nm", "time_h", "condition", "bio_rep_id", "target_antigen"], as_index=False).agg(agg_cols)
    rows: list[dict[str, Any]] = []
    for (cl, drug, dose, th, ag), gdf in bio.groupby(["cell_line", "drug", "dose_nm", "time_h", "target_antigen"]):
        veh = gdf[gdf["condition"].astype(str).str.upper().isin({"VEHICLE", "VEH", "VEH-DMSO", "DMSO"})]
        trt = gdf[~gdf["condition"].astype(str).str.upper().isin({"VEHICLE", "VEH", "VEH-DMSO", "DMSO", "UNTREATED", "UNT"})]
        if veh.empty or trt.empty:
            continue
        common_reps = sorted(set(veh["bio_rep_id"]) & set(trt["bio_rep_id"]))
        v_vals = veh.set_index("bio_rep_id").loc[common_reps, val_col].to_numpy(dtype=float) if len(common_reps) >= 3 else veh[val_col].to_numpy(dtype=float)
        t_vals = trt.set_index("bio_rep_id").loc[common_reps, val_col].to_numpy(dtype=float) if len(common_reps) >= 3 else trt[val_col].to_numpy(dtype=float)
        ok = np.isfinite(v_vals) & np.isfinite(t_vals)
        v_vals, t_vals = v_vals[ok], t_vals[ok]
        n_rep = min(len(v_vals), len(t_vals))
        if n_rep < 2:
            continue
        log2fc = float(np.mean(np.log2(np.maximum(t_vals, 1e-6) / np.maximum(v_vals, 1e-6)))) if len(common_reps) >= 3 else float(np.log2(max(np.mean(t_vals), 1e-6) / max(np.mean(v_vals), 1e-6)))
        _, pw = stats.ttest_ind(t_vals, v_vals, equal_var=False)
        pp = float(stats.ttest_rel(t_vals, v_vals).pvalue) if len(common_reps) >= 3 else np.nan
        ci_lo, ci_hi = _ci95_diff(np.log2(np.maximum(t_vals, 1e-6) / np.maximum(v_vals, 1e-6))) if len(common_reps) >= 3 else (np.nan, np.nan)
        delta_pct = float(trt["pct_positive"].mean() - veh["pct_positive"].mean())
        rows.append({
            "cell_line": cl, "drug": drug, "dose_nm": float(dose), "time_h": float(th), "target_antigen": ag,
            "n_bio_reps_veh": int(len(veh)), "n_bio_reps_trt": int(len(trt)), "paired_reps": len(common_reps) >= 3,
            "density_unit": "CALIBRATED_MESF" if has_mesf else "ORDINARY_MFI_BG_SUB_NOT_MESF",
            "log2fc_density": round(log2fc, 4), "ci95_low": ci_lo, "ci95_high": ci_hi,
            "delta_pct_positive_pp": round(delta_pct, 2),
            "mean_viability_trt_pct": round(float(trt["viability_pct"].mean()), 2) if "viability_pct" in trt.columns else np.nan,
            "p_welch": float(pw) if np.isfinite(pw) else np.nan,
            "p_paired": pp,
        })
    out = pd.DataFrame(rows)
    if not out.empty:
        out["q_welch"] = np.round(bh_fdr(out["p_welch"].to_numpy(dtype=float)), 5)
        out["q_paired"] = np.round(bh_fdr(out["p_paired"].to_numpy(dtype=float)), 5)
    return out


def write_flow_templates(template_dir: Path) -> list[str]:
    """Generate empty validated CSV templates for laboratory FCS/MESF/CAR-T handoff (zero fake numbers!)."""
    template_dir.mkdir(parents=True, exist_ok=True)
    specs = {
        "fcs_sample_manifest_template.csv": ["sample_id", "fcs_filename", "fcs_sha256", "cell_line", "bio_rep_id", "tech_rep_id", "control_type", "drug", "dose_nm", "duration_h", "washout_h", "panel_id", "antibody_clone", "fluorochrome", "cytometer", "operator", "date_utc", "notes"],
        "calibration_beads_template.csv": ["run_id", "date_utc", "cytometer", "bead_kit_lot", "fluorochrome", "bead_population_id", "measured_bead_mfi", "certified_mesf_value", "notes"],
        "flow_surface_panel_template.csv": ["sample_id", "cell_line", "bio_rep_id", "tech_rep_id", "condition", "drug", "dose_nm", "time_h", "washout_h", "target_antigen", "unstained_control_pass", "single_stain_comp_pass", "fmo_control_pass", "n_live_singlets", "viability_pct", "pct_positive", "mfi_raw", "mfi_bg_sub", "calibrated_mesf", "calibration_r2", "antibody_clone", "notes"],
        "cart_carryover_coculture_template.csv": ["donor_id", "cell_line", "condition", "target_antigen", "cart_construct", "effector_type", "et_ratio", "time_h", "is_ko_neg_control", "is_washout_arm", "carryover_supernatant_ctrl", "pre_coculture_mesf", "direct_drug_lysis_pct", "measured_lysis_pct", "ifng_pg_ml", "il2_pg_ml", "tnfa_pg_ml", "viability_pct", "bio_rep_id", "notes"],
    }
    saved = []
    for fn, cols in specs.items():
        pd.DataFrame(columns=cols).to_csv(template_dir / fn, index=False)
        saved.append(fn)
    return saved
