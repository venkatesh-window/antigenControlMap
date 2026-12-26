"""Phase 46-47 automated data-quality & scientific research-control gate (16 checks)."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

HGNC_PATTERN = re.compile(r"^[A-Z0-9][A-Z0-9\-_.]{0,24}$")
ALLOWED_SAFETY_STATES = frozenset({
    "RISK_IDENTIFIED",
    "NO_RISK_IDENTIFIED_WITH_EVIDENCE",
    "RISK_DATA_MISSING",
    "INSUFFICIENT_EVIDENCE",
})


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _extract_hash_entries(obj: Any, out: list[tuple[str, str]]) -> None:
    if isinstance(obj, dict):
        if "sha256" in obj and isinstance(obj["sha256"], str) and len(obj["sha256"]) == 64:
            p = obj.get("path") or obj.get("file") or obj.get("relpath") or obj.get("artifact_path")
            if p and isinstance(p, str):
                out.append((p, obj["sha256"]))
                return
        for k, v in obj.items():
            if isinstance(v, str) and len(v) == 64 and ("/" in k or "\\" in k or "." in k):
                out.append((k, v))
            else:
                _extract_hash_entries(v, out)
    elif isinstance(obj, list):
        for it in obj:
            _extract_hash_entries(it, out)


def run_automated_qc_controls(
    *,
    repo_root: Path,
    v2_queue_df: pd.DataFrame,
    v2_watchlist_df: pd.DataFrame,
    v2_unmapped_df: pd.DataFrame,
    reroute_log_df: pd.DataFrame,
    public_rna_df: pd.DataFrame,
    patient_df: pd.DataFrame,
    modality_matrix_df: pd.DataFrame,
    sensitivity_df: pd.DataFrame,
) -> dict[str, Any]:
    """Execute 16 automated scientific & data-quality controls; fail safely on critical violations."""
    checks: list[dict[str, Any]] = []

    def _add(rule: str, passed: bool, detail: str, severity: str = "CRITICAL") -> None:
        checks.append({"rule": rule, "passed": bool(passed), "severity": severity, "detail": detail})

    all_v2 = pd.concat([d for d in (v2_queue_df, v2_watchlist_df, v2_unmapped_df) if not d.empty], ignore_index=True)

    # 1. Zero duplicate v2 hypothesis IDs
    dup_hids = int(all_v2["v2_hypothesis_id"].duplicated().sum()) if not all_v2.empty else 0
    _add("01_no_duplicate_hypotheses", dup_hids == 0, f"duplicate_v2_hypothesis_ids={dup_hids}")

    # 2. Disjoint queue / watchlist / unmapped partitions
    sq = set(v2_queue_df["v2_hypothesis_id"]) if not v2_queue_df.empty else set()
    sw = set(v2_watchlist_df["v2_hypothesis_id"]) if not v2_watchlist_df.empty else set()
    su = set(v2_unmapped_df["v2_hypothesis_id"]) if not v2_unmapped_df.empty else set()
    ov = len(sq & sw) + len(sq & su) + len(sw & su)
    _add("02_disjoint_partitions", ov == 0, f"cross_partition_overlap={ov}")

    # 3. No hardcoded CD19 default routing left in indirect hypotheses
    if not all_v2.empty:
        bad_route = all_v2[
            (all_v2["hypothesis_path_type"] == "INDIRECT_CHEMBL_TARGET_TO_ANTIGEN_HYPOTHESIS")
            & (all_v2["routed_target_antigen"] == "CD19")
            & (all_v2["linked_intermediate_target"].astype(str).str.upper() != "CD19")
        ]
        _add("03_no_unsupported_cd19_routing", bad_route.empty, f"unsupported_cd19_routes={len(bad_route)}; rerouted_logged={len(reroute_log_df)}")

    # 4. Zero duplicate ChEMBL (cid, target, routed_ag) triplets
    if not all_v2.empty:
        ind = all_v2[all_v2["hypothesis_path_type"] == "INDIRECT_CHEMBL_TARGET_TO_ANTIGEN_HYPOTHESIS"]
        dup_ind = int(ind.duplicated(subset=["molecule_chembl_id", "linked_intermediate_target", "routed_target_antigen"]).sum())
        _add("04_no_duplicate_drug_target_rels", dup_ind == 0, f"duplicate_indirect_triplets={dup_ind}")

    # 5. Valid gene/antigen symbols
    if not public_rna_df.empty:
        bad_genes = [g for g in public_rna_df["target_gene"].astype(str).str.upper().unique() if not HGNC_PATTERN.match(g)]
        _add("05_valid_gene_identifiers", len(bad_genes) == 0, f"invalid_genes={bad_genes}")
    else:
        _add("05_valid_gene_identifiers", True, "public_rna_df empty (no invalid genes)")

    # 6. Exact score arithmetic consistency (including zeroed rows!)
    if not all_v2.empty:
        max_diff = float(all_v2["arithmetic_check_diff"].abs().max())
        _add("06_exact_score_arithmetic", max_diff <= 1e-4, f"max_abs_arithmetic_diff={max_diff}")

    # 7. Monotonic score order within each confidence tier (no LOW-tier inversions!)
    invs = 0
    if not v2_queue_df.empty:
        for tier in ("MODERATE", "LOW", "INSUFFICIENT_EVIDENCE"):
            sub = v2_queue_df[v2_queue_df["confidence_tier_v2"] == tier]
            sc = sub["v2_score"].astype(float).tolist()
            invs += sum(1 for i in range(len(sc) - 1) if sc[i] < sc[i + 1] - 1e-9)
    _add("07_monotonic_within_tier_ranking", invs == 0, f"within_tier_score_inversions={invs}")

    # 8. Fail-closed safety states & no zero-risk missing safety
    if not all_v2.empty:
        bad_states = sorted(set(all_v2["safety_state"].astype(str)) - ALLOWED_SAFETY_STATES)
        miss_zero = all_v2[
            (all_v2["destination_v2"] == "PRIORITIZATION_QUEUE")
            & (all_v2["hypothesis_path_type"] == "DIRECT_DRUG_TO_ANTIGEN_RNA")
            & (all_v2["safety_state"] == "RISK_DATA_MISSING")
            & (all_v2["eff_safety_penalty"] <= 0.0)
            & (all_v2["v2_score"] > 0.0)
        ]
        _add("08_fail_closed_safety_states", (not bad_states) and miss_zero.empty, f"bad_states={bad_states}; unpenalized_missing_safety={len(miss_zero)}")

    # 9. Zero CellGemma weight & zero primary-potency restoration weight
    if not all_v2.empty:
        cg_nz = int((all_v2["cellgemma_weight"].astype(float) != 0.0).sum())
        pot_nz = int((all_v2["potency_restoration_weight"].astype(float) != 0.0).sum())
        _add("09_zero_cellgemma_and_potency_weight", cg_nz == 0 and pot_nz == 0, f"cg_nonzero={cg_nz}; potency_nonzero={pot_nz}")

    # 10. Strict post-treatment surface-protein boundary & L1-L7 cap
    if not all_v2.empty:
        bad_surf = int((all_v2["post_treatment_surface_protein_status"] != "NOT_EXPERIMENTALLY_MEASURED").sum())
        bad_lvl = int(all_v2["scientific_evidence_level"].astype(str).str.startswith(("L3", "L4", "L5", "L6", "L7")).sum())
        _add("10_no_unproven_surface_or_L3plus", bad_surf == 0 and bad_lvl == 0, f"bad_surface_status={bad_surf}; bad_L3plus={bad_lvl}")

    # 11. Biological replicate validation (no n < 2 claimed statistically significant)
    if not public_rna_df.empty:
        under_sig = public_rna_df[
            (public_rna_df["n_bio_reps_per_arm"].astype(int) < 2)
            & (public_rna_df["evidence_label"].isin(["RNA_UP", "RNA_DOWN"]))
        ]
        _add("11_biological_replicate_guard", under_sig.empty, f"underpowered_n1_significant_calls={len(under_sig)}")
    else:
        _add("11_biological_replicate_guard", True, "no rows")

    # 12. Strict 7-category modality matrix separation (no total lysate mislabeled as surface!)
    if not modality_matrix_df.empty:
        cat_s = modality_matrix_df["modality_category"].astype(str)
        mis = modality_matrix_df[
            cat_s.str.contains("SURFACE", na=False)
            & ~cat_s.str.contains("NOT_SURFACE", na=False)
            & (modality_matrix_df["dataset_id"].astype(str).str.contains("CCLE", na=False))
        ]
        _add("12_rna_protein_surface_separation", mis.empty, f"ccle_mislabeled_surface={len(mis)}")
    else:
        _add("12_rna_protein_surface_separation", True, "no rows")

    # 13. Patient-level cohort pairing check (GSE222685 paired Dx/Rel)
    if not patient_df.empty and "analysis_design" in patient_df.columns:
        bad_pair = patient_df[
            (patient_df["dataset_id"] == "GSE222685")
            & (patient_df["analysis_design"] != "PAIRED_PATIENT_DX_VS_RELAPSE")
        ]
        _add("13_patient_pairing_integrity", bad_pair.empty, f"unpaired_gse222685_rows={len(bad_pair)}")
    else:
        _add("13_patient_pairing_integrity", True, "no paired rows to validate")

    # 14. Ranking stability check from sensitivity analysis
    if not sensitivity_df.empty:
        wp = sensitivity_df[sensitivity_df["category"] == "weight_perturbation"]
        stable = (not wp.empty) and float(wp.iloc[0]["spearman_rank_corr_vs_base"]) >= 0.85
        _add("14_ranking_stability_pm25", stable, f"median_rho={wp.iloc[0]['spearman_rank_corr_vs_base'] if not wp.empty else None}", severity="WARNING")
    else:
        _add("14_ranking_stability_pm25", False, "sensitivity_df empty", severity="WARNING")

    # 15. Duplicate dataset accessions check inside newly downloaded manifest
    dl_manifest = repo_root / "data" / "raw" / "geo" / "phase46_47" / "download_manifest_phase46_47.json"
    if dl_manifest.exists():
        dm = json.loads(dl_manifest.read_text(encoding="utf-8"))
        fnames = [x["filename"] for x in dm.get("files", [])]
        dups = len(fnames) - len(set(fnames))
        bad_dl = 0
        for x in dm.get("files", []):
            p = repo_root / x["path"]
            if (not p.exists()) or (_sha256(p) != x["sha256"]):
                bad_dl += 1
        _add("15_new_dataset_provenance_checksums", dups == 0 and bad_dl == 0, f"files={len(fnames)}; dup_names={dups}; hash_mismatches={bad_dl}")
    else:
        _add("15_new_dataset_provenance_checksums", True, "no new download manifest present", severity="INFO")

    # 16. Historical manifest integrity (P27-P45)
    targets = sorted(
        mf for mf in (repo_root / "reports").glob("phase*/*manifest*.json")
        if mf.parent.name.replace("phase", "").isdigit() and int(mf.parent.name.replace("phase", "")) in range(27, 46)
    )
    for extra in [
        repo_root / "reports" / "phase28" / "phase28_provenance_report.json",
        repo_root / "reports" / "phase29" / "phase29_provenance_report.json",
    ]:
        if extra.exists():
            targets.append(extra)
    targets = sorted(set(targets))
    ok_cnt = bad_cnt = miss_cnt = 0
    for mf in targets:
        entries: list[tuple[str, str]] = []
        _extract_hash_entries(json.loads(mf.read_text(encoding="utf-8")), entries)
        for rel, exp in dict.fromkeys(entries):
            p = repo_root / rel
            if not p.exists():
                p2 = mf.parent / rel
                p = p2 if p2.exists() else p
            if not p.exists():
                miss_cnt += 1
            elif _sha256(p) == exp:
                ok_cnt += 1
            else:
                bad_cnt += 1
    _add("16_historical_manifests_intact", bad_cnt == 0 and miss_cnt == 0, f"manifests={len(targets)}; ok={ok_cnt}; bad={bad_cnt}; miss={miss_cnt}")

    crit_fails = [c for c in checks if not c["passed"] and c["severity"] == "CRITICAL"]
    return {
        "all_critical_passed": len(crit_fails) == 0,
        "total_checks": len(checks),
        "passed_checks": sum(1 for c in checks if c["passed"]),
        "critical_failures": len(crit_fails),
        "checks": checks,
    }
