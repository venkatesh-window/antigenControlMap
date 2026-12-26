"""Comprehensive Phase 38 unit tests: PyDESeq2 adapter, upload workflow, safeguards, and UI."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd
import pytest

from src.pipeline.phase38 import (
    BulkRNASeqValidationError,
    build_independent_evidence_comparison,
    execute_confirmed_upload_analysis,
    load_phase38_dashboard_state,
    run_bulk_rnaseq_deseq2,
    stage_and_validate_uploads,
    validate_bulk_rnaseq_inputs,
)
from tests.phase37.fixture_builder import write_synthetic_package
from tests.phase38.fixture_builder import write_synthetic_bulk_rnaseq

ROOT = Path(__file__).resolve().parents[2]


def _dir_hashes(folder: Path) -> dict[str, str]:
    return {
        fp.name: hashlib.sha256(fp.read_bytes()).hexdigest()
        for fp in sorted(folder.iterdir())
        if fp.is_file()
    }


def test_valid_deseq2_workflow_reproducibility_and_raw_immutability(tmp_path: Path) -> None:
    in_dir = tmp_path / "bulk_in"
    out1 = tmp_path / "bulk_out1"
    out2 = tmp_path / "bulk_out2"
    write_synthetic_bulk_rnaseq(in_dir, n_genes=120, n_bio_reps=4, with_batch=True, seed=42)
    before = _dir_hashes(in_dir)

    res1 = run_bulk_rnaseq_deseq2(
        in_dir / "bulk_rnaseq_counts.csv",
        in_dir / "bulk_rnaseq_metadata.csv",
        out1,
        data_provenance_class="SYNTHETIC_TEST_FIXTURE",
        sha256_file=in_dir / "sha256sums.txt",
        n_cpus=1,
    )
    after = _dir_hashes(in_dir)
    assert before == after, "Raw bulk RNA-seq input files were mutated!"
    assert res1["is_real_experimental_data"] is False
    assert res1["config"]["design_formula"] == "~batch + condition"
    assert res1["config"]["bio_reps_per_condition"] == {"panobinostat": 4, "vehicle": 4}
    assert res1["config"]["sha256_verified"] is True
    assert res1["phase29_scores_modified"] is False

    # Target-antigen summary explicitly tracks CD22 & MS4A1 synthetic UP, NOT surface protein
    ag_map = {r["target_antigen"]: r for r in res1["target_antigens"]}
    assert ag_map["CD22"]["evidence_label"] == "RNA_UP"
    assert ag_map["MS4A1"]["evidence_label"] == "RNA_UP"
    assert ag_map["CD22"]["surface_protein_status"] == "NOT_MEASURED_BY_RNASEQ"

    # Expected artifacts & output SHA-256 manifest
    for fn in (
        "deseq2_results_full.csv",
        "deseq2_normalized_counts.csv",
        "deseq2_target_antigens_summary.csv",
        "deseq2_sample_metadata.csv",
        "pca_coordinates.csv",
        "sample_distance_matrix.csv",
        "analysis_config.json",
        "software_versions.json",
        "execution.log",
        "input_sha256_manifest.json",
        "output_sha256_manifest.json",
        "phase38_deseq2_results.json",
        "phase38_reproducibility_summary.md",
        "figures/fig1_bulk_rnaseq_pca.png",
        "figures/fig2_bulk_rnaseq_sample_distance_heatmap.png",
        "figures/fig3_bulk_rnaseq_volcano.png",
    ):
        assert (out1 / fn).exists(), f"Missing artifact: {fn}"

    out_man = json.loads((out1 / "output_sha256_manifest.json").read_text(encoding="utf-8"))
    for it in out_man["output_files"]:
        fp = out1 / it["path"]
        assert hashlib.sha256(fp.read_bytes()).hexdigest() == it["sha256"]

    # Software version & synthetic watermark checks
    sw = json.loads((out1 / "software_versions.json").read_text(encoding="utf-8"))
    assert sw["pydeseq2"] != "NOT_INSTALLED"
    assert "SYNTHETIC TEST FIXTURE" in (out1 / "phase38_reproducibility_summary.md").read_text(encoding="utf-8")

    # Deterministic reproducibility across two runs
    run_bulk_rnaseq_deseq2(
        in_dir / "bulk_rnaseq_counts.csv",
        in_dir / "bulk_rnaseq_metadata.csv",
        out2,
        data_provenance_class="SYNTHETIC_TEST_FIXTURE",
        n_cpus=1,
    )
    assert (out1 / "deseq2_results_full.csv").read_text(encoding="utf-8") == (
        out2 / "deseq2_results_full.csv"
    ).read_text(encoding="utf-8")


def test_validation_rejects_bad_counts_ids_metadata_confounding_and_checksums(tmp_path: Path) -> None:
    d = tmp_path / "base"
    write_synthetic_bulk_rnaseq(d, n_genes=60, n_bio_reps=3, with_batch=True)
    cdf = pd.read_csv(d / "bulk_rnaseq_counts.csv")
    mdf = pd.read_csv(d / "bulk_rnaseq_metadata.csv")

    # 1. Normalized filename hint (TPM/FPKM/VST)
    v_tpm = validate_bulk_rnaseq_inputs(cdf, mdf, filename_hint="expression_tpm_matrix.csv")
    assert not v_tpm["valid"] and any("normalized" in e.lower() for e in v_tpm["errors"])

    # 2. Fractional counts
    c_frac = cdf.astype({cdf.columns[1]: float})
    c_frac.iloc[0, 1] = 12.5
    v_frac = validate_bulk_rnaseq_inputs(c_frac, mdf)
    assert not v_frac["valid"] and any("fractional" in e.lower() for e in v_frac["errors"])

    # 3. Negative counts
    c_neg = cdf.copy()
    c_neg.iloc[0, 1] = -3
    v_neg = validate_bulk_rnaseq_inputs(c_neg, mdf)
    assert not v_neg["valid"] and any("negative" in e.lower() for e in v_neg["errors"])

    # 4. Duplicate gene IDs
    c_dupg = pd.concat([cdf, cdf.iloc[[0]]], ignore_index=True)
    v_dupg = validate_bulk_rnaseq_inputs(c_dupg, mdf)
    assert not v_dupg["valid"] and any("duplicate gene" in e.lower() for e in v_dupg["errors"])

    # 5. Duplicate sample IDs in metadata
    m_dups = pd.concat([mdf, mdf.iloc[[0]]], ignore_index=True)
    v_dups = validate_bulk_rnaseq_inputs(cdf, m_dups)
    assert not v_dups["valid"] and any("duplicate sample_id" in e.lower() for e in v_dups["errors"])

    # 6. Missing metadata column
    v_missm = validate_bulk_rnaseq_inputs(cdf, mdf.drop(columns=["bio_rep_id"]))
    assert not v_missm["valid"] and any("bio_rep_id" in e for e in v_missm["errors"])

    # 7. Confounded batch/condition design
    dc = tmp_path / "conf"
    write_synthetic_bulk_rnaseq(dc, n_genes=60, n_bio_reps=3, confounded_batch=True)
    vc = validate_bulk_rnaseq_inputs(pd.read_csv(dc / "bulk_rnaseq_counts.csv"), pd.read_csv(dc / "bulk_rnaseq_metadata.csv"))
    assert not vc["valid"] and any("confounded" in e.lower() for e in vc["errors"])

    # 8. Insufficient biological replicates (n=2 < 3)
    d2 = tmp_path / "n2"
    write_synthetic_bulk_rnaseq(d2, n_genes=60, n_bio_reps=2, with_batch=False)
    v2 = validate_bulk_rnaseq_inputs(pd.read_csv(d2 / "bulk_rnaseq_counts.csv"), pd.read_csv(d2 / "bulk_rnaseq_metadata.csv"))
    assert not v2["valid"] and any("insufficient biological replicates" in e.lower() for e in v2["errors"])

    # 9. Missing sample group (only 1 condition)
    m_one = mdf[mdf["condition"] == "vehicle"].copy()
    v_one = validate_bulk_rnaseq_inputs(cdf[["gene_id"] + m_one["sample_id"].tolist()], m_one)
    assert not v_one["valid"] and any("at least 2 experimental condition" in e.lower() for e in v_one["errors"])

    # 10. Checksum mismatch
    dm = tmp_path / "mismatch"
    write_synthetic_bulk_rnaseq(dm, n_genes=60, n_bio_reps=3, with_batch=False)
    (dm / "bulk_rnaseq_metadata.csv").write_text(
        (dm / "bulk_rnaseq_metadata.csv").read_text(encoding="utf-8") + "\n", encoding="utf-8"
    )
    with pytest.raises(BulkRNASeqValidationError) as exc_m:
        run_bulk_rnaseq_deseq2(
            dm / "bulk_rnaseq_counts.csv",
            dm / "bulk_rnaseq_metadata.csv",
            tmp_path / "out_mm",
            data_provenance_class="SYNTHETIC_TEST_FIXTURE",
            sha256_file=dm / "sha256sums.txt",
        )
    assert "SHA-256 mismatch" in str(exc_m.value)


def test_upload_workflow_security_provenance_gate_and_unpooled_comparison(tmp_path: Path) -> None:
    # Block executable file upload and path traversal
    bad_up = stage_and_validate_uploads(
        {"evil.py": b"print('hi')", "../escape.csv": b"a,b\n1,2\n"},
        tmp_path / "stage_bad",
    )
    assert not bad_up["valid_for_analysis"]
    assert any("unsupported file extension" in e.lower() for e in bad_up["errors"])
    assert any("unsafe filename" in e.lower() for e in bad_up["errors"])

    # Combined Phase 37 + Phase 38 valid synthetic upload
    p37_dir = tmp_path / "p37_in"
    p38_dir = tmp_path / "p38_in"
    write_synthetic_package(p37_dir, scenario="surface_only_no_cart", n_pairs=4, include_cart=False)
    write_synthetic_bulk_rnaseq(p38_dir, n_genes=100, n_bio_reps=4, with_batch=True, seed=99)

    # Combine checksum manifests cleanly for uploaded bundle
    combined_bytes: dict[str, bytes] = {}
    sha_lines: list[str] = []
    for folder in (p37_dir, p38_dir):
        for fp in sorted(folder.glob("*.csv")):
            b = fp.read_bytes()
            combined_bytes[fp.name] = b
            sha_lines.append(f"{hashlib.sha256(b).hexdigest()}  {fp.name}")
    combined_bytes["sha256sums.txt"] = ("\n".join(sha_lines) + "\n").encode("utf-8")

    rep = stage_and_validate_uploads(combined_bytes, tmp_path / "stage_ok")
    assert rep["valid_for_analysis"], rep["errors"]
    assert rep["provenance_auto_assigned"] is False
    assert rep["sha256_verified"] is True
    assert rep["phase37_ready"] is True
    assert rep["bulk_rnaseq_ready"] is True

    # Must block execution without explicit confirmation or provenance
    with pytest.raises(BulkRNASeqValidationError):
        execute_confirmed_upload_analysis(
            rep, tmp_path / "blocked1", provenance_class="SYNTHETIC_TEST_FIXTURE", explicit_user_confirmation=False
        )
    with pytest.raises(BulkRNASeqValidationError):
        execute_confirmed_upload_analysis(
            rep, tmp_path / "blocked2", provenance_class=None, explicit_user_confirmation=True
        )

    # Confirmed execution runs both pipelines independently without pooling RNA-seq & RT-qPCR
    run_res = execute_confirmed_upload_analysis(
        rep,
        tmp_path / "confirmed_out",
        provenance_class="SYNTHETIC_TEST_FIXTURE",
        explicit_user_confirmation=True,
    )
    assert run_res["phase37_executed"] is True
    assert run_res["bulk_rnaseq_executed"] is True
    comp = pd.DataFrame(run_res["evidence_comparison"])
    assert (comp["pooled_with_other_modalities"] == False).all()
    cd22_slots = set(comp.loc[comp["target_antigen"] == "CD22", "modality_slot"].tolist())
    assert "A_BULK_RNASEQ_DESEQ2" in cd22_slots
    assert any(s.startswith("B_RTQPCR") for s in cd22_slots)
    assert any(s.startswith("C_SURFACE_FLOW") for s in cd22_slots)
    assert "D_CELL_HEALTH" in cd22_slots
    assert "E_CART_FUNCTIONAL" in cd22_slots

    # Empty comparison keeps missing modalities explicit
    empty_comp = build_independent_evidence_comparison(None, None)
    assert (empty_comp["status_or_label"] == "MISSING_NOT_PROVIDED").all()


def test_dashboard_loader_block_7_tabs_and_phase29_frozen(tmp_path: Path) -> None:
    st_empty = load_phase38_dashboard_state(reports_dir=tmp_path / "none")
    assert st_empty["status"] == "AWAITING_REAL_BULK_RNASEQ_DATA"
    assert st_empty["is_real_experimental_data"] is False

    fake_dir = tmp_path / "rep" / "phase38" / "runtime_real_run"
    fake_dir.mkdir(parents=True)
    (fake_dir / "phase38_deseq2_results.json").write_text(
        json.dumps({"data_provenance_class": "SYNTHETIC_TEST_FIXTURE"}), encoding="utf-8"
    )
    st_blk = load_phase38_dashboard_state(reports_dir=tmp_path / "rep")
    assert st_blk["status"] == "BLOCKED_NON_REAL_DATA"
    assert st_blk["payload"] is None

    # Synthetic guard forbids writing into non-test experimental/ directory
    d = tmp_path / "guard"
    write_synthetic_bulk_rnaseq(d, n_genes=40, n_bio_reps=3, with_batch=False)
    with pytest.raises(BulkRNASeqValidationError):
        run_bulk_rnaseq_deseq2(
            d / "bulk_rnaseq_counts.csv",
            d / "bulk_rnaseq_metadata.csv",
            ROOT / "data" / "experimental",
            data_provenance_class="SYNTHETIC_TEST_FIXTURE",
        )

    # Headless Streamlit AppTest verifies all 7 tabs render cleanly without altering Phase 29 KPIs
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(ROOT / "dashboard/pages/phase29_drug_prioritization_page.py"), default_timeout=30)
    at.run()
    assert not at.exception, f"AppTest raised: {at.exception}"
    tab_labels = [t.label for t in at.tabs]
    assert any("Phase 38 Bulk RNA-seq" in lbl for lbl in tab_labels)
    assert any("Phase 37 Experimental Validation" in lbl for lbl in tab_labels)
    assert any("Phase 35 Supplemental Safety & Baseline Context" in lbl for lbl in tab_labels)
    metric_vals = [m.value for m in at.metric]
    for exp in ("296", "268", "224", "70", "AWAITING_REAL_BULK_RNASEQ_DATA"):
        assert exp in metric_vals

    # Zero hardcoded Windows paths in Phase 38 source code
    for fp in sorted((ROOT / "src" / "pipeline" / "phase38").glob("*.py")):
        assert re.search(r"[A-Za-z]:\\Users\\", fp.read_text(encoding="utf-8")) is None

    # Verify frozen Phase 29 scores unchanged
    prio = pd.read_csv(ROOT / "reports/phase29/phase29_candidate_prioritization.csv")
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::CD22", "conservative_score_0_to_0_70"].iloc[0]) == 0.355
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::MS4A1", "conservative_score_0_to_0_70"].iloc[0]) == 0.355
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::DEXAMETHASONE::CD33", "conservative_score_0_to_0_70"].iloc[0]) == 0.12
    assert (prio["cellgemma_weight"].astype(float) == 0.0).all()
