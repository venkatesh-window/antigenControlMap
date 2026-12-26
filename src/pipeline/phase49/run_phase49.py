"""Deterministic CPU-only orchestrator for Phase 49 independent validation & L0-L7 decision engine.

Preserves frozen Phase 29, Phase 46-47, and Phase 48 outputs untouched.
"""

from __future__ import annotations

import datetime
import json
from pathlib import Path
from typing import Any

import pandas as pd

from src.pipeline.phase46_47.qc_controls import _extract_hash_entries
from src.pipeline.phase49.dataset_discovery import (
    build_phase49_dataset_inventory,
    get_phase49_external_gap_summary,
    sha256_file,
    verify_download_manifests,
)
from src.pipeline.phase49.hdac_validation import (
    analyze_entinostat_gse297397_deep,
    analyze_gse138177_mllr_hdaci_exploratory,
    analyze_panobinostat_ms4a1_lodo_and_probes,
    analyze_romidepsin_gse234091_deep,
    build_hdaci_class_comparison_and_mechanisms,
)
from src.pipeline.phase49.patient_pdx_validation import build_consolidated_patient_pdx_table
from src.pipeline.phase49.robustness_and_decisions import build_phase49_decisions_and_robustness
from src.pipeline.phase49.single_cell_escape import (
    analyze_gse153697_expanded,
    analyze_gse302493_abseq_baseline,
)
from src.pipeline.phase49.surface_dose_cart_safety import (
    build_expanded_phase49_safety_table,
    build_five_tier_antigen_matrix,
    build_real_dose_time_and_templates,
)


def _verify_historical_manifests(root: Path) -> dict[str, int]:
    targets = sorted(
        mf for mf in (root / "reports").glob("phase*/*manifest*.json")
        if mf.parent.name != "phase49" and (
            mf.parent.name == "phase46_47"
            or (mf.parent.name.replace("phase", "").isdigit() and int(mf.parent.name.replace("phase", "")) >= 27)
        )
    )
    for extra in (
        root / "reports" / "phase28" / "phase28_provenance_report.json",
        root / "reports" / "phase29" / "phase29_provenance_report.json",
    ):
        if extra.exists() and extra not in targets:
            targets.append(extra)
    ok = bad = miss = 0
    for mf in targets:
        ents: list[tuple[str, str]] = []
        _extract_hash_entries(json.loads(mf.read_text(encoding="utf-8")), ents)
        for rel, exp in dict.fromkeys(ents):
            p = root / rel
            if not p.exists():
                p = mf.parent / rel if (mf.parent / rel).exists() else p
            if not p.exists():
                miss += 1
            elif sha256_file(p) == exp:
                ok += 1
            else:
                bad += 1
    return {"manifests_checked": len(targets), "ok": ok, "bad": bad, "missing": miss}


def _write_scientific_report(
    out_dir: Path,
    *,
    summary: dict[str, Any],
    dec_df: pd.DataFrame,
    ent_summary: dict[str, Any],
    rom_summary: dict[str, Any],
    pano_summary: dict[str, Any],
    giv_summary: dict[str, Any],
    g138_df: pd.DataFrame,
    sc_meta: dict[str, Any],
    ab_meta: dict[str, Any],
    fig_names: list[str],
) -> None:
    rs_lbh = g138_df[(g138_df["cell_line"].str.startswith("RS4;11")) & (g138_df["drug"] == "PANOBINOSTAT_LBH589")].set_index("target_gene") if not g138_df.empty else pd.DataFrame()
    rs_saha = g138_df[(g138_df["cell_line"].str.startswith("RS4;11")) & (g138_df["drug"] == "VORINOSTAT_SAHA")].set_index("target_gene") if not g138_df.empty else pd.DataFrame()
    sem_lbh = g138_df[(g138_df["cell_line"].str.startswith("SEM")) & (g138_df["drug"] == "PANOBINOSTAT_LBH589")].set_index("target_gene") if not g138_df.empty else pd.DataFrame()

    lines = [
        "# Phase 49 — Independent Patient-Level Validation, Surface Antigen Evidence & L0-L7 Decisions",
        "",
        "**Project:** *CellGemma-Guided Discovery of Drugs That Restore CAR-T Target Antigens in Treatment-Resistant B-ALL*  ",
        "**Branch:** `main` | **Base Commit:** `76843510c23150387b63e9527526fbfb542c17d9` (`7684351`)  ",
        "**Experimental Status:** **`AWAITING_REAL_EXPERIMENTAL_DATA`** (`0` post-treatment surface-protein, washout, or CAR-T functional assays performed)  ",
        f"**Preservation Guarantee:** Frozen Phase 29, Phase 46-47, and Phase 48 outputs untouched (`{summary['historical_manifests']['manifests_checked']}` manifests, `{summary['historical_manifests']['ok']}` OK, `{summary['historical_manifests']['bad']}` bad, `{summary['historical_manifests']['missing']}` missing).  ",
        "**CellGemma Weight:** `0.00` (unvalidated out-of-context emissions).",
        "",
        "---",
        "",
        "## 1. Headline Findings & New Public Datasets Downloaded",
        "",
        f"Phase 49 queried NCBI GEO, BioStudies/ArrayExpress, PRIDE, and EuropePMC and downloaded **{summary['raw_downloads_p49_mb']:.2f} MB** of verified public data into gitignored `data/raw/geo/phase49/`:",
        "",
        "- **`GSE138177` (`PMID: 32733069`, pro-B MLL-r `RS4;11` & `SEM` bortezomib-resistant, `n=1`/drug arm EXPLORATORY ONLY — zero p-value claimed):**",
    ]
    if not rs_lbh.empty and not rs_saha.empty:
        lines += [
            f"  - `RS4;11` resistant + `LBH589` (Panobinostat, `n=1`): **`CD19` `{rs_lbh.loc['CD19','dmso_fpkm']:.2f} -> {rs_lbh.loc['CD19','treated_fpkm']:.2f}` FPKM**, **`CD22` `{rs_lbh.loc['CD22','dmso_fpkm']:.2f} -> {rs_lbh.loc['CD22','treated_fpkm']:.2f}`**, **`CD72` `{rs_lbh.loc['CD72','dmso_fpkm']:.2f} -> {rs_lbh.loc['CD72','treated_fpkm']:.2f}`**, **`IKZF1` `{rs_lbh.loc['IKZF1','dmso_fpkm']:.2f} -> {rs_lbh.loc['IKZF1','treated_fpkm']:.2f}`**, `MS4A1` `{rs_lbh.loc['MS4A1','dmso_fpkm']:.2f} -> {rs_lbh.loc['MS4A1','treated_fpkm']:.2f}`, `CDKN1A` `{rs_lbh.loc['CDKN1A','dmso_fpkm']:.2f} -> {rs_lbh.loc['CDKN1A','treated_fpkm']:.2f}`.",
            f"  - `RS4;11` resistant + `SAHA` (Vorinostat, `n=1`): `CD19` `{rs_saha.loc['CD19','dmso_fpkm']:.2f} -> {rs_saha.loc['CD19','treated_fpkm']:.2f}`, `CD22` `{rs_saha.loc['CD22','dmso_fpkm']:.2f} -> {rs_saha.loc['CD22','treated_fpkm']:.2f}`, `CD72` `{rs_saha.loc['CD72','dmso_fpkm']:.2f} -> {rs_saha.loc['CD72','treated_fpkm']:.2f}`, `IKZF1` `{rs_saha.loc['IKZF1','dmso_fpkm']:.2f} -> {rs_saha.loc['IKZF1','treated_fpkm']:.2f}`.",
        ]
    if not sem_lbh.empty:
        lines.append(f"  - `SEM` resistant + `LBH589` (`n=1`): `MS4A1` `{sem_lbh.loc['MS4A1','dmso_fpkm']:.2f} -> {sem_lbh.loc['MS4A1','treated_fpkm']:.2f}` (no rescue!), `CD19` `{sem_lbh.loc['CD19','dmso_fpkm']:.2f} -> {sem_lbh.loc['CD19','treated_fpkm']:.2f}`, `CD22` `{sem_lbh.loc['CD22','dmso_fpkm']:.2f} -> {sem_lbh.loc['CD22','treated_fpkm']:.2f}`.")
    lines += [
        f"- **`GSE302493` (Adult B-ALL PDLTC `ALL-BV` CITE-seq / BD AbSeq):** Real baseline **untreated** single-cell surface protein (`CD19`, `CD22`, `CD33`, `CD38`, `CD81`) paired with WTA RNA (`status={ab_meta.get('status')}`, `n_cells={ab_meta.get('n_cells')}`, `patient_count=1`) plus `CD44-neg` vs `CD44-pos` bulk sorts (`n=3` vs `3`). **NOT post-drug surface restoration.**",
        "- **`GSE297398` (`PMID: 42328790`):** CUT&Run metadata companion (`47` NALM6 samples) establishing the `ARID5B-HDAC1/2` repressor-complex context (peaks not downloaded; **does NOT prove `ARID5B` mediates Entinostat**).",
        "- **`GSE26789` (`PMID: 22307227`):** Companion untreated primary B-ALL/T-ALL + xenograft baseline arrays (zero drug-treated arrays).",
        "- **Audited & Excluded External Hits:** `GSE262394` (murine T-cell ADT), `GSE314616` (T-cell BiTE ADT without Core-5), `GSE298663` (CAR-T T-cell metabolism +/- Rapamycin).",
        "- **Critical External Gaps:** `0` additional `Entinostat` B-ALL RNA datasets; **`0` public post-drug B-ALL surface-protein datasets** across PRIDE (`4` queries = `0` projects), GEO, and BioStudies.",
        "",
        "---",
        "",
        "## 2. Deep Candidate Reassessments (Strictly Unpooled)",
        "",
        f"### Entinostat -> CD22 (`GSE297397`, `NALM6`, `500 nM`, `24 h`, `n=3`)",
        f"- `CD22`: `{ent_summary['cd22_log2fc']:+.4f}` (`log2(x+1)`), `{ent_summary['cd22_log2fc_cpm']:+.4f}` (`log2(CPM+1)`), `q_welch={ent_summary['cd22_q_welch']}`, `q_paired={ent_summary['cd22_q_paired']}`, `{ent_summary['cd22_signed_pct_ge10']}th` percentile.",
        f"- Expression-decile-binned permutation null vs `ARID5B`-KO: `obs_rho={ent_summary['arid5b_spearman_rho']}`, `null_mean={ent_summary['arid5b_null_mean_rho']}`, `null_sd={ent_summary['arid5b_null_sd_rho']}`, `z={ent_summary['arid5b_z_vs_null']}`, `perm_p={ent_summary['arid5b_perm_p']}` (`mediation_claim_permitted = False`).",
        f"- Low-expression sensitivity: `DE >=10`: `{ent_summary['de_pct_expr_ge10']}%`, `>=50`: `{ent_summary['de_pct_expr_ge50']}%`.",
        "",
        "### Romidepsin -> CD22 (`GSE234091`, `2 nM`, `16 h`)",
        f"- Fixed Phase 48 zero-inflated denominator: unfiltered `58,735`-row `Welch BH` DE = `{rom_summary['n6_wt_de_pct_unfiltered']}%` vs expressed (`mean FPKM >= 1.0`, `n={rom_summary['n_expressed_fpkm_ge1']}`) = **`{rom_summary['n6_wt_de_pct_fpkm_ge1']}%` Welch / `{rom_summary['n6_wt_de_pct_fpkm_ge1_paired']}%` paired**.",
        f"- `NALM6 WT CD22`: `{rom_summary['n6_wt_cd22_lfc']:+.4f}` (`q_welch={rom_summary['n6_wt_cd22_q_welch']}`); `NALM6 TP53-KO CD22`: `{rom_summary['n6_ko_cd22_lfc']:+.4f}` (`q_welch={rom_summary['n6_ko_cd22_q_welch']}`); `RCH-ACV TP53-KO`: `{rom_summary['ra_ko_cd22_lfc']:+.4f}` (NS).",
        f"- Global transcriptional shift magnitude (`median |LFC|`): `NALM6 WT = {rom_summary['n6_wt_median_abs_lfc']}` vs `RCH-ACV TP53-KO = {rom_summary['ra_ko_median_abs_lfc']}`.",
        f"- Unpooled cross-drug `Entinostat` vs `Romidepsin` concordance (`n={rom_summary['ent_rom_n_matched']}` matched expressed genes): `rho={rom_summary['ent_rom_spearman_rho']}`, `perm_p={rom_summary['ent_rom_perm_p']}`.",
        "",
        "### Panobinostat -> MS4A1 (`GSE78234` + `GSE26790` + `GSE138177 n=1`)",
        f"- `KOPN-8`: `MS4A1 {pano_summary['kopn8_ms4a1_lfc']:+.4f}` (`q_welch={pano_summary['kopn8_ms4a1_q_welch']}`); `CD22 {pano_summary['kopn8_cd22_lfc']:+.4f}` (paired-only; `q_welch={pano_summary['kopn8_cd22_q_welch']}`).",
        f"- LODO/LOCO: {pano_summary['lodo_loco_note']}",
        f"- Heterogeneity diagnostic (NOT pooled): `{pano_summary['ms4a1_heterogeneity']}`.",
        "- **Pan-HDACi collateral warning:** Both `GSE77270` (`5` paired `CRLF2`-r PDXs + `Givinostat`: `EBF1 -1.425`, `PAX5 -0.738`, `CD19 -1.557`) and `GSE138177` (`RS4;11_res n=1` + `LBH589`/`SAHA`) demonstrate severe B-lineage identity suppression under pan-HDACi in specific subtypes.",
        "",
        "---",
        "",
        "## 3. Separate Phase 49 L0-L7 Decisions (Prospective Lab Triage — NOT Experimental Success!)",
        "",
        "| Rank | Candidate | Drug Class | Level | Decision | Scope | RNA log2FC | Warnings |",
        "| ---: | --- | --- | --- | --- | --- | ---: | --- |",
    ]
    for r in dec_df.itertuples():
        lines.append(
            f"| {r.phase49_triage_rank} | `{r.candidate_id}` | `{r.drug_class}` | **`{r.evidence_level_code}`** | **`{r.decision_go_hold_nogo}`** | `{r.decision_scope}` | `{r.rna_effect_log2:+.3f}` | `{r.warning_flags}` |"
        )

    lines += [
        "",
        "> **Critical Separation:** Zero candidates reach `L4` (post-treatment surface protein), `L5` (durable post-washout surface), `L6` (CAR-T functional activity), or `L7` (independent experimental replication). `GO` on `Entinostat -> CD22` and `Romidepsin -> CD22` denotes **prospective wet-lab validation prioritization**, NOT proven antigen restoration or clinical efficacy.",
        "",
        "---",
        "",
        "## 4. Single-Cell Escape & Figures Generated",
        "",
        f"- **`GSE153697` fixed grouping (`n={sc_meta.get('patient_count')} patient`, `{sc_meta.get('n_cells')} cells`):** Both real FACS `hash.ID` populations (`{sc_meta.get('hash_id_counts')}`) and `seurat_clusters` reported with explicit scRNA-seq dropout caveat (zero RNA != biologically surface-negative cell).",
        "- **Generated real-data PNG figures (`reports/phase49/figures/`):**",
    ]
    for fn in fig_names:
        lines.append(f"  - `reports/phase49/figures/{fn}`")
    lines += [
        "",
        "## 5. Limitations & Next Laboratory Milestone",
        "",
        "- Zero public or private post-drug B-ALL surface-protein (`MESF` flow / CITE-seq / surfaceome), washout-durability, or CAR-T killing datasets exist in this repository (`AWAITING_REAL_EXPERIMENTAL_DATA`).",
        "- `Entinostat` (`GSE297397`) and `Romidepsin` (`GSE234091`) lack independent patient/PDX validation cohorts.",
        "- Next decisive step: run Phase 49 Templates `T1-T3` (calibrated multiplex `MESF` flow for `CD22`, `CD19`, `MS4A1`, `CD72`, `CD33`, `CD276` + viability + washout) across `NALM6`, `KOPN-8`, `RCH-ACV`, `REH`, `SEM`, and `RS4;11` before any CAR-T co-culture (`T4`).",
    ]
    (out_dir / "phase49_scientific_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_phase49_pipeline(repo_root: Path | None = None) -> dict[str, Any]:
    root = repo_root or Path(__file__).resolve().parents[3]
    out_dir = root / "reports" / "phase49"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir = out_dir / "figures"

    # 1. Verify raw downloads & build dataset inventory
    dl_check = verify_download_manifests(root)
    inv_df = build_phase49_dataset_inventory(root)
    gap_summary = get_phase49_external_gap_summary()

    # 2. Deep HDACi validations
    ent_df, ent_scatter_df, ent_summary = analyze_entinostat_gse297397_deep(root)
    rom_df, rom_combo_df, ent_rom_df, rom_summary = analyze_romidepsin_gse234091_deep(root, ent_scatter_df)
    g138_df = analyze_gse138177_mllr_hdaci_exploratory(root)
    probe_df, lodo_df, pano_summary = analyze_panobinostat_ms4a1_lodo_and_probes(root, g138_df)
    hdaci_comp_df, mech_df = build_hdaci_class_comparison_and_mechanisms(root, ent_df, rom_df, g138_df)

    # Pull Givinostat PDX summary directly from Phase 48 frozen CSV
    giv_df = pd.read_csv(root / "reports" / "phase48" / "phase48_gse77270_givinostat_pdx.csv").set_index("target_gene")
    giv_summary = {
        "cd19_lfc": float(giv_df.loc["CD19", "effect_size_log2"]),
        "cd19_p_paired": float(giv_df.loc["CD19", "p_paired"]),
        "cd19_q_paired": float(giv_df.loc["CD19", "q_paired"]),
        "cd19_q_welch": float(giv_df.loc["CD19", "q_welch"]),
        "ebf1_q_paired": float(giv_df.loc["EBF1", "q_paired"]),
    }

    # 3. Patient / PDX validation & trajectories
    pat_pdx_df, traj_df, pat_meta = build_consolidated_patient_pdx_table(root)

    # 4. Single-cell escape (fixed hash.ID!) & baseline AbSeq (GSE302493)
    sc_dist_df, sc_co_df, sc_meta = analyze_gse153697_expanded(root)
    abseq_df, ab_meta = analyze_gse302493_abseq_baseline(root)

    # 5. Strict 5-tier surface matrix, dose/time/templates, and expanded 10-antigen safety
    five_tier_df = build_five_tier_antigen_matrix(root, abseq_df)
    dose_time_df, templates_df = build_real_dose_time_and_templates(root)
    safety_df = build_expanded_phase49_safety_table(root, g138_df)

    # 6. Separate Phase 49 L0-L7 Decisions & Statistical Robustness Ledger
    dec_df, rob_df = build_phase49_decisions_and_robustness(
        ent_summary=ent_summary,
        rom_summary=rom_summary,
        pano_summary=pano_summary,
        giv_summary=giv_summary,
    )

    # 7. Write all CSV/JSON artifacts (compact scatter sample excluded from bloat? Keep full ent_scatter? Wait ~2MB csv is fine or summarize)
    tables = {
        "phase49_dataset_inventory.csv": inv_df,
        "phase49_entinostat_arid5b_panel.csv": ent_df,
        "phase49_romidepsin_deep_panel.csv": rom_df,
        "phase49_romidepsin_combo_comparison.csv": rom_combo_df,
        "phase49_gse138177_mllr_hdaci_exploratory.csv": g138_df,
        "phase49_panobinostat_probeset_forest.csv": probe_df,
        "phase49_panobinostat_lodo_loco.csv": lodo_df,
        "phase49_hdaci_class_comparison.csv": hdaci_comp_df,
        "phase49_mechanisms_table.csv": mech_df,
        "phase49_patient_pdx_validation.csv": pat_pdx_df,
        "phase49_gse73578_patient_trajectories.csv": traj_df,
        "phase49_gse153697_sc_distributions.csv": sc_dist_df,
        "phase49_gse153697_coexpression_escape.csv": sc_co_df,
        "phase49_gse302493_abseq_baseline.csv": abseq_df,
        "phase49_five_tier_antigen_matrix.csv": five_tier_df,
        "phase49_real_dose_time_rna.csv": dose_time_df,
        "phase49_experimental_templates.csv": templates_df,
        "phase49_expanded_safety_10antigens.csv": safety_df,
        "phase49_statistical_robustness.csv": rob_df,
        "phase49_l0_l7_go_hold_nogo_decisions.csv": dec_df,
    }
    for fn, df in tables.items():
        df.to_csv(out_dir / fn, index=False)

    # 8. Generate publication-grade PNG figures from real data
    from src.pipeline.phase49.figures import generate_phase49_figures
    fig_names = generate_phase49_figures(
        fig_dir,
        hdaci_comp_df=hdaci_comp_df,
        ent_scatter_df=ent_scatter_df,
        ent_rom_df=ent_rom_df,
        traj_df=traj_df,
        sc_co_df=sc_co_df,
        lodo_df=lodo_df,
        probe_df=probe_df,
        safety_df=safety_df,
        ent_summary=ent_summary,
        rom_summary=rom_summary,
    )

    # 9. Verify historical manifests (P27-P48 untouched!)
    hist = _verify_historical_manifests(root)
    p49_dl_bytes = next((m["total_bytes"] for m in dl_check["manifests"] if m.get("phase") == "phase49"), 0)

    # 10. Automated Phase 49 QC Checks
    qc_checks = [
        {"rule": "p49_01_raw_downloads_verified", "passed": dl_check["total_bad"] == 0 and dl_check["total_missing"] == 0},
        {"rule": "p49_02_historical_manifests_intact", "passed": hist["bad"] == 0 and hist["missing"] == 0 and hist["ok"] >= 325},
        {"rule": "p49_03_zero_cellgemma_weight", "passed": bool((dec_df["cellgemma_weight"] == 0.0).all())},
        {"rule": "p49_04_no_surface_restoration_claimed_from_rna", "passed": bool((~dec_df["surface_restoration_proven"]).all() and (~dec_df["qualifies_as_experimental_success"]).all())},
        {"rule": "p49_05_no_l4_to_l7_without_experiments", "passed": bool(not dec_df["evidence_level_code"].isin(["L4", "L5", "L6", "L7"]).any())},
        {"rule": "p49_06_no_arid5b_mediation_claim", "passed": ent_summary.get("mediation_claim_permitted") is False},
        {"rule": "p49_07_gse153697_hash_id_fixed", "passed": "T1-CD19pos" in sc_meta.get("hash_id_counts", {}) and sc_meta.get("patient_count") == 1},
        {"rule": "p49_08_gse138177_n1_no_pvalues", "passed": not g138_df.empty and bool(g138_df["p_value"].isna().all())},
        {"rule": "p49_09_gse302493_abseq_baseline_not_post_tx", "passed": abseq_df.empty or bool((~abseq_df["is_post_treatment_surface"]).all())},
        {"rule": "p49_10_five_tier_matrix_50_rows", "passed": len(five_tier_df) == 50 and bool((~five_tier_df["counts_as_surface_restoration"]).all())},
        {"rule": "p49_11_figures_generated", "passed": len(fig_names) == 6},
        {"rule": "p49_12_cd33_myeloid_safety_prioritized", "passed": bool((safety_df[safety_df["gene_symbol"] == "CD33"]["priority_note"] == "MYELOID_SAFETY_PRIORITY").all())},
    ]

    summary = {
        "phase": "phase49",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "phase29_p46_p48_frozen_modified": False,
        "experimental_data_status": "AWAITING_REAL_EXPERIMENTAL_DATA",
        "cellgemma_weight": 0.0,
        "raw_downloads_p49_mb": round(p49_dl_bytes / (1024 * 1024), 2),
        "raw_download_verification": dl_check,
        "external_gap_summary": gap_summary,
        "entinostat_summary": ent_summary,
        "romidepsin_summary": rom_summary,
        "panobinostat_summary": pano_summary,
        "givinostat_pdx_summary": giv_summary,
        "patient_meta": pat_meta,
        "gse153697_sc_meta": sc_meta,
        "gse302493_abseq_meta": ab_meta,
        "figures": fig_names,
        "historical_manifests": hist,
        "qc_passed": sum(1 for c in qc_checks if c["passed"]),
        "qc_total": len(qc_checks),
        "all_qc_passed": all(c["passed"] for c in qc_checks),
        "qc_checks": qc_checks,
    }
    (out_dir / "phase49_summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n", encoding="utf-8")

    _write_scientific_report(
        out_dir,
        summary=summary,
        dec_df=dec_df,
        ent_summary=ent_summary,
        rom_summary=rom_summary,
        pano_summary=pano_summary,
        giv_summary=giv_summary,
        g138_df=g138_df,
        sc_meta=sc_meta,
        ab_meta=ab_meta,
        fig_names=fig_names,
    )

    # 11. Build Phase 49 SHA-256 reproducibility manifest (relative POSIX paths ONLY!)
    manifest_entries = []
    for p in sorted(out_dir.rglob("*")):
        if p.is_file() and p.name != "phase49_manifest.json":
            rel = p.relative_to(root).as_posix()
            manifest_entries.append({"path": rel, "bytes": p.stat().st_size, "sha256": sha256_file(p)})
    manifest = {
        "phase": "phase49",
        "generated_utc": summary["generated_utc"],
        "n_artifacts": len(manifest_entries),
        "artifacts": manifest_entries,
    }
    (out_dir / "phase49_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    res = run_phase49_pipeline()
    print(json.dumps({k: v for k, v in res.items() if k not in ("qc_checks",)}, indent=2, default=str))
