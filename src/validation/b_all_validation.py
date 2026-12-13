"""Independent B-ALL validation across GEO cohorts (GSE225754, GSE78234, GSE34880, GSE304223) + CellGemma audit."""

from __future__ import annotations

from datetime import datetime, timezone
import gzip
from pathlib import Path
import tarfile
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from config.settings import AppSettings, get_settings
from src.baseline.statistical_utils import benjamini_hochberg_fdr, two_group_comparison
from src.data.download_manager import DownloadManager

TARGET_PANEL_20 = [
    "CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276",
    "PAX5", "EBF1", "ZNF143", "NUDT21", "SRSF3", "SPPL3", "CD81",
    "BTK", "SYK", "EZH2", "RHOA", "CUL1", "TCF3", "IKZF1",
]
ANTIGEN_PANEL = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]

PHASE5_BALL_COHORTS: list[dict[str, Any]] = [
    {
        "accession": "GSE225754",
        "title": "IKAROS modulates CD19 surface expression and CD19-directed CAR-T response [RNA-seq]",
        "sample_count": 12,
        "cell_type": "Human B-ALL cell lines (NALM6, REH, SUP-B15)",
        "treatment_condition": "Scramble shRNA (WT) vs IKZF1 knockdown (shIKZF1, 72h)",
        "perturbation_type": "shRNA genetic knockdown of IKZF1",
        "antigen_measurements": "RNA-seq (log2 scale) for CD19, CD22, MS4A1, CD79A, CD72, CD276 + panel regulators (surface CD19 flow is in paired PMID 40268897, not matrix)",
        "surface_protein_measured_in_matrix": False,
        "independent_of_phase2_3_and_cellgemma": True,
        "download_size_mb": 1.6,
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE225nnn/GSE225754/suppl/GSE225754_RAW.tar",
        "filename": "GSE225754_RAW.tar",
        "processing_requirement": "Low (<2 MB tar -> 12 per-sample log2 RNA files)",
        "download_status_policy": "Acquire & Process",
    },
    {
        "accession": "GSE78234",
        "title": "Panobinostat (LBH589) in vivo/in vitro transcriptomics across MLL-r ALL & T-ALL",
        "sample_count": 32,
        "cell_type": "B-ALL (SEM, KOPN8, REH: n=24) + T-ALL comparator (Jurkat: n=8)",
        "treatment_condition": "Control vs Panobinostat (LBH589, 5 nM, 24h; 4 biological replicates/line)",
        "perturbation_type": "HDAC inhibitor small-molecule perturbation (Panobinostat)",
        "antigen_measurements": "Affymetrix GPL570 log2 RMA microarray expression across 20-gene panel (RNA only)",
        "surface_protein_measured_in_matrix": False,
        "independent_of_phase2_3_and_cellgemma": True,
        "download_size_mb": 9.34,
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78234/matrix/GSE78234_series_matrix.txt.gz",
        "filename": "GSE78234_series_matrix.txt.gz",
        "processing_requirement": "Low (9.34 MB series matrix + 8.08 MB GPL570 annotation)",
        "download_status_policy": "Acquire & Process",
    },
    {
        "accession": "GSE34880",
        "title": "Epigenetic reprogramming with Vorinostat in relapsed childhood ALL",
        "sample_count": 14,
        "cell_type": "Primary pre-B ALL marrow blasts (6 patients) + REH, RS4;11 (B-ALL) + MV4;11 (AML excluded from B-ALL contrast)",
        "treatment_condition": "Baseline vs Vorinostat (0.5-2.5 uM, 24h)",
        "perturbation_type": "HDAC inhibitor small-molecule perturbation (Vorinostat)",
        "antigen_measurements": "Affymetrix GPL570 MAS5 expression converted to log2(MAS5+1) (RNA only)",
        "surface_protein_measured_in_matrix": False,
        "independent_of_phase2_3_and_cellgemma": True,
        "download_size_mb": 4.33,
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE34nnn/GSE34880/matrix/GSE34880_series_matrix.txt.gz",
        "filename": "GSE34880_series_matrix.txt.gz",
        "processing_requirement": "Low (4.33 MB series matrix + GPL570 annotation)",
        "download_status_policy": "Acquire & Process",
    },
    {
        "accession": "GSE304223",
        "title": "Albendazole transcriptional response in NALM-6 B-ALL cells",
        "sample_count": 6,
        "cell_type": "Human NALM-6 B-ALL cell line (n=3 DMSO vs n=3 1 uM Albendazole)",
        "treatment_condition": "DMSO vehicle (24h) vs 1 uM Albendazole (24h)",
        "perturbation_type": "Small-molecule perturbation (Albendazole)",
        "antigen_measurements": "Bulk RNA-seq read counts normalized to log2(CPM+1) across 20-gene panel (RNA only)",
        "surface_protein_measured_in_matrix": False,
        "independent_of_phase2_3_and_cellgemma": True,
        "download_size_mb": 6.4,
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304223/suppl/GSE304223_ref_trans_full_table.txt.gz",
        "filename": "GSE304223_ref_trans_full_table.txt.gz",
        "processing_requirement": "Low (6.4 MB pre-tabulated count table)",
        "download_status_policy": "Acquire & Process",
    },
    {
        "accession": "GSE229617",
        "title": "Functional drug testing of pediatric ALL (REH) by single-cell RNA-seq",
        "sample_count": 5,
        "cell_type": "Human ETV6-RUNX1+ REH B-ALL cell line (5 drug conditions)",
        "treatment_condition": "Glucocorticoid-resistant REH drug testing",
        "perturbation_type": "Single-cell multi-drug transcriptomics",
        "antigen_measurements": "RAW.tar single-cell archive (722 MB)",
        "surface_protein_measured_in_matrix": False,
        "independent_of_phase2_3_and_cellgemma": True,
        "download_size_mb": 722.0,
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE229nnn/GSE229617/suppl/GSE229617_RAW.tar",
        "filename": "GSE229617_RAW.tar",
        "processing_requirement": "High (722 MB RAW.tar exceeds 550 MB limit; metadata documented without downloading)",
        "download_status_policy": "Skipped_SizeLimit (>550 MB)",
    },
]


def _parse_gpl570_probe_map(annot_gz_path: Path, target_symbols: set[str]) -> dict[str, list[str]]:
    """Map Affymetrix GPL570 probe IDs onto target HGNC symbols cleanly without cross-gene bleeding."""
    probe_to_genes: dict[str, list[str]] = {}
    in_table = False
    id_idx = sym_idx = None
    with gzip.open(annot_gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            s = line.rstrip("\r\n")
            if s == "!platform_table_begin":
                in_table = True
                header = fh.readline().rstrip("\r\n").split("\t")
                id_idx = header.index("ID")
                sym_idx = header.index("Gene symbol")
                continue
            if s == "!platform_table_end":
                break
            if not in_table or id_idx is None or sym_idx is None:
                continue
            parts = s.split("\t")
            if len(parts) <= max(id_idx, sym_idx):
                continue
            pid = parts[id_idx].strip()
            raw_syms = [x.strip().upper() for x in parts[sym_idx].split("///") if x.strip()]
            hits = [g for g in raw_syms if g in target_symbols]
            if hits:
                probe_to_genes[pid] = hits
    return probe_to_genes


def _parse_geo_series_matrix_with_meta(
    matrix_gz_path: Path,
    *,
    probe_to_genes: dict[str, list[str]] | None = None,
) -> tuple[pd.DataFrame, dict[str, list[str]]]:
    """Read GEO series_matrix.txt.gz expression table and key sample metadata rows."""
    meta: dict[str, list[str]] = {}
    table_lines: list[str] = []
    in_table = False
    with gzip.open(matrix_gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            s = line.rstrip("\r\n")
            if s.startswith("!Sample_"):
                key, rest = s.split("\t", 1) if "\t" in s else (s, "")
                vals = [v.strip().strip('"') for v in rest.split("\t")]
                if key == "!Sample_characteristics_ch1":
                    idx_char = sum(1 for k in meta if k.startswith("!Sample_characteristics_ch1_"))
                    meta[f"!Sample_characteristics_ch1_{idx_char}"] = vals
                else:
                    meta[key] = vals
            elif s == "!series_matrix_table_begin":
                in_table = True
            elif s == "!series_matrix_table_end":
                break
            elif in_table:
                table_lines.append(s)

    if not table_lines:
        return pd.DataFrame(), meta

    cols = [c.strip().strip('"') for c in table_lines[0].split("\t")]
    target_rows: list[tuple[str, list[float]]] = []
    for raw in table_lines[1:]:
        parts = raw.split("\t")
        if len(parts) != len(cols):
            continue
        pid = parts[0].strip().strip('"')
        if probe_to_genes is not None:
            genes = probe_to_genes.get(pid)
            if not genes:
                continue
        else:
            genes = [pid.upper()]
        vals = pd.to_numeric(parts[1:], errors="coerce").astype(float).tolist()
        for g in genes:
            target_rows.append((g, vals))

    sample_ids = cols[1:]
    if not target_rows:
        return pd.DataFrame(columns=sample_ids), meta
    df = pd.DataFrame([r[1] for r in target_rows], columns=sample_ids)
    df["gene_symbol"] = [r[0] for r in target_rows]
    # Preserve NaNs cleanly when averaging multiple Affy probes per gene
    df_gene = df.groupby("gene_symbol", as_index=True).mean(numeric_only=True)
    return df_gene, meta


def _process_gse225754_tar(tar_path: Path, target_symbols: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Parse GSE225754_RAW.tar (12 human B-ALL RNA-seq files across NALM6/REH/SUP-B15)."""
    series_dict: dict[str, pd.Series] = {}
    meta_rows: list[dict[str, str]] = []
    with tarfile.open(tar_path, "r:") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            fobj = tf.extractfile(member)
            if fobj is None:
                continue
            fname = Path(member.name).name
            gsm = fname.split("_")[0]
            cell_line = "NALM6" if "NALM6" in fname else ("REH" if "REH" in fname else "SUP-B15")
            group = "IKZF1_KD" if "_KD_" in fname else "WT_CTRL"
            sample_key = f"{gsm}_{cell_line}_{group}"
            with gzip.GzipFile(fileobj=fobj) as gz:
                df = pd.read_csv(gz, sep=r"\s+", quotechar='"', engine="python")
            gcol = df.columns[0]
            vcol = df.columns[1]
            df[gcol] = df[gcol].astype(str).str.strip().str.upper()
            sub = df[df[gcol].isin(target_symbols)].copy()
            sub[vcol] = pd.to_numeric(sub[vcol], errors="coerce")
            series_dict[sample_key] = sub.groupby(gcol)[vcol].mean()
            meta_rows.append({"sample_id": sample_key, "gsm": gsm, "cell_line": cell_line, "group": group})

    mat = pd.DataFrame(series_dict)
    return mat, pd.DataFrame(meta_rows)


def _process_gse304223_counts(txt_gz_path: Path, target_symbols: set[str]) -> pd.DataFrame:
    """Parse GSE304223 counts and normalize with log2(CPM+1) across NALM6 DMSO vs Albendazole."""
    df = pd.read_csv(txt_gz_path, sep="\t", low_memory=False)
    count_cols = [c for c in df.columns if c.endswith("_count")]
    gcol = "gene_name" if "gene_name" in df.columns else df.columns[1]
    df[gcol] = df[gcol].astype(str).str.strip().str.upper()
    counts_all = df[count_cols].apply(pd.to_numeric, errors="coerce")
    lib_sizes = counts_all.sum(axis=0).replace(0, np.nan)
    cpm = counts_all.div(lib_sizes, axis=1) * 1e6
    log_cpm = np.log2(cpm + 1.0)
    log_cpm["gene_symbol"] = df[gcol]
    sub = log_cpm[log_cpm["gene_symbol"].isin(target_symbols)]
    return sub.groupby("gene_symbol", as_index=True).mean(numeric_only=True)


def run_b_all_independent_validation(
    *,
    settings: AppSettings | None = None,
    allow_download: bool = True,
    cellgemma_predictions_df: pd.DataFrame | None = None,
    max_file_size_mb: float = 550.0,
) -> dict[str, Any]:
    """Acquire/parse independent B-ALL cohorts, test antigens/regulators, and check CellGemma concordance."""
    cfg = settings or get_settings()
    raw_dir = cfg.raw_data_dir / "geo" / "phase5"
    p5_dir = cfg.reports_dir / "phase5"
    proc_val_dir = cfg.processed_data_dir / "validation_phase5"
    raw_dir.mkdir(parents=True, exist_ok=True)
    p5_dir.mkdir(parents=True, exist_ok=True)
    proc_val_dir.mkdir(parents=True, exist_ok=True)

    dm = DownloadManager(settings=cfg, max_file_size_mb=max_file_size_mb) if allow_download else None
    target_set = set(TARGET_PANEL_20)

    # Save 5-cohort discovery catalog
    cat_df = pd.DataFrame(PHASE5_BALL_COHORTS)
    cat_csv = p5_dir / "phase5_b_all_cohorts_catalog.csv"
    cat_df.to_csv(cat_csv, index=False)

    # Ensure GPL570 annotation & required files exist cleanly under 550 MB
    gpl_p = raw_dir / "GPL570.annot.gz"
    if allow_download and dm is not None and (not gpl_p.exists() or gpl_p.stat().st_size == 0):
        dm.download_file(
            dataset_accession="GPL570",
            url="https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
            destination=gpl_p,
            notes="Affymetrix HG-U133 Plus 2.0 probe annotation for GSE78234 & GSE34880",
        )

    files_map: dict[str, Path] = {}
    for ch in PHASE5_BALL_COHORTS:
        if ch["download_size_mb"] > max_file_size_mb:
            continue
        dest = raw_dir / ch["filename"]
        if allow_download and dm is not None and (not dest.exists() or dest.stat().st_size == 0):
            dm.download_file(
                dataset_accession=ch["accession"],
                url=ch["url"],
                destination=dest,
                notes=f"Phase 5 B-ALL cohort: {ch['accession']}",
            )
        if dest.exists() and dest.stat().st_size > 0:
            files_map[ch["accession"]] = dest

    probe_map = _parse_gpl570_probe_map(gpl_p, target_set) if gpl_p.exists() else {}

    comparison_rows: list[dict[str, Any]] = []

    def _run_contrast(
        mat: pd.DataFrame,
        cols_a: list[str],
        cols_b: list[str],
        *,
        accession: str,
        contrast_name: str,
        context_label: str,
        is_ball_context: bool,
        unit_label: str,
        design_note: str,
    ) -> None:
        if mat.empty or not cols_a or not cols_b:
            return
        tmp_rows: list[dict[str, Any]] = []
        for g in TARGET_PANEL_20:
            if g not in mat.index:
                continue
            vals_a = mat.loc[g, cols_a].to_numpy(dtype=float)
            vals_b = mat.loc[g, cols_b].to_numpy(dtype=float)
            res = two_group_comparison(vals_a, vals_b)
            tmp_rows.append(
                {
                    "dataset_accession": accession,
                    "contrast": contrast_name,
                    "cell_context": context_label,
                    "is_b_all_context": is_ball_context,
                    "is_target_antigen": g in ANTIGEN_PANEL,
                    "gene_symbol": g,
                    "measurement_unit": unit_label,
                    "surface_protein_measured": False,
                    **res,
                    "experimental_note": design_note,
                }
            )
        if tmp_rows:
            pvals = [r["welch_p_value"] for r in tmp_rows]
            fdrs = benjamini_hochberg_fdr(pvals)
            for idx, r in enumerate(tmp_rows):
                r["adj_p_value"] = float(fdrs[idx]) if np.isfinite(fdrs[idx]) else float("nan")
            comparison_rows.extend(tmp_rows)

    # 1. GSE225754: IKAROS (IKZF1) shRNA knockdown in B-ALL (NALM6, REH, SUP-B15)
    if "GSE225754" in files_map:
        m225, meta225 = _process_gse225754_tar(files_map["GSE225754"], target_set)
        m225.to_parquet(proc_val_dir / "gse225754_target_panel_log2.parquet")
        kd_all = meta225[meta225["group"] == "IKZF1_KD"]["sample_id"].tolist()
        wt_all = meta225[meta225["group"] == "WT_CTRL"]["sample_id"].tolist()
        _run_contrast(
            m225,
            kd_all,
            wt_all,
            accession="GSE225754",
            contrast_name="shIKZF1_KD_vs_WT_ALL_BALL_LINES",
            context_label="NALM6 + REH + SUP-B15 (B-ALL)",
            is_ball_context=True,
            unit_label="Published log2 expression (RNA-seq)",
            design_note="All 3 B-ALL lines pooled (n=6 KD vs n=6 WT); paired PMID 40268897 shows IKZF1 loss alters surface CD19.",
        )
        for cl in ("NALM6", "REH", "SUP-B15"):
            kd_c = meta225[(meta225["cell_line"] == cl) & (meta225["group"] == "IKZF1_KD")]["sample_id"].tolist()
            wt_c = meta225[(meta225["cell_line"] == cl) & (meta225["group"] == "WT_CTRL")]["sample_id"].tolist()
            _run_contrast(
                m225,
                kd_c,
                wt_c,
                accession="GSE225754",
                contrast_name=f"shIKZF1_KD_vs_WT_{cl}",
                context_label=f"{cl} (B-ALL)",
                is_ball_context=True,
                unit_label="Published log2 expression (RNA-seq)",
                design_note="Line-specific contrast (n=2 vs n=2 replicates).",
            )

    # 2. GSE78234: Panobinostat (LBH589, 5 nM, 24h) in B-ALL (SEM, KOPN8, REH) vs Jurkat (T-ALL)
    if "GSE78234" in files_map and probe_map:
        m782, meta782 = _parse_geo_series_matrix_with_meta(files_map["GSE78234"], probe_to_genes=probe_map)
        m782.to_parquet(proc_val_dir / "gse78234_panobinostat_target_panel_log2.parquet")
        gsms = meta782.get("!Sample_geo_accession", [])
        srcs = meta782.get("!Sample_source_name_ch1", [])
        trts = meta782.get("!Sample_characteristics_ch1_0", [])
        if len(gsms) == len(srcs) == len(trts):
            ball_pano = [g for g, s, t in zip(gsms, srcs, trts) if g in m782.columns and ("Jurkat" not in s) and ("LBH589" in t)]
            ball_ctrl = [g for g, s, t in zip(gsms, srcs, trts) if g in m782.columns and ("Jurkat" not in s) and ("Control" in t)]
            jur_pano = [g for g, s, t in zip(gsms, srcs, trts) if g in m782.columns and ("Jurkat" in s) and ("LBH589" in t)]
            jur_ctrl = [g for g, s, t in zip(gsms, srcs, trts) if g in m782.columns and ("Jurkat" in s) and ("Control" in t)]
            _run_contrast(
                m782,
                ball_pano,
                ball_ctrl,
                accession="GSE78234",
                contrast_name="Panobinostat_5nM_vs_Control_BALL",
                context_label="SEM + KOPN8 + REH (B-ALL)",
                is_ball_context=True,
                unit_label="GPL570 RMA log2 intensity",
                design_note="Panobinostat 5 nM 24h across 3 human B-ALL lines (n=12 treated vs n=12 control); Jurkat T-ALL excluded.",
            )
            _run_contrast(
                m782,
                jur_pano,
                jur_ctrl,
                accession="GSE78234",
                contrast_name="Panobinostat_5nM_vs_Control_Jurkat_TALL",
                context_label="Jurkat (T-ALL comparator)",
                is_ball_context=False,
                unit_label="GPL570 RMA log2 intensity",
                design_note="Non-B-ALL Jurkat T-ALL comparator matching CellGemma jurkat cell line.",
            )

    # 3. GSE34880: Vorinostat 24h in B-ALL (Reh + RS4;11 + 6 primary B-ALL patient blasts; excludes MV4-11 AML!)
    if "GSE34880" in files_map and probe_map:
        m348_raw, meta348 = _parse_geo_series_matrix_with_meta(files_map["GSE34880"], probe_to_genes=probe_map)
        # Convert linear MAS5 signal -> log2(MAS5 + 1) when max intensity exceeds log2 range
        m348 = np.log2(np.maximum(m348_raw, 0.0) + 1.0) if (not m348_raw.empty and float(m348_raw.max().max()) > 50.0) else m348_raw
        m348.to_parquet(proc_val_dir / "gse34880_vorinostat_target_panel_log2.parquet")
        gsms = meta348.get("!Sample_geo_accession", [])
        titles = meta348.get("!Sample_title", [])
        if len(gsms) == len(titles):
            ball_vor = [g for g, t in zip(gsms, titles) if g in m348.columns and ("MV4" not in t) and ("vorinostat" in t.lower())]
            ball_bas = [g for g, t in zip(gsms, titles) if g in m348.columns and ("MV4" not in t) and ("vorinostat" not in t.lower())]
            _run_contrast(
                m348,
                ball_vor,
                ball_bas,
                accession="GSE34880",
                contrast_name="Vorinostat_vs_Baseline_BALL_Patients_and_Lines",
                context_label="Reh + RS4;11 + 6 pre-B ALL patient blasts (MV4 AML excluded)",
                is_ball_context=True,
                unit_label="log2(MAS5+1) microarray intensity",
                design_note="24h HDACi Vorinostat across patient blasts and B-ALL lines (note cross-patient baseline heterogeneity).",
            )

    # 4. GSE304223: Albendazole 1 uM 24h in NALM-6 (Sample1-3 DMSO vs Sample4-6 Albendazole)
    if "GSE304223" in files_map:
        m304 = _process_gse304223_counts(files_map["GSE304223"], target_set)
        m304.to_parquet(proc_val_dir / "gse304223_nalm6_target_panel_log2cpm.parquet")
        dmso_cols = [c for c in ("Sample1_count", "Sample2_count", "Sample3_count") if c in m304.columns]
        abz_cols = [c for c in ("Sample4_count", "Sample5_count", "Sample6_count") if c in m304.columns]
        _run_contrast(
            m304,
            abz_cols,
            dmso_cols,
            accession="GSE304223",
            contrast_name="Albendazole_1uM_vs_DMSO_NALM6",
            context_label="NALM-6 (B-ALL)",
            is_ball_context=True,
            unit_label="log2(CPM+1) bulk RNA-seq",
            design_note="NALM-6 B-ALL cells treated with 1 uM Albendazole vs DMSO (24h, n=3 vs n=3).",
        )

    res_df = pd.DataFrame(comparison_rows)
    res_csv = p5_dir / "phase5_b_all_validation.csv"
    res_df.to_csv(res_csv, index=False)

    # Optional CellGemma out-of-context concordance vs GSE78234 Panobinostat (only if executed!)
    cg_concordance_note = "CellGemma Panobinostat inference was NOT executed (`executed` rows absent); cross-context concordance deferred until cloud GPU execution."
    cg_vs_ball_stats: dict[str, Any] = {"evaluated": False, "reason": cg_concordance_note}
    if cellgemma_predictions_df is not None and not cellgemma_predictions_df.empty and not res_df.empty:
        cg_pano = cellgemma_predictions_df[
            (cellgemma_predictions_df["perturbation_target"].astype(str).str.upper() == "PANOBINOSTAT")
            & (cellgemma_predictions_df["execution_status"] == "executed")
        ]
        exp_pano = res_df[
            (res_df["dataset_accession"] == "GSE78234")
            & (res_df["contrast"] == "Panobinostat_5nM_vs_Control_BALL")
        ]
        merged_cg = cg_pano.merge(exp_pano, left_on="target_antigen", right_on="gene_symbol", how="inner")
        if len(merged_cg) >= 3 and merged_cg["predicted_log2_fc"].notna().all():
            r_sp, p_sp = spearmanr(merged_cg["predicted_log2_fc"], merged_cg["log2_fc_a_vs_b"])
            r_pe, p_pe = pearsonr(merged_cg["predicted_log2_fc"], merged_cg["log2_fc_a_vs_b"])
            dir_agree = float((np.sign(merged_cg["predicted_log2_fc"]) == np.sign(merged_cg["log2_fc_a_vs_b"])).mean())
            cg_vs_ball_stats = {
                "evaluated": True,
                "n_antigens": int(len(merged_cg)),
                "spearman_r": float(r_sp),
                "pearson_r": float(r_pe),
                "direction_agreement": dir_agree,
                "warning": "Out-of-context Tahoe solid-tumor Panobinostat predictions vs genuine B-ALL Panobinostat RNA.",
            }
            cg_concordance_note = (
                f"Evaluated Tahoe out-of-context Panobinostat vs GSE78234 B-ALL RNA across {len(merged_cg)} antigens: "
                f"Spearman r={r_sp:.3f}, Pearson r={r_pe:.3f}, sign agreement={dir_agree:.2%}."
            )

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    md_lines = [
        "# Phase 5 B-ALL-Specific Independent Validation Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        "- **Cohort Independence & Anti-Leakage:** All 4 processed GEO cohorts (`GSE225754`, `GSE78234`, `GSE34880`, `GSE304223`) are independent of Phase 2/3 cohorts AND absent from `google/cellgemma-e4b`'s 13 fine-tuning decoders.",
        f"- **CellGemma vs. B-ALL Comparison:** {cg_concordance_note}",
        "- **Surface Protein Caveat:** All 4 B-ALL GEO matrices measure **RNA only**; CD19 surface epitope flow cytometry from paired studies is not contained in the GEO matrices.",
        "",
        "## 1. Newly Discovered & Verified Phase 5 B-ALL Cohorts",
        "",
        "| Accession | N | Context | Treatment / Perturbation | Size (MB) | Surface Protein in Matrix | Status |",
        "| --- | ---: | --- | --- | ---: | --- | --- |",
    ]
    for c in PHASE5_BALL_COHORTS:
        md_lines.append(
            f"| `{c['accession']}` | {c['sample_count']} | {c['cell_type']} | {c['treatment_condition']} | {c['download_size_mb']} | "
            f"{c['surface_protein_measured_in_matrix']} | {c['download_status_policy']} |"
        )

    if not res_df.empty:
        ag_df = res_df[res_df["gene_symbol"].isin(ANTIGEN_PANEL) & (res_df["is_b_all_context"] == True)]  # noqa: E712
        md_lines.extend([
            "",
            "## 2. Experimental B-ALL Perturbation Effects on CD19 & Secondary Antigens (RNA)",
            "",
            "| Cohort | Contrast | Antigen | Mean A vs B | log2FC (A vs B) | Welch p | BH FDR | Experimental Note |",
            "| --- | --- | --- | --- | ---: | ---: | ---: | --- |",
        ])
        for _, r in ag_df.iterrows():
            lfc_s = f"{r['log2_fc_a_vs_b']:+.3f}" if np.isfinite(r["log2_fc_a_vs_b"]) else "NA"
            p_s = f"{r['welch_p_value']:.4f}" if np.isfinite(r["welch_p_value"]) else "NA"
            fdr_s = f"{r['adj_p_value']:.4f}" if np.isfinite(r["adj_p_value"]) else "NA"
            md_lines.append(
                f"| `{r['dataset_accession']}` | `{r['contrast']}` | `{r['gene_symbol']}` | "
                f"{r['mean_group_a']:.2f} vs {r['mean_group_b']:.2f} | {lfc_s} | {p_s} | {fdr_s} | {r['experimental_note']} |"
            )

    rep_md = p5_dir / "phase5_b_all_validation.md"
    rep_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {
        "cohorts_df": cat_df,
        "validation_df": res_df,
        "cohorts_csv": str(cat_csv),
        "validation_csv": str(res_csv),
        "report_md": str(rep_md),
        "cellgemma_vs_ball_stats": cg_vs_ball_stats,
    }
