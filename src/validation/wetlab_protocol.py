"""Proposed future wet-lab validation blueprint (strictly unexecuted; computational INR 0 scope)."""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

from config.settings import AppSettings, get_settings


def generate_wetlab_validation_protocol(*, settings: AppSettings | None = None) -> dict[str, Any]:
    """Write a rigorous future wet-lab validation blueprint distinguishing existing vs proposed assays."""
    cfg = settings or get_settings()
    p5_dir = cfg.reports_dir / "phase5"
    p5_dir.mkdir(parents=True, exist_ok=True)
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    lines = [
        "# Phase 5 Proposed Wet-Lab Validation Readiness Protocol",
        "",
        f"- **Generated UTC:** {now_utc}",
        "- **Important Boundary:** No laboratory experiments were executed under the zero-budget computational scope of this project. The design below specifies the required future bench assays for a collaborating leukemia laboratory.",
        "",
        "## Evidence Separation",
        "",
        "1. **Computational Hypotheses (This Project):** Integrated Six-Pillar priority indices (`PAX5`, `EBF1`, `ZNF143`, `SPPL3`), DepMap copy-number gating, and DGIdb/Tahoe/GEO HDAC/DNMT drug hypotheses.",
        "2. **Published Experimental Literature:** `GSE191007` CRISPR KOs (`NUDT21`/`ZNF143` RNA), `GSE225754` (`IKZF1` shRNA B-ALL RNA/CAR-T), `GSE78234` (`Panobinostat` ALL RNA), `GSE130819` (`SPPL3` Nalm6 CART19 resistance screen).",
        "3. **Proposed Future Assays (Not Executed):** Quantitative cell-surface CD19 molecules/cell, intracellular vs membrane trafficking separation, viability-controlled dose matrices, and primary/cell-line CAR-T killing.",
        "",
        "## Experimental Blueprint",
        "",
        "1. **Authenticated B-ALL Cell Models:**",
        "   - *Primary model:* `NALM-6` (diploid CD19 CN=2 baseline & engineered isogenic `CD19-low` promoter-repressed clone), `REH` (`ETV6-RUNX1`), `697` (`TCF3-PBX1`), and `SUP-B15` (`BCR-ABL1`).",
        "   - Verify baseline *CD19* locus integrity (STR profiling + exons 1–5 PCR/Sanger + FISH/SNP CN to exclude biallelic `CD19` deletion models before drug testing).",
        "2. **Baseline CD19 & Secondary Antigen Profiling:**",
        "   - Quantify cell-surface antigens (`CD19` clone FMC63/SJ25C1 CAR-epitope matching plus `CD22`, `CD20`, `CD79A`, `CD72`) via flow cytometry calibrated with BD Quantibrite PE beads (`ABC` = antibodies bound per cell) alongside total `CD19` transcript copies (`RT-qPCR`).",
        "3. **Candidate Perturbation Design:**",
        "   - *Genetic:* Inducible dTAG/CRISPRi or dox-shRNA vs ORF rescue of `PAX5`, `EBF1`, `SPPL3`, and `NUDT21` (with strict rescue vector & viability tracking for pan-essential `NUDT21`/`SRSF3`).",
        "   - *Pharmacological:* Multi-point sub-IC50 dose-time matrix (`Panobinostat` 0.5–10 nM, `Decitabine` 50–500 nM, `5-Azacytidine` 0.1–2 uM, `Tucidinostat`, `Belinostat`, `Tirabrutinib`, `Fostamatinib`) at 24h, 48h, and 72h.",
        "4. **Assay Stratification (Mandatory Orthogonal Readouts):**",
        "   - *Transcriptional:* `RT-qPCR` + RNA-seq for `CD19`, `CD22`, `MS4A1`, `CD79A`, `PAX5`, normalizing to housekeeping genes (`GAPDH`, `ACTB`, `B2M`).",
        "   - *Total Protein:* Quantitative Western blot (FMC63-independent cytoplasmic anti-CD19 antibody comparing pre-Golgi vs mature glycosylated bands).",
        "   - *Cell-Surface Protein:* Live/dead-gated non-permeabilized flow cytometry (FMC63 CAR-epitope mAb + Fixable Viability Dye eFluor 780) to prove functional CAR-accessible membrane restoration rather than intracellular ER trapping.",
        "5. **Cell Viability & Proliferation Control:**",
        "   - Parallel CellTiter-Glo luminescence and Annexin V / 7-AAD apoptosis flow cytometry; require >=70% live-cell gate when reporting surface CD19 MFI shifts so global stress/apoptosis autofluorescence is not misread as antigen restoration.",
        "6. **CAR-T Functional Co-Culture:**",
        "   - Pre-treat B-ALL targets (wash out drug cleanly to prevent direct CAR-T toxicity), co-culture with FMC63-41BBz CAR-T vs untransduced (UTD) donor T cells across Effector:Target ratios (`0.25:1`, `0.5:1`, `1:1`, `2:1`) for 24h–72h using luciferase/Incucyte cytolysis, IFN-gamma/IL-2 ELISA, and CD107a degranulation.",
        "7. **Controls, Replicates, and Statistics:**",
        "   - *Positive control:* Isogenic `CD19` high baseline (`NALM-6 WT`) and/or `SPPL3` rescue.",
        "   - *Negative controls:* DMSO vehicle (`<=0.1%`), `sgAAVS1`/`shScramble`, isogenic `NALM-6 CD19-/-` CRISPR KO (confirms CAR-T killing specificity & autofluorescence baseline).",
        "   - *Replicates:* Minimum `n >= 3` independent biological passages on separate days (paired with >=2 healthy T-cell donors for CAR-T co-culture).",
        "   - *Statistical analysis:* Mixed-effects regression blocking by biological passage & donor, testing `(Treatment vs Vehicle)` adjusted by Benjamini-Hochberg FDR (`q < 0.05`) and reporting standardized mean surface `ABC` fold-change with 95% confidence intervals.",
        "8. **Key Confounders to Guard Against:**",
        "   - Epigenetic drug-induced G1 cell-cycle arrest enlarging blast cell size (normalize CD19 MFI to FSC-A/cell-surface area), HDACi/hypomethylating T-cell suppression during direct co-treatment (pre-treatment washout mandatory), autofluorescence of dying blasts, and compensatory `CD22` loss.",
    ]

    md_path = p5_dir / "phase5_validation_readiness.md"
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {"report_md": str(md_path), "sections": 8}
