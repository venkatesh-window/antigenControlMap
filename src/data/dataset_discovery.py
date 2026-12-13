"""Reusable public dataset discovery and metadata retrieval functions (Phase 1)."""

from __future__ import annotations

import csv
import io
import logging
import re
import time
import xml.etree.ElementTree as ET
from collections.abc import Callable
from pathlib import Path
from typing import Any

import requests

from config.settings import AppSettings, get_settings
from src.data.dataset_registry import DatasetRegistry, save_registry_artifacts
from src.data.metadata_validator import (
    MeasurementCategory,
    SuitabilityLevel,
    VerificationStatus,
)

logger = logging.getLogger(__name__)

NCBI_ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
GEO_SOFT_QUICK_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
HPA_API_BASE_URL = "https://www.proteinatlas.org"
PDC_GRAPHQL_URL = "https://pdc.cancer.gov/graphql"
DEPMAP_FILES_URL = "https://depmap.org/portal/api/download/files"
CELLXGENE_COLLECTIONS_URL = "https://api.cellxgene.cziscience.com/curation/v1/collections"
CHEMBL_STATUS_URL = "https://www.ebi.ac.uk/chembl/api/data/status.json"

PRIDE_API_BASE_URL = "https://www.ebi.ac.uk/pride/ws/archive/v2"
FIGSHARE_ARTICLE_API_URL = "https://api.figshare.com/v2/articles"

GSE_ACCESSION_RE = re.compile(r"^GSE\d+$", re.IGNORECASE)
ENSG_ID_RE = re.compile(r"^ENSG\d{11}$", re.IGNORECASE)
PXD_ACCESSION_RE = re.compile(r"^PXD\d+$", re.IGNORECASE)


class DiscoveryError(RuntimeError):
    """Raised when an external discovery endpoint fails after retries or returns invalid data."""


def _request_with_retry(
    method: str,
    url: str,
    *,
    params: dict[str, Any] | None = None,
    json_body: dict[str, Any] | None = None,
    timeout: int = 20,
    max_retries: int = 3,
    backoff_seconds: float = 1.0,
    session: requests.Session | None = None,
) -> requests.Response:
    """Execute an HTTP request with retry/backoff for transient 429/5xx or network issues."""
    client = session or requests.Session()
    headers = {
        "User-Agent": "CellGemma-Antigen-Control-Map/0.1 (+https://github.com/venkatesh-window/antigenControlMap)"
    }
    last_exc: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            response = client.request(
                method=method,
                url=url,
                params=params,
                json=json_body,
                headers=headers,
                timeout=timeout,
            )
            if response.status_code in {429, 500, 502, 503, 504}:
                retry_after = response.headers.get("Retry-After")
                wait = float(retry_after) if retry_after and retry_after.isdigit() else backoff_seconds * attempt
                logger.warning(
                    "HTTP %s from %s (attempt %s/%s); retrying in %.1fs",
                    response.status_code,
                    url,
                    attempt,
                    max_retries,
                    wait,
                )
                if attempt < max_retries:
                    time.sleep(wait)
                    continue
            response.raise_for_status()
            return response
        except requests.RequestException as exc:
            last_exc = exc
            if attempt < max_retries:
                time.sleep(backoff_seconds * attempt)
                continue
            raise DiscoveryError(f"Request failed for {url}: {exc}") from exc

    raise DiscoveryError(f"Request failed for {url}: {last_exc}")


def parse_geo_soft_header(soft_text: str) -> dict[str, Any]:
    """Parse GEO SOFT quick metadata text into structured Series fields."""
    if not soft_text or "!Series_" not in soft_text:
        raise ValueError("Input text does not appear to be a valid GEO SOFT Series record.")

    multi_fields: dict[str, list[str]] = {}
    series_accession = ""
    for line in soft_text.splitlines():
        if line.startswith("^SERIES"):
            parts = line.split("=", 1)
            if len(parts) == 2:
                series_accession = parts[1].strip()
        elif line.startswith("!Series_"):
            key_val = line[len("!Series_") :].split("=", 1)
            if len(key_val) == 2:
                k = key_val[0].strip()
                v = key_val[1].strip()
                multi_fields.setdefault(k, []).append(v)

    sample_ids = multi_fields.get("sample_id", [])
    return {
        "accession": series_accession or (multi_fields.get("geo_accession", [""])[0]),
        "title": " ".join(multi_fields.get("title", [])).strip(),
        "summary": " ".join(multi_fields.get("summary", [])).strip(),
        "overall_design": " ".join(multi_fields.get("overall_design", [])).strip(),
        "series_type": "; ".join(multi_fields.get("type", [])).strip(),
        "pubmed_ids": multi_fields.get("pubmed_id", []),
        "platform_ids": multi_fields.get("platform_id", []),
        "sample_ids": sample_ids,
        "sample_count": len(sample_ids),
        "relations": multi_fields.get("relation", []),
        "status": "; ".join(multi_fields.get("status", [])).strip(),
        "submission_date": "; ".join(multi_fields.get("submission_date", [])).strip(),
        "last_update_date": "; ".join(multi_fields.get("last_update_date", [])).strip(),
        "contact_institute": "; ".join(multi_fields.get("contact_institute", [])).strip(),
        "supplementary_files": multi_fields.get("supplementary_file", []),
    }


def parse_ncbi_gds_esummary_xml(xml_text: str) -> list[dict[str, Any]]:
    """Parse NCBI E-utilities GDS eSummary XML output using xml.etree.ElementTree."""
    root = ET.fromstring(xml_text)
    results: list[dict[str, Any]] = []
    for docsum in root.findall(".//DocSum"):
        uid_el = docsum.find("Id")
        record: dict[str, Any] = {"uid": uid_el.text.strip() if uid_el is not None and uid_el.text else ""}
        pubmed_list: list[str] = []
        for item in docsum.findall("Item"):
            name = item.attrib.get("Name", "")
            if name in {"Accession", "title", "summary", "taxon", "gdsType", "FTPLink", "PDAT", "suppFile"}:
                record[name] = (item.text or "").strip()
            elif name == "n_samples":
                raw_n = (item.text or "").strip()
                record["n_samples"] = int(raw_n) if raw_n.isdigit() else None
            elif name == "PubMedIds":
                for sub in item.findall("Item"):
                    if sub.text and sub.text.strip():
                        pubmed_list.append(sub.text.strip())
        record["pubmed_ids"] = pubmed_list
        if record.get("Accession"):
            results.append(record)
    return results


def search_ncbi_geo(
    query: str,
    *,
    max_results: int = 20,
    settings: AppSettings | None = None,
    session: requests.Session | None = None,
) -> list[dict[str, Any]]:
    """Search NCBI GEO DataSets (gds) using E-utilities esearch + XML esummary."""
    if not query or not query.strip():
        raise ValueError("Search query must not be empty.")
    cfg = settings or get_settings()

    esearch_params: dict[str, Any] = {
        "db": "gds",
        "term": query.strip(),
        "retmax": max(1, min(max_results, 100)),
        "retmode": "json",
        "sort": "relevance",
        "tool": cfg.ncbi_tool,
        "email": cfg.ncbi_email,
    }
    if cfg.ncbi_api_key:
        esearch_params["api_key"] = cfg.ncbi_api_key

    search_resp = _request_with_retry(
        "GET",
        NCBI_ESEARCH_URL,
        params=esearch_params,
        timeout=cfg.request_timeout_seconds,
        session=session,
    )
    id_list = search_resp.json().get("esearchresult", {}).get("idlist", [])
    if not id_list:
        return []

    time.sleep(cfg.ncbi_rate_limit_seconds)

    summary_params: dict[str, Any] = {
        "db": "gds",
        "id": ",".join(id_list),
        "retmode": "xml",
        "tool": cfg.ncbi_tool,
        "email": cfg.ncbi_email,
    }
    if cfg.ncbi_api_key:
        summary_params["api_key"] = cfg.ncbi_api_key

    summary_resp = _request_with_retry(
        "GET",
        NCBI_ESUMMARY_URL,
        params=summary_params,
        timeout=cfg.request_timeout_seconds,
        session=session,
    )
    return parse_ncbi_gds_esummary_xml(summary_resp.text)


def fetch_geo_series_metadata(
    accession: str,
    *,
    destdir: Path | None = None,
    use_geoparse: bool = False,
    settings: AppSettings | None = None,
    session: requests.Session | None = None,
) -> dict[str, Any]:
    """Retrieve and parse full Series metadata for a GEO GSE accession.

    Uses either NCBI GEO SOFT quick endpoint or GEOparse (how='quick') without downloading
    large GSM expression tables.
    """
    cleaned = accession.strip().upper()
    if not GSE_ACCESSION_RE.match(cleaned):
        raise ValueError(f"Invalid GEO Series accession {accession!r}; expected format GSE<digits>.")
    cfg = settings or get_settings()

    if use_geoparse:
        import GEOparse  # imported locally so optional/test mocking stays clean

        target_dir = destdir or (cfg.raw_data_dir / "geo_cache")
        target_dir.mkdir(parents=True, exist_ok=True)
        gse = GEOparse.get_GEO(geo=cleaned, destdir=str(target_dir), how="quick", silent=True)
        meta = gse.metadata
        sample_ids = meta.get("sample_id", [])
        return {
            "accession": cleaned,
            "title": " ".join(meta.get("title", [])).strip(),
            "summary": " ".join(meta.get("summary", [])).strip(),
            "overall_design": " ".join(meta.get("overall_design", [])).strip(),
            "series_type": "; ".join(meta.get("type", [])).strip(),
            "pubmed_ids": meta.get("pubmed_id", []),
            "platform_ids": meta.get("platform_id", []),
            "sample_ids": sample_ids,
            "sample_count": len(sample_ids),
            "relations": meta.get("relation", []),
            "status": "; ".join(meta.get("status", [])).strip(),
            "submission_date": "; ".join(meta.get("submission_date", [])).strip(),
            "last_update_date": "; ".join(meta.get("last_update_date", [])).strip(),
            "contact_institute": "; ".join(meta.get("contact_institute", [])).strip(),
            "supplementary_files": meta.get("supplementary_file", []),
        }

    resp = _request_with_retry(
        "GET",
        GEO_SOFT_QUICK_URL,
        params={"acc": cleaned, "targ": "self", "form": "text", "view": "quick"},
        timeout=cfg.request_timeout_seconds,
        session=session,
    )
    parsed = parse_geo_soft_header(resp.text)
    if not parsed.get("accession"):
        parsed["accession"] = cleaned
    return parsed


def fetch_hpa_gene_metadata(
    ensembl_id: str,
    *,
    settings: AppSettings | None = None,
    session: requests.Session | None = None,
) -> dict[str, Any]:
    """Fetch structured Human Protein Atlas gene/protein/tissue metadata by Ensembl gene ID."""
    cleaned = ensembl_id.strip().upper()
    if not ENSG_ID_RE.match(cleaned):
        raise ValueError(f"Invalid Ensembl gene ID {ensembl_id!r}; expected ENSG followed by 11 digits.")
    cfg = settings or get_settings()
    url = f"{HPA_API_BASE_URL}/{cleaned}.json"
    resp = _request_with_retry("GET", url, timeout=cfg.request_timeout_seconds, session=session)
    data = resp.json()
    if not isinstance(data, dict) or not data.get("Gene"):
        raise DiscoveryError(f"Unexpected Human Protein Atlas JSON payload for {cleaned}.")
    return {
        "ensembl_id": cleaned,
        "gene": data.get("Gene"),
        "gene_synonyms": data.get("Gene synonym", []),
        "subcellular_location": data.get("Subcellular location", []),
        "reliability_ih": data.get("Reliability (IH)"),
        "rna_tissue_specificity": data.get("RNA tissue specificity"),
        "rna_blood_cell_specificity": data.get("RNA blood cell specificity"),
        "protein_class": data.get("Protein class", []),
        "antibodies": data.get("Antibody", []),
        "source_url": f"{HPA_API_BASE_URL}/{cleaned}-{data.get('Gene')}",
    }


def fetch_pdc_studies(
    *,
    keyword_filter: str | None = None,
    settings: AppSettings | None = None,
    session: requests.Session | None = None,
) -> list[dict[str, Any]]:
    """Query Proteomic Data Commons (PDC / CPTAC) GraphQL endpoint for public studies."""
    cfg = settings or get_settings()
    query = {
        "query": (
            "{ allPrograms { program_id name projects { project_id name "
            "studies { study_id pdc_study_id submitter_id_name study_name "
            "analytical_fraction experiment_type acquisition_type cases_count } } } }"
        )
    }
    resp = _request_with_retry(
        "POST",
        PDC_GRAPHQL_URL,
        json_body=query,
        timeout=cfg.request_timeout_seconds,
        session=session,
    )
    payload = resp.json()
    programs = payload.get("data", {}).get("allPrograms", [])
    studies: list[dict[str, Any]] = []
    kw = keyword_filter.lower().strip() if keyword_filter else None

    for prog in programs:
        prog_name = prog.get("name", "")
        for proj in prog.get("projects", []) or []:
            proj_name = proj.get("name", "")
            for st in proj.get("studies", []) or []:
                item = {
                    "program_name": prog_name,
                    "project_name": proj_name,
                    "pdc_study_id": st.get("pdc_study_id", ""),
                    "study_name": st.get("study_name", ""),
                    "analytical_fraction": st.get("analytical_fraction", ""),
                    "experiment_type": st.get("experiment_type", ""),
                    "acquisition_type": st.get("acquisition_type", ""),
                    "cases_count": st.get("cases_count"),
                }
                if kw is None or kw in (f"{prog_name} {proj_name} {item['study_name']}").lower():
                    studies.append(item)
    return studies


def fetch_depmap_file_catalog(
    *,
    settings: AppSettings | None = None,
    session: requests.Session | None = None,
) -> list[dict[str, str]]:
    """Fetch public DepMap Portal file catalog CSV listing releases and omics files."""
    cfg = settings or get_settings()
    resp = _request_with_retry(
        "GET",
        DEPMAP_FILES_URL,
        timeout=cfg.request_timeout_seconds,
        session=session,
    )
    prefix = resp.text.lstrip()[:200].lower()
    if prefix.startswith("<!doctype html") or "<html" in prefix:
        raise DiscoveryError(
            "DepMap portal endpoint returned an HTML verification page; "
            "use official Figshare release archives (e.g., DOI 10.25452/figshare.plus.27993248.v1) instead."
        )
    reader = csv.DictReader(io.StringIO(resp.text))
    return [dict(row) for row in reader]


def search_cellxgene_collections(
    keywords: list[str],
    *,
    settings: AppSettings | None = None,
    session: requests.Session | None = None,
) -> list[dict[str, Any]]:
    """Search CZ CELLxGENE Discover collections API by case-insensitive keyword matching."""
    cfg = settings or get_settings()
    resp = _request_with_retry(
        "GET",
        CELLXGENE_COLLECTIONS_URL,
        timeout=cfg.request_timeout_seconds,
        session=session,
    )
    collections = resp.json()
    if not isinstance(collections, list):
        raise DiscoveryError("Expected list response from CELLxGENE collections API.")
    lowered = [k.lower().strip() for k in keywords if k and k.strip()]
    matches: list[dict[str, Any]] = []
    for coll in collections:
        haystack = f"{coll.get('name', '')} {coll.get('description', '')}".lower()
        if not lowered or any(k in haystack for k in lowered):
            matches.append(
                {
                    "collection_id": coll.get("collection_id"),
                    "name": coll.get("name", ""),
                    "doi": coll.get("doi"),
                    "collection_url": coll.get("collection_url"),
                    "dataset_count": len(coll.get("datasets", []) or []),
                }
            )
    return matches


def infer_geo_candidate_classification(geo_meta: dict[str, Any]) -> dict[str, Any]:
    """Derive preliminary measurement categories and review flags from full GEO metadata.

    This helper intentionally refuses to assign HIGH suitability automatically; human/scripted
    inspection of experimental design, controls, and antigen measurement is required.
    """
    combined = " ".join(
        [
            str(geo_meta.get("title", "")),
            str(geo_meta.get("summary", "")),
            str(geo_meta.get("overall_design", "")),
            str(geo_meta.get("series_type", "")),
        ]
    ).lower()

    categories: list[MeasurementCategory] = []
    is_single_cell = any(tok in combined for tok in ("single cell", "single-cell", "scrna", "10x genomics", "perturb-seq"))
    if "cd19" in combined or "b-all" in combined or "b cell" in combined or "b-cell" in combined:
        categories.append(
            MeasurementCategory.CD19_RNA_SINGLE_CELL if is_single_cell else MeasurementCategory.CD19_RNA_BULK
        )
    if any(tok in combined for tok in ("cite-seq", "surface protein", "adt", "antibody-derived tag", "flow cytometry")):
        if "cd19" in combined:
            categories.append(MeasurementCategory.CD19_SURFACE_PROTEIN)
        else:
            categories.append(MeasurementCategory.OTHER_SURFACE_PROTEIN)
    if any(tok in combined for tok in ("crispr", "perturb-seq", "sgrna", "knockdown", "knockout")):
        categories.append(MeasurementCategory.CRISPR_PERTURBATION)
    if any(tok in combined for tok in ("drug", "small molecule", "compound", "ibrutinib", "pevonedistat", "l1000", "sciplex")):
        categories.append(MeasurementCategory.DRUG_INDUCED_EXPRESSION)
    if not categories:
        categories.append(MeasurementCategory.OTHER_ANTIGEN_RNA)

    return {
        "suggested_categories": categories,
        "preliminary_suitability": SuitabilityLevel.MEDIUM
        if (geo_meta.get("summary") and geo_meta.get("overall_design"))
        else SuitabilityLevel.LOW,
        "verification_status": VerificationStatus.PARTIALLY_VERIFIED,
        "requires_manual_review_before_high": True,
    }


def merge_and_export_registry(
    records: list[dict[str, Any]],
    *,
    settings: AppSettings | None = None,
    existing_json_path: Path | None = None,
    overwrite_existing: bool = True,
) -> tuple[DatasetRegistry, dict[str, Any]]:
    """Idempotently merge verified records with any existing registry and export CSV/JSON/summary."""
    cfg = settings or get_settings()
    json_path = existing_json_path or cfg.registry_json_path

    if json_path.exists():
        registry = DatasetRegistry.load_from_json(json_path, allow_synthetic=False)
    else:
        registry = DatasetRegistry(allow_synthetic=False)

    counts = registry.upsert_many(records, overwrite_existing=overwrite_existing)
    if counts["errors"]:
        raise ValueError("Registry merge rejected invalid record(s):\n" + "\n".join(counts["errors"]))

    save_registry_artifacts(
        registry=registry,
        csv_path=cfg.registry_csv_path,
        json_path=cfg.registry_json_path,
        summary_path=cfg.registry_summary_path,
    )
    return registry, counts


def run_live_probe(
    *,
    geo_accessions: list[str] | None = None,
    settings: AppSettings | None = None,
    progress_callback: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    """Run live public API checks across NCBI GEO, HPA, PDC, DepMap, and CELLxGENE.

    Returns live metadata snapshots and per-source status without modifying the verified
    registry until records pass full verification.
    """
    cfg = settings or get_settings()
    report: dict[str, Any] = {
        "geo_records": [],
        "hpa_genes": [],
        "pdc_studies_count": 0,
        "pdc_heme_studies": [],
        "depmap_files_count": 0,
        "cellxgene_matches": [],
        "errors": [],
    }

    def log_step(msg: str) -> None:
        if progress_callback:
            progress_callback(msg)

    targets = geo_accessions or ["GSE153697", "GSE92742", "GSE139944", "GSE133344"]
    for acc in targets:
        try:
            log_step(f"Fetching GEO SOFT header for {acc}")
            report["geo_records"].append(fetch_geo_series_metadata(acc, settings=cfg))
            time.sleep(cfg.ncbi_rate_limit_seconds)
        except Exception as exc:
            report["errors"].append(f"GEO {acc}: {exc}")

    for sym, ensg in [("CD19", "ENSG00000177455"), ("CD22", "ENSG00000012124")]:
        try:
            log_step(f"Fetching Human Protein Atlas metadata for {sym} ({ensg})")
            report["hpa_genes"].append(fetch_hpa_gene_metadata(ensg, settings=cfg))
        except Exception as exc:
            report["errors"].append(f"HPA {sym}: {exc}")

    try:
        log_step("Querying Proteomic Data Commons (PDC) GraphQL API")
        pdc_all = fetch_pdc_studies(settings=cfg)
        report["pdc_studies_count"] = len(pdc_all)
        report["pdc_heme_studies"] = [
            st
            for st in pdc_all
            if any(
                w in f"{st['program_name']} {st['project_name']} {st['study_name']}".lower()
                for w in ("leuk", "lymph", "heme", "aml", "b-cell")
            )
        ]
    except Exception as exc:
        report["errors"].append(f"PDC: {exc}")

    try:
        log_step("Querying DepMap Portal file catalog")
        dm_files = fetch_depmap_file_catalog(settings=cfg)
        report["depmap_files_count"] = len(dm_files)
    except Exception as exc:
        report["errors"].append(f"DepMap: {exc}")

    try:
        log_step("Querying CZ CELLxGENE Discover collections")
        report["cellxgene_matches"] = search_cellxgene_collections(
            ["acute lymphoblastic", "b-all", "cd19", "car-t"], settings=cfg
        )
    except Exception as exc:
        report["errors"].append(f"CELLxGENE: {exc}")

    return report


def fetch_pride_project(
    accession: str,
    *,
    settings: AppSettings | None = None,
    session: requests.Session | None = None,
) -> dict[str, Any]:
    """Fetch verified proteomics study metadata from EBI PRIDE Archive REST API v2."""
    cleaned = accession.strip().upper()
    if not PXD_ACCESSION_RE.match(cleaned):
        raise ValueError(f"Invalid PRIDE accession {accession!r}; expected format PXD<digits>.")
    cfg = settings or get_settings()
    url = f"{PRIDE_API_BASE_URL}/projects/{cleaned}"
    resp = _request_with_retry("GET", url, timeout=cfg.request_timeout_seconds, session=session)
    data = resp.json()
    return {
        "accession": data.get("accession", cleaned),
        "title": data.get("title", ""),
        "project_description": data.get("projectDescription", ""),
        "sample_processing_protocol": data.get("sampleProcessingProtocol", ""),
        "organisms": [o.get("name") for o in (data.get("organisms") or [])],
        "instruments": [i.get("name") for i in (data.get("instruments") or [])],
        "references": [r.get("referenceLine") for r in (data.get("references") or [])],
        "source_url": f"https://www.ebi.ac.uk/pride/archive/projects/{cleaned}",
    }


def fetch_figshare_article(
    article_id: int | str,
    *,
    settings: AppSettings | None = None,
    session: requests.Session | None = None,
) -> dict[str, Any]:
    """Fetch public Figshare dataset metadata (used for DepMap and Perturb-seq releases)."""
    art_str = str(article_id).strip()
    if not art_str.isdigit():
        raise ValueError(f"Invalid Figshare article ID {article_id!r}; expected numeric ID.")
    cfg = settings or get_settings()
    resp = _request_with_retry(
        "GET",
        f"{FIGSHARE_ARTICLE_API_URL}/{art_str}",
        timeout=cfg.request_timeout_seconds,
        session=session,
    )
    data = resp.json()
    return {
        "article_id": int(art_str),
        "title": data.get("title", ""),
        "doi": data.get("doi", ""),
        "license": (data.get("license") or {}).get("name", ""),
        "file_count": len(data.get("files") or []),
        "url_public_html": data.get("url_public_html", ""),
    }


def sync_verified_registry(
    *,
    settings: AppSettings | None = None,
    overwrite_existing: bool = True,
) -> tuple[DatasetRegistry, dict[str, Any]]:
    """Synchronize the verified Phase 1 catalog to JSON, CSV, and Markdown without duplicates."""
    from src.data.verified_catalog import get_verified_phase1_catalog

    cfg = settings or get_settings()
    records = get_verified_phase1_catalog()
    return merge_and_export_registry(
        records,
        settings=cfg,
        existing_json_path=cfg.registry_json_path,
        overwrite_existing=overwrite_existing,
    )


def main() -> None:
    """CLI entrypoint for Phase 1 discovery probe and verified registry sync."""
    import argparse

    parser = argparse.ArgumentParser(
        description="CellGemma Antigen Control Map — Phase 1 Dataset Discovery & Verification CLI"
    )
    parser.add_argument(
        "--sync-registry",
        action="store_true",
        help="Validate, deduplicate, and export the verified Phase 1 catalog to data/registry/.",
    )
    parser.add_argument(
        "--probe",
        action="store_true",
        help="Run live read-only API metadata checks across NCBI GEO, HPA, PDC, DepMap, and CELLxGENE.",
    )
    args = parser.parse_args()

    if not args.sync_registry and not args.probe:
        parser.print_help()
        return

    cfg = get_settings()
    if args.sync_registry:
        reg, counts = sync_verified_registry(settings=cfg)
        stats = reg.compute_summary_stats()
        print(f"Registry synchronized: {len(reg)} total records (counts={counts})")
        print(f"Suitability counts: {stats['suitability_counts']}")
        print(f"Written JSON: {cfg.registry_json_path}")
        print(f"Written CSV: {cfg.registry_csv_path}")
        print(f"Written Summary: {cfg.registry_summary_path}")

    if args.probe:
        probe_res = run_live_probe(settings=cfg, progress_callback=print)
        print(
            f"Probe summary: GEO={len(probe_res['geo_records'])}, "
            f"HPA={len(probe_res['hpa_genes'])}, "
            f"CELLxGENE={len(probe_res['cellxgene_matches'])}, "
            f"Errors={len(probe_res['errors'])}"
        )
        if probe_res["errors"]:
            print("Probe warnings/errors:", probe_res["errors"])


if __name__ == "__main__":
    main()

