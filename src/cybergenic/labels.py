"""Offline audit of cancer cell-line panels against confirmed DepMap 26Q3 and Cellosaurus 57 record errors.

Data source: Cybergenic Research, DOI 10.5281/zenodo.25490042 (CC BY 4.0).
98 independently confirmed errors across 95 cell lines and models (77 DepMap Public 26Q3, 21 Cellosaurus 57).
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
from functools import lru_cache
from importlib import resources
from pathlib import Path
from typing import Any

from .constants import ERRATA_CONCEPT_DOI, ERRATA_DOI, ERRATA_DOI_URL, ERRATA_SHA256

_DATA_FILE = "cell-line-record-corrections-2026-12-21.json"


def _norm(value: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", value.strip().upper())


@lru_cache(maxsize=1)
def _load_bundle() -> dict[str, Any]:
    raw = resources.files("cybergenic.data").joinpath(_DATA_FILE).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != ERRATA_SHA256:
        raise RuntimeError(f"Bundled errata SHA-256 mismatch: expected {ERRATA_SHA256}, got {digest}")
    return json.loads(raw.decode("utf-8"))


@lru_cache(maxsize=1)
def _indexes() -> tuple[dict[str, list[dict[str, Any]]], dict[str, list[dict[str, Any]]], dict[str, list[dict[str, Any]]]]:
    bundle = _load_bundle()
    by_depmap: dict[str, list[dict[str, Any]]] = {}
    by_rrid: dict[str, list[dict[str, Any]]] = {}
    by_name: dict[str, list[dict[str, Any]]] = {}
    for row in bundle["corrections"]:
        if row.get("depmap"):
            by_depmap.setdefault(str(row["depmap"]).upper(), []).append(row)
        if row.get("rrid"):
            rkey = str(row["rrid"]).upper().replace("RRID:", "")
            by_rrid.setdefault(rkey, []).append(row)
        nk = _norm(str(row.get("line", "")))
        if nk:
            by_name.setdefault(nk, []).append(row)
    return by_depmap, by_rrid, by_name


def list_record_corrections(
    *,
    owner: str | None = None,
    field: str | None = None,
) -> list[dict[str, Any]]:
    """Return all bundled confirmed record corrections, optionally filtered by owner or field."""
    rows = list(_load_bundle()["corrections"])
    if owner:
        ow = owner.strip().lower()
        rows = [r for r in rows if str(r.get("owner", "")).lower() == ow]
    if field:
        fl = field.strip().lower()
        rows = [r for r in rows if str(r.get("field", "")).lower() == fl]
    return rows


def lookup_model_corrections(
    query: str,
    *,
    depmap_id: str | None = None,
    rrid: str | None = None,
    owner: str | None = None,
    field: str | None = None,
) -> list[dict[str, Any]]:
    """Look up confirmed record corrections for a single cell line by DepMap ModelID, RRID/CVCL, or name."""
    by_depmap, by_rrid, by_name = _indexes()
    seen: set[str] = set()
    hits: list[dict[str, Any]] = []

    def add(rows: list[dict[str, Any]] | None) -> None:
        if not rows:
            return
        for r in rows:
            rid = str(r["id"])
            if rid in seen:
                continue
            seen.add(rid)
            hits.append(r)

    q = query.strip()
    qu = q.upper()
    if depmap_id:
        add(by_depmap.get(depmap_id.strip().upper()))
    if rrid:
        add(by_rrid.get(rrid.strip().upper().replace("RRID:", "")))
    if qu.startswith("ACH-"):
        add(by_depmap.get(qu))
    if qu.startswith("CVCL_") or qu.startswith("RRID:CVCL_"):
        add(by_rrid.get(qu.replace("RRID:", "")))
    if not hits and q:
        nk = _norm(q)
        add(by_name.get(nk))
        if not hits and re.match(r"^H\d", nk):
            add(by_name.get(f"NCI{nk}"))

    if owner:
        ow = owner.strip().lower()
        hits = [r for r in hits if str(r.get("owner", "")).lower() == ow]
    if field:
        fl = field.strip().lower()
        hits = [r for r in hits if str(r.get("field", "")).lower() == fl]
    return hits


def audit_labels(
    models: list[str],
    *,
    owner: str | None = None,
    field: str | None = None,
) -> dict[str, Any]:
    """Audit a list of cell-line names, DepMap ModelIDs (ACH-*), or Cellosaurus RRIDs (CVCL_*) offline."""
    bundle = _load_bundle()
    cleaned = [m.strip() for m in models if m and m.strip()]
    flagged: list[dict[str, Any]] = []
    clean: list[str] = []
    total_corr = 0

    for q in cleaned:
        hits = lookup_model_corrections(q, owner=owner, field=field)
        if not hits:
            clean.append(q)
            continue
        total_corr += len(hits)
        flagged.append(
            {
                "query": q,
                "line": hits[0]["line"],
                "depmap_id": hits[0].get("depmap"),
                "rrid": hits[0].get("rrid"),
                "correction_count": len(hits),
                "fields": sorted({str(h["field"]) for h in hits}),
                "owners": sorted({str(h["owner"]) for h in hits}),
                "corrections": [
                    {
                        "id": h["id"],
                        "owner": h["owner"],
                        "release": h["release"],
                        "field": h["field"],
                        "recorded": h["recorded"],
                        "corrected": h["corrected"],
                        "evidence": h["evidence"],
                        "sources": h["sources"],
                        "reported": h["reported"],
                    }
                    for h in hits
                ],
            }
        )

    return {
        "doi": ERRATA_DOI,
        "doi_url": ERRATA_DOI_URL,
        "concept_doi": ERRATA_CONCEPT_DOI,
        "sha256": ERRATA_SHA256,
        "licence": "CC BY 4.0",
        "releases": bundle["releases"],
        "reported": bundle["reported"],
        "catalog_total": bundle["count"],
        "requested": len(cleaned),
        "flagged_models": len(flagged),
        "clean_models": len(clean),
        "total_corrections": total_corr,
        "records": flagged,
        "clean": clean,
    }


def audit_csv_file(
    csv_path: str | Path,
    *,
    owner: str | None = None,
    field: str | None = None,
) -> dict[str, Any]:
    """Audit a DepMap Model.csv or any CSV/TSV containing ModelID, CellLineName, or RRID columns."""
    p = Path(csv_path)
    text = p.read_text(encoding="utf-8", errors="replace")
    delim = "\t" if p.suffix.lower() == ".tsv" else ","
    reader = csv.DictReader(text.splitlines(), delimiter=delim)
    fields = list(reader.fieldnames or [])
    id_cols = [c for c in ("ModelID", "DepMap_ID", "depmap_id", "depmap_model") if c in fields]
    rrid_cols = [c for c in ("RRID", "rrid", "Cellosaurus", "cellosaurus") if c in fields]
    name_cols = [c for c in ("CellLineName", "StrippedCellLineName", "cell_line", "line", "name", "model") if c in fields]

    queries: list[str] = []
    seen: set[str] = set()
    for row in reader:
        key = ""
        for col in id_cols + rrid_cols + name_cols:
            v = (row.get(col) or "").strip()
            if v:
                key = v
                break
        if key and key not in seen:
            seen.add(key)
            queries.append(key)
    out = audit_labels(queries, owner=owner, field=field)
    out["csv_path"] = str(p)
    return out
