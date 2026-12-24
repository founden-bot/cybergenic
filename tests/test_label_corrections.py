"""Offline tests for the bundled list of 98 errors in DepMap 26Q3 and Cellosaurus 57."""

from __future__ import annotations

import json
from pathlib import Path

from cybergenic.cli import main
from cybergenic.constants import ERRATA_DOI, ERRATA_SHA256
from cybergenic.labels import audit_csv_file, audit_labels, list_record_corrections, lookup_model_corrections


def test_bundled_errata_catalog_integrity():
    all_rows = list_record_corrections()
    assert len(all_rows) == 98
    assert ERRATA_DOI == "10.5281/zenodo.25490042"
    assert len(ERRATA_SHA256) == 64
    depmap = list_record_corrections(owner="DepMap")
    cello = list_record_corrections(owner="Cellosaurus")
    assert len(depmap) == 77
    assert len(cello) == 21


def test_lookup_by_depmap_id_rrid_and_name():
    # DepMap ModelID
    by_id = lookup_model_corrections("ACH-001670")
    assert len(by_id) == 1
    assert by_id[0]["line"] == "TASK1"
    assert by_id[0]["field"] == "type"

    # Cellosaurus RRID with and without prefix
    by_rrid = lookup_model_corrections("RRID:CVCL_3177")
    assert len(by_rrid) == 1 and by_rrid[0]["line"] == "TASK1"
    by_rrid2 = lookup_model_corrections("CVCL_1734")
    assert len(by_rrid2) == 1 and by_rrid2[0]["line"] == "SW982"

    # Case- and punctuation-insensitive line name
    by_name = lookup_model_corrections("sw-982")
    assert len(by_name) == 1
    assert by_name[0]["depmap"] == "ACH-001274"
    assert by_name[0]["field"] == "type"

    # Clean line returns empty
    assert lookup_model_corrections("A549") == []


def test_audit_labels_mixed_panel_and_csv(tmp_path: Path):
    res = audit_labels(["TASK1", "ACH-000679", "KE-97", "A549", "CAL-148"])
    assert res["doi"] == "10.5281/zenodo.25490042"
    assert res["requested"] == 5
    assert res["flagged_models"] == 3
    assert res["clean_models"] == 2
    assert res["clean"] == ["A549", "CAL-148"]
    by_q = {r["query"]: r for r in res["records"]}
    assert by_q["ACH-000679"]["line"] == "OE-19"
    assert "type" in by_q["KE-97"]["fields"]

    csv_path = tmp_path / "Model.csv"
    csv_path.write_text(
        "ModelID,CellLineName,OncotreePrimaryDisease\n"
        "ACH-001670,TASK1,Embryonal Tumor\n"
        "ACH-000681,A549,Non-Small Cell Lung Cancer\n"
        "ACH-000167,KE-97,Mature B-Cell Neoplasms\n",
        encoding="utf-8",
    )
    csv_res = audit_csv_file(csv_path, owner="DepMap")
    assert csv_res["flagged_models"] == 2
    assert csv_res["clean_models"] == 1


def test_cli_audit_labels_json_and_all(capsys):
    rc = main(["audit-labels", "TASK1", "SW982", "A549", "--format", "json"])
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["flagged_models"] == 2
    assert payload["clean"] == ["A549"]

    rc2 = main(["audit-labels", "--all", "--owner", "DepMap", "--field", "type", "--format", "json"])
    assert rc2 == 0
    rows = json.loads(capsys.readouterr().out)
    assert len(rows) == 29
    assert all(r["owner"] == "DepMap" and r["field"] == "type" for r in rows)
