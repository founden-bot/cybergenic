"""Tests for the preprint check. The live one reads the public archive and runs with CYBERGENIC_LIVE=1."""

from __future__ import annotations

import copy
import hashlib
import json
import os

import pytest

from cybergenic import preprint_check as C
from cybergenic.reproduce.pseudoreplication import fisher_exact


def _row(cells, eligible=None):
    oddsr, p = fisher_exact(*cells)
    n = sum(cells)
    extra = (eligible or n) - n
    return {"table": list(cells), "n": n, "n_compared": n, "n_eligible": n + extra, "excluded_by_tier": {"T4": extra}, "or": round(oddsr, 3), "p": p}


def _report(release="26.09"):
    first = release == "26.09"
    rows = [_row(cells, eligible) for eligible, cells in C.EXPECTED[release]]
    base = C.EXPECTED[release][1][1]
    without = [4, 74, 13, 184] if first else base
    lost = {"T3": ["x"] * 27, "T1_T2": ["x"] * 9} if first else {"T3": [], "T1_T2": []}
    drugs = ["CHEMBL1431", "CHEMBL429910", "CHEMBL1358", "CHEMBL2396661"] if first else ["CHEMBL429910"]
    names = ("all", "dependent", "strong")
    return {
        "open_targets_release": release,
        "index_report": {
            "stop_categories": ["Negative"],
            "diseases": [{"diseaseId": "MONDO_0007254" if first else "HP_0003074"}],
            "drugs": [{"drugId": d} for d in drugs],
        },
        "faithful": {"gene": dict(zip(names, rows[:3])), "collapsed": dict(zip(names, rows[3:]))},
        "sensitivity": {"S7_index_drug_links": {
            "all_links": _row(base), "only_metformin": _row(base), "no_links": _row(without),
            "without_metformin": {**_row(without), "lost_outcomes": lost}, "only_dapagliflozin": _row(without),
        }},
    }


@pytest.mark.parametrize("release", ["26.09", "26.12"])
def test_a_report_with_the_published_counts_passes(release):
    assert release in C.check_report(_report(release))


@pytest.mark.parametrize("change", ["count", "or", "p", "drug"])
def test_a_changed_number_is_caught(change):
    rep = copy.deepcopy(_report())
    row = rep["faithful"]["gene"]["dependent"]
    if change == "count":
        row["table"][0] += 1
    elif change == "or":
        row["or"] += 0.01
    elif change == "p":
        row["p"] *= 1.01
    else:
        rep["index_report"]["drugs"].pop()
    with pytest.raises(C.CheckFailed):
        C.check_report(rep)


def test_a_file_that_differs_from_the_archive_list_is_caught():
    files = {C.PREPRINT_KEY: b"not the paper"}
    files[C.SUMS_KEY] = f"{'0' * 64}  {C.PREPRINT_KEY}\n".encode()
    with pytest.raises(C.CheckFailed, match="SHA-256 differs"):
        C.check_archive(files.__getitem__)
    files[C.SUMS_KEY] = f"{hashlib.sha256(b'not the paper').hexdigest()}  {C.PREPRINT_KEY}\n".encode()
    with pytest.raises(C.CheckFailed, match="pinned edition"):
        C.check_archive(files.__getitem__)


def test_reports_on_disk(tmp_path):
    p = tmp_path / "ot.json"
    p.write_text(json.dumps(_report()), encoding="utf-8")
    assert C.check_files([str(p)])[0].startswith(str(p))


@pytest.mark.skipif(os.environ.get("CYBERGENIC_LIVE") != "1", reason="reads the public archive: set CYBERGENIC_LIVE=1")
def test_the_public_archive():
    assert len(C.check_archive()) == 4
