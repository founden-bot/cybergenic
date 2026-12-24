"""Check the archived preprint files, and recompute their trial statistics from the published counts.

What is checked, with the Python standard library only:

1. The PDF, the two Open Targets reports and the RB1 report have the SHA-256 the public
   archive lists for them, and the PDF has the one pinned in this package.
2. Every odds ratio and Fisher exact p-value in the 12 published trial tables follows from
   the four counts printed beside it, and those counts are the ones in the paper.
3. The two releases describe trial NCT04899349 the way the paper says, and removing its
   metformin links changes the result the way the paper says.
4. The RB1 report carries the estimates and the two caveats the paper states.

This checks that the published files are intact and consistent. It does not recompute the
counts from the source databases: `cybergenic reproduce` does that.
"""

from __future__ import annotations

import hashlib
import json
import urllib.request
from pathlib import Path
from typing import Any, Callable

from .constants import PREPRINT_KEY, PREPRINT_SHA256, S3_BASE, USER_AGENT
from .reproduce.pseudoreplication import fisher_exact

SUMS_KEY = "metadata/SHA256SUMS"
TRIAL_KEYS = {"26.09": "preprints/v2/ot-26.09.json", "26.12": "preprints/v2/ot-26.12.json"}
RB1_KEY = "preprints/v2/rb1-v2.json"

# Eligible units and the four compared cells of table 8.1, in the order gene all, dependent,
# strong, then drug set all, dependent, strong. Cells: T3 with and without the outcome, then
# T1/T2 with and without it.
EXPECTED = {
    "26.09": [
        (1050, [46, 143, 49, 420]), (298, [31, 47, 22, 175]), (232, [24, 33, 15, 154]),
        (576, [9, 69, 32, 240]), (111, [3, 23, 11, 63]), (72, [3, 11, 5, 50]),
    ],
    "26.12": [
        (1138, [23, 200, 41, 501]), (356, [6, 93, 18, 210]), (274, [5, 63, 12, 181]),
        (713, [12, 110, 37, 307]), (166, [3, 45, 16, 85]), (109, [3, 23, 10, 66]),
    ],
}


class CheckFailed(ValueError):
    """A published file or number does not match."""


def _require(ok: bool, what: str) -> None:
    if not ok:
        raise CheckFailed(what)


def _table(row: dict[str, Any], what: str) -> None:
    oddsr, p = fisher_exact(*row["table"])
    _require(abs(row["or"] - oddsr) < 0.00051, f"{what}: odds ratio {row['or']} does not follow from {row['table']}")
    _require(abs(row["p"] - p) <= 1e-9 + 1e-6 * p, f"{what}: p-value {row['p']} does not follow from {row['table']}")


def check_trial_report(rep: dict[str, Any]) -> str:
    """Check one pseudoreplication report against the paper."""
    v = rep["open_targets_release"]
    _require(v in EXPECTED, f"no published tables for Open Targets {v}")
    index = rep["index_report"]
    first = v == "26.09"
    _require(index["stop_categories"] == ["Negative"], f"{v}: stop category")
    _require([d["diseaseId"] for d in index["diseases"]] == ["MONDO_0007254" if first else "HP_0003074"], f"{v}: disease")
    drugs = {"CHEMBL1431", "CHEMBL429910", "CHEMBL1358", "CHEMBL2396661"} if first else {"CHEMBL429910"}
    _require({d["drugId"] for d in index["drugs"]} == drugs, f"{v}: drugs")

    names = [(unit, f) for unit in ("gene", "collapsed") for f in ("all", "dependent", "strong")]
    for (unit, f), (eligible, cells) in zip(names, EXPECTED[v]):
        row, what = rep["faithful"][unit][f], f"{v} {unit} {f}"
        _require(row["table"] == cells, f"{what}: counts {row['table']}, published {cells}")
        _require(row["n_compared"] == sum(cells), f"{what}: compared")
        _require(row["n_eligible"] == eligible == sum(cells) + sum(row["excluded_by_tier"].values()), f"{what}: eligible")
        _table(row, what)

    masks = rep["sensitivity"]["S7_index_drug_links"]
    base = EXPECTED[v][1][1]
    without = [4, 74, 13, 184] if first else base
    for name, cells in {
        "all_links": base, "only_metformin": base,
        "no_links": without, "without_metformin": without, "only_dapagliflozin": without,
    }.items():
        _require(masks[name]["table"] == cells, f"{v} {name}: counts {masks[name]['table']}, published {cells}")
        _table(masks[name], f"{v} {name}")
    lost = masks["without_metformin"]["lost_outcomes"]
    _require([len(lost["T3"]), len(lost["T1_T2"])] == ([27, 9] if first else [0, 0]), f"{v}: genes losing the outcome")
    return f"Open Targets {v}: 11 tables recomputed from their counts"


def check_rb1_report(rep: dict[str, Any]) -> str:
    """Check the RB1 and CKS1B report against the paper."""
    v = rep["verdict"]
    _require(v["faithful_reproduces"] is True, "RB1: estimates")
    _require(bool(v["claim_holds_demeter2_rnai"]), "RB1: RNAi screen")
    _require(v["monoallelic_null_rests_on_n"] == 6, "RB1: number of single-copy lines")
    _require(v["cks1b_is_top_rb1null_dependency"] is False, "RB1: CKS1B ranking")
    _require({x[0] for x in v["stronger_rb1null_dependencies_than_cks1b"]} >= {"SKP2", "E2F3"}, "RB1: stronger genes")
    return "RB1 and CKS1B: estimates and both caveats as published"


def check_report(rep: dict[str, Any]) -> str:
    """Check a report written by `cybergenic reproduce ... --json`."""
    return check_trial_report(rep) if "open_targets_release" in rep else check_rb1_report(rep)


def _fetch(key: str) -> bytes:
    req = urllib.request.Request(f"{S3_BASE}/{key}", headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read()


def check_archive(fetch: Callable[[str], bytes] = _fetch) -> list[str]:
    """Download the archived files and check them. Raises CheckFailed on the first mismatch."""
    sums: dict[str, str] = {}
    for line in fetch(SUMS_KEY).decode("utf-8").splitlines():
        digest, _, key = line.strip().partition(" ")
        if key:
            sums[key.strip().lstrip("*")] = digest

    def intact(key: str) -> bytes:
        data = fetch(key)
        _require(hashlib.sha256(data).hexdigest() == sums.get(key), f"{key}: SHA-256 differs from the archive's list")
        return data

    _require(hashlib.sha256(intact(PREPRINT_KEY)).hexdigest() == PREPRINT_SHA256, "the PDF is not the pinned edition")
    done = [f"Preprint PDF: SHA-256 {PREPRINT_SHA256[:16]}..., as pinned here and listed in the archive"]
    for key in (*TRIAL_KEYS.values(), RB1_KEY):
        done.append(check_report(json.loads(intact(key))))
    return done


def check_files(paths: list[str]) -> list[str]:
    """Check reports you produced yourself with `cybergenic reproduce ... --json`."""
    return [f"{p}: {check_report(json.loads(Path(p).read_text(encoding='utf-8')))}" for p in paths]
