"""Recount all 12 v2 tables and index-trial masks directly from downloaded columns.

Run after both `cybergenic reproduce pseudoreplication` commands, with the same tier table. Uses the pinned file inventory and original oncology
vocabulary but no production target builder, grouping or statistical code.
"""
import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

import pyarrow.parquet as pq
from scipy.stats import fisher_exact
from cybergenic.reproduce.pseudoreplication import CANCER_KEYWORDS, check_tiers, downloads_for

INDEX = "nct04899349"
STAGES = {"PHASE_2", "PHASE_2_3", "PHASE_3"}
ROOT = "MONDO_0004992"


def check(directory, tier_path, report, release):
    if report["open_targets_release"] != release:
        raise ValueError(f"Expected {release}")
    for name, (_, sha) in downloads_for(release).items():
        if hashlib.sha256((directory / name).read_bytes()).hexdigest() != sha:
            raise ValueError(name)
    with tier_path.open() as f:
        tiers = {r["gene"]: (r["translational_tier"].split("_")[0],
                             float(r["depmap_p05"]) if r["depmap_p05"] else None)
                 for r in csv.DictReader(f)}

    def rows(pattern, fields):
        for file in sorted(directory.glob(pattern)):
            for batch in pq.ParquetFile(file).iter_batches(batch_size=4096, columns=fields.split()):
                yield from batch.to_pylist()

    symbols = {r["id"]: r["approvedSymbol"] for r in rows("target-*.parquet", "id approvedSymbol")}
    cancers, names = {ROOT}, set()
    for r in rows("disease.parquet", "id name ancestors"):
        if ROOT in (r["ancestors"] or []):
            cancers.add(r["id"])
        if any(k in (r["name"] or "").lower() for k in CANCER_KEYWORDS):
            names.add(r["id"])
    approvals, negatives, oncology = set(), set(), set()
    for r in rows("clinical_report.parquet", "id diseases clinicalStage trialStopReasonCategories"):
        if any(d and d["diseaseId"] in names for d in r["diseases"] or []):
            oncology.add(r["id"])
            if r["clinicalStage"] == "APPROVAL":
                approvals.add(r["id"])
            if r["clinicalStage"] in STAGES and "Negative" in (r["trialStopReasonCategories"] or []):
                negatives.add(r["id"])
    mapped = set()
    pairs = defaultdict(lambda: defaultdict(set))
    for r in rows("clinical_target.parquet", "targetId diseases clinicalReportIds drugId"):
        tid = r["targetId"]
        if any(d and d["diseaseId"] in cancers for d in r["diseases"] or []):
            mapped.add(tid)
        ids = oncology.intersection(r["clinicalReportIds"] or [])
        if ids:
            pairs[tid][r["drugId"]].update(ids)
    genes = []
    for tid in mapped.intersection(pairs):
        gene = symbols.get(tid)
        if gene not in tiers:
            continue
        tier, dep = tiers[gene]
        drugset = pairs[tid]
        ids = set.union(*drugset.values())
        fixed = bool((ids - {INDEX}) & negatives) and not ids & approvals
        links = {drug for drug, refs in drugset.items() if INDEX in refs and INDEX in negatives and not ids & approvals}
        genes.append((gene, tier, dep, fixed, links, tuple(sorted(drugset))))
    groups = defaultdict(list)
    for row in sorted(genes):
        groups[row[-1]].append(row)
    merged = []
    for members in groups.values():
        tier = Counter(x[1] for x in members).most_common(1)[0][0]
        deps = [x[2] for x in members if x[2] is not None]
        merged.append((members[0][0], tier, round(median(deps), 4) if deps else None, *members[0][3:]))

    def verify(units, limit, ref, mask=lambda drug: True):
        table = [0] * 4
        exclusions = Counter()
        lost = {"T3": [], "T1_T2": []}
        for gene, tier, dep, fixed, links, _ in units:
            if limit is not None and (dep is None or dep > limit):
                continue
            if tier in ("T1B", "T4"):
                exclusions[tier] += 1
                continue
            event = fixed or any(map(mask, links))
            table[(0 if tier == "T3" else 2) + int(not event)] += 1
            if not event and links:
                lost["T3" if tier == "T3" else "T1_T2"].append(gene)
        odds, p = fisher_exact([table[:2], table[2:]])
        assert table == ref["table"] and sum(table) == ref["n"] == ref["n_compared"]
        assert sum(table) + sum(exclusions.values()) == ref["n_eligible"]
        assert exclusions == {k.split("_")[0]: v for k, v in ref["excluded_by_tier"].items()}
        assert abs(odds - ref["or"]) <= .00051 and abs(p - ref["p"]) < 1e-10
        if "lost_outcomes" in ref:
            assert {k: sorted(v) for k, v in lost.items()} == ref["lost_outcomes"]
        print(release, table, ref["n_compared"], "/", ref["n_eligible"], "OR", round(odds, 4), "p", f"{p:.4g}")

    for unit, units in [("gene", genes), ("collapsed", merged)]:
        for stratum, limit in [("all", None), ("dependent", -.4), ("strong", -.7)]:
            verify(units, limit, report["faithful"][unit][stratum])
    for key, mask in {
        "all_links": lambda d: True,
        "without_metformin": lambda d: d != "CHEMBL1431",
        "only_metformin": lambda d: d == "CHEMBL1431",
        "only_dapagliflozin": lambda d: d == "CHEMBL429910",
        "no_links": lambda d: False,
    }.items():
        verify(genes, -.4, report["sensitivity"]["S7_index_drug_links"][key], mask)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("tiers", type=Path)
    args.add_argument("cache", type=Path)
    args.add_argument("reports", type=Path)
    opts = args.parse_args()
    for version in ("26.09", "26.12"):
        check(opts.cache / ("opentargets-" + version), check_tiers(opts.tiers),
              json.loads((opts.reports / f"ot-{version}.json").read_text()), version)
