"""Reproduce the preprint's pseudoreplication claim.

The original v24 analysis used an Open Targets Negative stop as a proxy for
efficacy failure. The corrected second edition withdraws that interpretation.
NCT04899349 illustrates the risk of treating links as independent observations.
A drug-set group is an operational aggregation, not a proven causal mechanism.

What this module does, without calling any Cybergenic service:

1. Downloads the Open Targets Platform bulk release files it needs (CC0) and reads
   the Cybergenic gene tier table you pass in, each pinned by SHA-256. A file whose
   bytes differ stops the run. The tier table is not public: reviewers can ask for
   it at hello@cybergenic.im.
2. Recomputes the original analysis (run_p10_m2_h1_clinical_trial_attrition.py
   in the Cybergenic repository) from those files: the same target set, the same
   oncology-trial rule, the same outcome, the same exact-drug-set collapse.
3. Compares every recomputed target with the values the original run archived.
4. Varies one choice at a time to show where the conclusion holds and where it
   breaks.

Only translational_tier and depmap_p05 are read from the tier table as inputs.
Its Open Targets columns are read only for the gene-by-gene comparison.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import statistics
import time
import urllib.error
import urllib.request
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable

from ..constants import CONTACT, PREPRINT_DOI, PREPRINT_URL, USER_AGENT, __version__

DEFAULT_RELEASE = "26.09"  # the release the preprint's live-API run read (API meta: data 26.09)
OT_FTP = "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform"
CANCER_ROOT = "MONDO_0004992"
OT_LICENCE = "CC0 1.0 (Open Targets Platform)"
TIER_FILE = "p10-m1-gene-translational-tiers-2026-12-19.csv"
TIER_SHA256 = "ed59ac9ea88fd526d167d808a00cd6194200679fc338a29ccc7d67cabd4e5f97"
TIER_SOURCE = f"supplied by Cybergenic to reviewers on request ({CONTACT})"
TIER_LICENCE = "Cybergenic. Copies published before 24 December 2026 stay under CC BY 4.0"

# Open Targets Platform bulk files per release: local name -> (path under output/, sha256)
RELEASES: dict[str, dict[str, tuple[str, str]]] = {
    "26.09": {
        "clinical_target.parquet": ("clinical_target/00000000.parquet", "33feae900b97a0935c3e30a5c745d3074a2ca46c5e50456b334482c0da113735"),
        "clinical_report.parquet": ("clinical_report/00000000.parquet", "ba0ea48b129182de119f5d676bb1483e6225ba65857a31b7319b65c0e6b8fa25"),
        "disease.parquet": ("disease/00000000.parquet", "a89b8b8b89bad168016e6ff8302d2bcc8d9b7f9cbb35c459ef847c36a4f17aed"),
        "target-0.parquet": ("target/part-00000-ddfc1f8c-60a1-40fe-885a-2c1dd3f9a9c1-c000.zstd.parquet", "80186f1c9919d5d1351f009253480fad93b3bb3e2de506d8948ed2126ac48cab"),
        "target-1.parquet": ("target/part-00001-ddfc1f8c-60a1-40fe-885a-2c1dd3f9a9c1-c000.zstd.parquet", "a777ec38d5fbf6e6475d85158141c0a01f2c32cadc7f8769256eaab6e034e702"),
        "target-2.parquet": ("target/part-00002-ddfc1f8c-60a1-40fe-885a-2c1dd3f9a9c1-c000.zstd.parquet", "3621b2510eb3f9da9b533f40559b4f4de390fffc57935726a2b0eebcc40aa028"),
    },
    "26.12": {
        "clinical_target.parquet": ("clinical_target/00000000.parquet", "69a0d61e5a2725aa193d8aa29254b76362e07f6a66cbb5bd8166ddb218ce47e1"),
        "clinical_report.parquet": ("clinical_report/00000000.parquet", "22c7424a55a6562e49c496e5ad3f2e0c47a2c745dadddbe6a3bd5e11ea9f6aed"),
        "disease.parquet": ("disease/00000000.parquet", "6407c138f1b239a842f56c52ff746481a72384efd2c66a8a491dd0f341f76310"),
        "target-0.parquet": ("target/00000000.parquet", "ded9b23ddf20b8e9f8132d8e1afd6ac6997757503e6d766da8013d9cbecbd0cc"),
    },
}


def downloads_for(release: str) -> dict[str, tuple[str, str]]:
    """name -> (url, sha256) of the public files for one Open Targets release."""
    if release not in RELEASES:
        raise ValueError(f"unknown Open Targets release {release!r}; pinned releases: {', '.join(RELEASES)}")
    return {name: (f"{OT_FTP}/{release}/output/{path}", sha) for name, (path, sha) in RELEASES[release].items()}


def inputs_for(release: str) -> dict[str, tuple[str, str, str]]:
    """name -> (source, sha256, licence) of every input, the tier table included."""
    out = {name: (url, sha, OT_LICENCE) for name, (url, sha) in downloads_for(release).items()}
    out[TIER_FILE] = (TIER_SOURCE, TIER_SHA256, TIER_LICENCE)
    return out


# The published result this module tests (preprint section 1 and the archived
# summary p10-m2-clinical-attrition-and-gonogo-2026-12-19.json). 2x2 tables are
# [[T3 with outcome, T3 without], [T1/T2 with outcome, T1/T2 without]].
PUBLISHED = {
    "gene_all": {"n": 754, "table": [39, 109, 37, 291], "or": 2.814, "p": 7.04e-05},
    "gene_dependent": {"n": 220, "table": [31, 39, 18, 122], "or": 5.387, "p": 1.39e-06},
    "gene_strong": {"n": 173, "table": [24, 27, 12, 106], "or": 7.852, "p": 2.88e-07},
    "collapsed_all": {"n": 437, "table": [6, 61, 23, 180], "or": 0.77, "p": 0.657},
    "collapsed_dependent": {"n": 93, "table": [2, 23, 10, 54], "or": 0.47, "p": 0.497},
    "collapsed_strong": {"n": 65, "table": [2, 12, 4, 45], "or": 1.875, "p": 0.607},
}

# Verbatim from the original analysis.
CANCER_KEYWORDS = (
    "cancer", "carcinoma", "neoplasm", "tumor", "tumour", "leukemia", "leukaemia",
    "lymphoma", "melanoma", "sarcoma", "myeloma", "glioma", "glioblastoma",
    "mesothelioma", "neuroblastoma", "blastoma", "myelodysplastic", "myeloproliferative",
    "malignan", "metasta", "adenoma", "cholangiocarcinoma", "hepatocellular",
    "medulloblastoma", "ependymoma", "osteosarcoma", "chondrosarcoma", "rhabdomyosarcoma",
    "waldenstrom", "polycythemia", "thrombocythemia", "myelofibrosis", "mastocytosis",
    "solid", "oncolog", "seminoma", "teratoma", "choriocarcinoma", "pheochromocytoma",
)
STAGE_RANK = {
    "PRECLINICAL": 0, "EARLY_PHASE_1": 0.5, "PHASE_1": 1, "PHASE_1_2": 1.5,
    "PHASE_2": 2, "PHASE_2_3": 2.5, "PHASE_3": 3, "PREAPPROVAL": 3.5, "APPROVAL": 4,
}
T3 = "T3_2D_PLASTIC_OR_HYPEROXIA_CAUTION"
T12 = ("T1_HIGH_FIDELITY_CONSERVED", "T2_3D_AMPLIFIED_CONSERVED")
DEPENDENT = -0.4
STRONG = -0.7
COMPLEX_I_PREFIX = "NDUF"


# --------------------------------------------------------------------------- #
# Inputs
# --------------------------------------------------------------------------- #

def default_cache_dir() -> Path:
    base = os.environ.get("XDG_CACHE_HOME") or os.path.join(Path.home(), ".cache")
    return Path(base) / "cybergenic" / "reproduce"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _download(url: str, dest: Path, sha: str, attempts: int = 12) -> None:
    """Fetch url into dest, resuming cut-off transfers, and keep it only if its SHA-256 matches.

    Public mirrors such as EBI's drop long connections without an error, which leaves a
    short file. Each attempt resumes from the bytes already received (HTTP Range), checks
    the total against the server's length, and starts over if the finished bytes differ.
    """
    part = dest.with_name(dest.name + ".part")
    restarts = 0
    last_err: Exception | None = None
    for attempt in range(attempts):
        have = part.stat().st_size if part.exists() else 0
        headers = {"User-Agent": USER_AGENT}
        if have:
            headers["Range"] = f"bytes={have}-"
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=120) as resp:
                if have and resp.status == 206:
                    total = int(resp.headers.get("Content-Range", "/0").rsplit("/", 1)[-1] or 0)
                    mode = "ab"
                else:
                    total = int(resp.headers.get("Content-Length") or 0)
                    mode = "wb"
                with open(part, mode) as out:
                    while True:
                        chunk = resp.read(1 << 20)
                        if not chunk:
                            break
                        out.write(chunk)
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as exc:
            last_err = exc
            time.sleep(min(30, 2 * (attempt + 1)))
            continue
        size = part.stat().st_size
        if total and size < total:
            last_err = RuntimeError(f"transfer cut off at {size} of {total} bytes")
            time.sleep(min(30, 2 * (attempt + 1)))
            continue
        if _sha256(part) == sha:
            part.replace(dest)
            return
        part.unlink()
        restarts += 1
        last_err = RuntimeError("downloaded bytes do not match the pinned SHA-256")
        if restarts >= 3:
            break
    raise RuntimeError(f"could not obtain {url} with sha256 {sha}: {last_err}")


def check_tiers(tiers: str | os.PathLike[str] | None) -> Path:
    """The tier table the caller passed in, once its bytes are the ones the preprint used."""
    if not tiers:
        raise ValueError(
            "this analysis needs the gene tier table: pass it with --tiers. "
            f"It is not public; reviewers can ask for it at {CONTACT}."
        )
    path = Path(tiers)
    if not path.is_file():
        raise ValueError(f"no tier table at {path}")
    got = _sha256(path)
    if got != TIER_SHA256:
        raise ValueError(f"{path} is not the tier table the preprint used (sha256 {got}, expected {TIER_SHA256})")
    return path


def fetch_inputs(cache_dir: Path, release: str = DEFAULT_RELEASE, log: Callable[[str], None] = print) -> dict[str, Path]:
    """Download each public input once and verify it; a file with other bytes is never used."""
    paths: dict[str, Path] = {}
    sub = cache_dir / f"opentargets-{release}"
    sub.mkdir(parents=True, exist_ok=True)
    for name, (url, sha) in downloads_for(release).items():
        dest = sub / name
        if dest.exists():
            if _sha256(dest) == sha:
                paths[name] = dest
                continue
            dest.unlink()
        _download(url, dest, sha)
        log(f"  fetched {name} ({dest.stat().st_size / 1e6:.1f} MB, sha256 ok)")
        paths[name] = dest
    return paths


# --------------------------------------------------------------------------- #
# Statistics (standard library only)
# --------------------------------------------------------------------------- #

def fisher_exact(a: int, b: int, c: int, d: int) -> tuple[float, float]:
    """Sample odds ratio and two-sided Fisher exact p for [[a, b], [c, d]].

    Exact hypergeometric probabilities from integer binomial coefficients; the
    two-sided p sums every table no more likely than the observed one, with the
    same 1e-7 relative tolerance scipy.stats.fisher_exact uses.
    """
    row1, col1, n = a + b, a + c, a + b + c + d
    lo, hi = max(0, row1 + col1 - n), min(row1, col1)
    weights = {x: math.comb(col1, x) * math.comb(n - col1, row1 - x) for x in range(lo, hi + 1)}
    total = math.comb(n, row1)
    obs = weights[a]
    tail = sum(w for w in weights.values() if w <= obs * (1 + 1e-7))
    p = min(1.0, tail / total)
    if b * c == 0:
        oddsr = math.inf if a * d > 0 else math.nan
    else:
        oddsr = (a * d) / (b * c)
    return oddsr, p


# --------------------------------------------------------------------------- #
# Building per-target records
# --------------------------------------------------------------------------- #

@dataclass
class Target:
    gene: str
    tier: str
    depmap_p05: float | None
    drugs: frozenset[str]
    trials: dict[str, dict[str, Any]] = field(default_factory=dict)
    approved: bool = False
    max_stage: str = "NONE"

    @property
    def n_trials(self) -> int:
        return len(self.trials)

    @property
    def n_neg_p23(self) -> int:
        return sum(1 for t in self.trials.values() if 2.0 <= t["rank"] <= 3.0 and "Negative" in t["cats"])

    @property
    def outcome(self) -> bool:
        """Unapproved target with a Phase II/III trial stopped for a Negative reason."""
        return (not self.approved) and self.n_neg_p23 > 0


def _read_parquet(paths: Iterable[Path], columns: list[str]) -> list[dict[str, Any]]:
    try:
        import pyarrow.parquet as pq
    except ImportError as exc:  # pragma: no cover
        raise SystemExit(
            "This reproduction reads Open Targets parquet files. Install it with:\n"
            '  pip install "cybergenic[reproduce]"'
        ) from exc
    rows: list[dict[str, Any]] = []
    for p in paths:
        rows.extend(pq.read_table(p, columns=columns).to_pylist())
    return rows


@dataclass
class OpenTargets:
    symbol: dict[str, str]
    disease_name: dict[str, str]
    cancer_ids: set[str]
    reports: dict[str, dict[str, Any]]
    pairs_by_target: dict[str, list[dict[str, Any]]]


def load_open_targets(paths: dict[str, Path]) -> OpenTargets:
    symbol = {
        r["id"]: r["approvedSymbol"]
        for r in _read_parquet(sorted(p for n, p in paths.items() if n.startswith("target-")), ["id", "approvedSymbol"])
    }
    diseases = _read_parquet([paths["disease.parquet"]], ["id", "name", "ancestors"])
    disease_name = {r["id"]: r["name"] for r in diseases}
    cancer_ids = {r["id"] for r in diseases if r["id"] == CANCER_ROOT or CANCER_ROOT in (r["ancestors"] or [])}
    reports = {
        r["id"]: r
        for r in _read_parquet(
            [paths["clinical_report.parquet"]],
            ["id", "clinicalStage", "trialOverallStatus", "trialStopReasonCategories", "diseases", "drugs"],
        )
    }
    pairs_by_target: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in _read_parquet([paths["clinical_target.parquet"]], ["drugId", "targetId", "diseases", "clinicalReportIds"]):
        pairs_by_target[r["targetId"]].append(r)
    return OpenTargets(symbol, disease_name, cancer_ids, reports, pairs_by_target)


def load_tiers(path: Path) -> tuple[dict[str, dict[str, Any]], dict[str, dict[str, str]]]:
    import csv

    inputs: dict[str, dict[str, Any]] = {}
    archived: dict[str, dict[str, str]] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            p05 = row["depmap_p05"]
            inputs[row["gene"]] = {"tier": row["translational_tier"], "depmap_p05": float(p05) if p05 else None}
            archived[row["gene"]] = {
                k: row[k]
                for k in ("ot_oncology_n_trials", "ot_oncology_p23_neg_stops", "ot_oncology_max_stage", "ot_complex_subunits")
            }
    return inputs, archived


def build_targets(ot: OpenTargets, tiers: dict[str, dict[str, Any]], cancer_rule: str = "keyword") -> list[Target]:
    """Per-target oncology trial summaries, as the original analysis built them."""

    def is_oncology_report(rep: dict[str, Any]) -> bool:
        ids = [d.get("diseaseId") for d in (rep.get("diseases") or []) if d and d.get("diseaseId")]
        if cancer_rule == "ontology":
            return any(i in ot.cancer_ids for i in ids)
        names = [ot.disease_name.get(i) for i in ids]
        return any(n and any(kw in n.lower() for kw in CANCER_KEYWORDS) for n in names)

    out: list[Target] = []
    for tid, pairs in ot.pairs_by_target.items():
        # Target universe: clinical evidence on a disease under MONDO_0004992.
        if not any(
            d and d.get("diseaseId") in ot.cancer_ids for pr in pairs for d in (pr.get("diseases") or [])
        ):
            continue
        sym = ot.symbol.get(tid)
        if sym is None or sym not in tiers:
            continue
        drugs: set[str] = set()
        trials: dict[str, dict[str, Any]] = {}
        best_rank, best_label, approved = -1.0, "NONE", False
        for pr in pairs:
            drug_has_cancer = False
            for rid in pr.get("clinicalReportIds") or []:
                rep = ot.reports.get(rid)
                if rep is None or not is_oncology_report(rep):
                    continue
                drug_has_cancer = True
                stage = rep.get("clinicalStage") or "UNKNOWN"
                rank = STAGE_RANK.get(stage, -1.0)
                if rank > best_rank:
                    best_rank, best_label = rank, stage
                if stage == "APPROVAL":
                    approved = True
                cats = set(rep.get("trialStopReasonCategories") or [])
                t = trials.get(rid)
                if t is None:
                    trials[rid] = {"rank": rank, "cats": cats, "drug_ids": {pr["drugId"]}}
                else:
                    t["drug_ids"].add(pr["drugId"])
                    t["cats"] |= cats
                    t["rank"] = max(t["rank"], rank)
            if drug_has_cancer and pr.get("drugId"):
                drugs.add(pr["drugId"])
        if not trials:
            continue
        tr = tiers[sym]
        out.append(
            Target(sym, tr["tier"], tr["depmap_p05"], frozenset(drugs), trials, approved=best_rank >= 4.0, max_stage=best_label)
        )
    out.sort(key=lambda t: t.gene)
    return out


# --------------------------------------------------------------------------- #
# Units of analysis: genes, or mechanisms made of genes
# --------------------------------------------------------------------------- #

@dataclass
class Unit:
    members: list[Target]
    tier: str
    depmap_p05: float | None
    outcome: bool

    @property
    def label(self) -> str:
        g = [m.gene for m in self.members]
        return g[0] if len(g) == 1 else f"{g[0]}+{len(g) - 1}"


def gene_units(targets: list[Target]) -> list[Unit]:
    return [Unit([t], t.tier, t.depmap_p05, t.outcome) for t in targets]


def collapse(groups: Iterable[list[Target]], diagnostics: dict[str, int] | None = None) -> list[Unit]:
    """One unit per group: modal tier, median DepMap p05, outcome of the group.

    The original took the first member's outcome and broke modal-tier ties by
    API order. Here members are sorted by symbol, a tie goes to the first tier in
    that order, and the outcome is the first member's, as in the original; the
    diagnostics count how often either choice could change the unit.
    """
    units = []
    for grp in groups:
        grp = sorted(grp, key=lambda t: t.gene)
        counts = Counter(t.tier for t in grp).most_common()
        if diagnostics is not None and len(grp) > 1:
            if len(counts) > 1 and counts[0][1] == counts[1][1]:
                diagnostics["modal_tier_ties"] = diagnostics.get("modal_tier_ties", 0) + 1
            if len({t.outcome for t in grp}) > 1:
                diagnostics["outcome_disagreements"] = diagnostics.get("outcome_disagreements", 0) + 1
        p05s = [t.depmap_p05 for t in grp if t.depmap_p05 is not None]
        units.append(Unit(grp, counts[0][0], round(statistics.median(p05s), 4) if p05s else None, grp[0].outcome))
    return units


def groups_by_identical_drugs(targets: list[Target]) -> list[list[Target]]:
    by_sig: dict[frozenset[str], list[Target]] = defaultdict(list)
    for t in targets:
        by_sig[t.drugs].append(t)
    return list(by_sig.values())


def groups_by_shared_drug(targets: list[Target]) -> list[list[Target]]:
    """Connected components: two genes join when they share any oncology drug."""
    parent = list(range(len(targets)))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    first_with_drug: dict[str, int] = {}
    for i, t in enumerate(targets):
        for d in t.drugs:
            j = first_with_drug.setdefault(d, i)
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[ri] = rj
    comps: dict[int, list[Target]] = defaultdict(list)
    for i, t in enumerate(targets):
        comps[find(i)].append(t)
    return list(comps.values())


def test(units: list[Unit], max_p05: float | None = None) -> dict[str, Any]:
    sub = [u for u in units if max_p05 is None or (u.depmap_p05 is not None and u.depmap_p05 <= max_p05)]
    t3 = [u for u in sub if u.tier == T3]
    t12 = [u for u in sub if u.tier in T12]
    a = sum(u.outcome for u in t3)
    c = sum(u.outcome for u in t12)
    b, d = len(t3) - a, len(t12) - c
    oddsr, p = fisher_exact(a, b, c, d)
    return {
        "n": a + b + c + d,
        "n_compared": a + b + c + d,
        "n_eligible": len(sub),
        "excluded_by_tier": dict(sorted(Counter(u.tier for u in sub if u.tier not in (T3, *T12)).items())),
        "table": [a, b, c, d],
        "or": None if math.isnan(oddsr) else round(oddsr, 3),
        "ci95": woolf_ci(a, b, c, d),
        "p": p,
    }


def woolf_ci(a: int, b: int, c: int, d: int) -> list[float] | None:
    """95% interval for the odds ratio on the log scale (Woolf), adding 0.5 to every cell when one is zero."""
    if min(a, b, c, d) == 0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    if min(a, b, c, d) <= 0:
        return None
    lor = math.log((a * d) / (b * c))
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return [round(math.exp(lor - 1.959964 * se), 2), round(math.exp(lor + 1.959964 * se), 2)]


def _panel(units: list[Unit]) -> dict[str, dict[str, Any]]:
    return {"all": test(units), "dependent": test(units, DEPENDENT), "strong": test(units, STRONG)}


# --------------------------------------------------------------------------- #
# The run
# --------------------------------------------------------------------------- #

def _fmt(t: dict[str, Any]) -> str:
    orr = "inf" if t["or"] == math.inf else f"{t['or']:.2f}"
    ci = t.get("ci95")
    cis = f" [{ci[0]}-{ci[1]}]" if ci else ""
    return f"compared={t['n_compared']}/{t['n_eligible']} eligible  2x2={t['table']}  OR={orr:>5s}{cis}  p={t['p']:.3g}"


INDEX_TRIAL = "nct04899349"
METFORMIN = "CHEMBL1431"
DAPAGLIFLOZIN = "CHEMBL429910"


def index_report(ot: OpenTargets) -> dict[str, Any]:
    """Expose the actual fields in clinical_report and the independent clinical_target join."""
    row = ot.reports[INDEX_TRIAL]
    drugs = Counter(pr["drugId"] for pairs in ot.pairs_by_target.values()
                    for pr in pairs if INDEX_TRIAL in (pr.get("clinicalReportIds") or []))
    return {
        "id": INDEX_TRIAL,
        "registry": "https://clinicaltrials.gov/study/NCT04899349",
        "stage": row["clinicalStage"],
        "stop_categories": row["trialStopReasonCategories"],
        "diseases": row["diseases"],
        "drugs": row["drugs"],
        "clinical_target_rows_by_drug": dict(sorted(drugs.items())),
    }


def linkage_test(targets: list[Target], keep: set[str]) -> dict[str, Any]:
    """Mask just the index report's drug links, keeping the eligible targets fixed.

    A target with several links to this trial retains the event if *any* survives.
    Other reports, approvals, drug sets, tiers and stages stay fixed.
    """
    from dataclasses import replace

    masked = []
    lost: dict[str, list[str]] = {"T3": [], "T1_T2": []}
    for t in targets:
        row = t.trials.get(INDEX_TRIAL)
        new = t
        if row and not row["drug_ids"].intersection(keep):
            new = replace(t, trials={k: v for k, v in t.trials.items() if k != INDEX_TRIAL})
            if (t.outcome and not new.outcome and t.depmap_p05 is not None
                    and t.depmap_p05 <= DEPENDENT and t.tier in (T3, *T12)):
                lost["T3" if t.tier == T3 else "T1_T2"].append(t.gene)
        masked.append(new)
    return {**test(gene_units(masked), DEPENDENT), "lost_outcomes": lost, "kept_links": sorted(keep)}


def run(
    cache_dir: str | os.PathLike[str] | None = None,
    out_json: str | None = None,
    quiet: bool = False,
    release: str = DEFAULT_RELEASE,
    tiers: str | os.PathLike[str] | None = None,
) -> dict[str, Any]:
    tier_path = check_tiers(tiers)  # before any download
    log = (lambda s: None) if quiet else (lambda s: print(s, flush=True))
    started = time.time()
    cache = Path(cache_dir) if cache_dir else default_cache_dir()
    log(f"Inputs (Open Targets Platform {release} bulk release + gene tier table), cache {cache}")
    paths = fetch_inputs(cache, release, log)
    tier_rows, archived = load_tiers(tier_path)
    ot = load_open_targets(paths)

    report: dict[str, Any] = {
        "reproduction": "pseudoreplication",
        "claim": "T3 vs T1/T2 for a Phase II/III Negative stop on an unapproved target, by gene and identical oncology drug set. This proxy cannot establish an efficacy failure.",
        "preprint_doi": PREPRINT_DOI,
        "preprint_url": PREPRINT_URL,
        "software_version": __version__,
        "counts": "n = n_compared = sum(table). n_eligible includes tiers outside T3 vs T1/T2. Cells: T3 with, without, T1/T2 with, without. Published refers to the historical v24 summary.",
        "index_report": index_report(ot),
        "open_targets_release": release,
        "inputs": {k: {"source": v[0], "sha256": v[1], "licence": v[2]} for k, v in inputs_for(release).items()},
        "uses_cybergenic_services": False,
        "published": {
            name: {**v, "n_eligible": v["n"], "n_compared": sum(v["table"]), "n": sum(v["table"])}
            for name, v in PUBLISHED.items()
        },
    }

    # ---- Faithful path --------------------------------------------------- #
    targets = build_targets(ot, tier_rows, "keyword")
    diag: dict[str, int] = {}
    groups = groups_by_identical_drugs(targets)
    collapsed = collapse(groups, diag)
    faithful = {"gene": _panel(gene_units(targets)), "collapsed": _panel(collapsed)}
    report["faithful"] = {
        "n_targets": len(targets),
        "n_mechanisms": len(collapsed),
        "n_multi_gene_groups": sum(1 for g in groups if len(g) > 1),
        "collapse_order_dependence": {"modal_tier_ties": diag.get("modal_tier_ties", 0), "outcome_disagreements": diag.get("outcome_disagreements", 0)},
        **faithful,
    }

    # Gene-by-gene agreement with what the original run archived.
    rec = {t.gene: t for t in targets}
    sig_size = {t.gene: len(g) for g in groups for t in g}
    orig = {g for g, a in archived.items() if a["ot_oncology_n_trials"] not in ("", "0")}
    both = sorted(orig & set(rec))
    agree = {
        "n_trials": sum(1 for g in both if int(archived[g]["ot_oncology_n_trials"]) == rec[g].n_trials),
        "p23_negative_stops": sum(1 for g in both if int(archived[g]["ot_oncology_p23_neg_stops"] or 0) == rec[g].n_neg_p23),
        "max_stage": sum(1 for g in both if archived[g]["ot_oncology_max_stage"] == rec[g].max_stage),
        "shared_drug_set_size": sum(1 for g in both if int(archived[g]["ot_complex_subunits"] or 0) == sig_size[g]),
    }
    agree["any_p23_negative_stop"] = sum(
        1 for g in both if (int(archived[g]["ot_oncology_p23_neg_stops"] or 0) > 0) == (rec[g].n_neg_p23 > 0)
    )
    lower = sum(1 for g in both if int(archived[g]["ot_oncology_n_trials"]) < rec[g].n_trials)
    report["gene_by_gene"] = {
        "archived_targets": len(orig),
        "recomputed_targets": len(rec),
        "in_both": len(both),
        "only_archived": sorted(orig - set(rec)),
        "only_recomputed": sorted(set(rec) - orig),
        "agreeing": agree,
        "archived_trial_count_lower": lower,
        "archived_trial_count_higher": sum(1 for g in both if int(archived[g]["ot_oncology_n_trials"]) > rec[g].n_trials),
        "note": (
            "The original queried the first 5,000 of the targets Open Targets associates with MONDO_0004992 "
            "(10 pages of 500 by overall score), so clinically evidenced targets ranked lower were never read. "
            "This module takes every target with clinical evidence under MONDO_0004992."
        ),
    }
    # For comparison only: the same recomputation inside the original's target universe.
    restricted = [t for t in targets if t.gene in orig]
    rgroups = groups_by_identical_drugs(restricted)
    report["faithful_in_original_universe"] = {
        "what": "Recomputed from the bulk release, but only for the targets the original run analysed (to separate the universe difference from per-target differences).",
        "n_targets": len(restricted),
        "gene": _panel(gene_units(restricted)),
        "collapsed": _panel(collapse(rgroups)),
    }

    # ---- Where it holds or breaks --------------------------------------- #
    gene_dep = faithful["gene"]["dependent"]
    sens: dict[str, Any] = {}

    complex_i = [g for g in groups if any(t.gene.startswith(COMPLEX_I_PREFIX) for t in g)]
    drop = {t.gene for g in complex_i for t in g}
    sens["S1_drop_complex_I_group_only"] = {
        "what": "Keep gene-level units but remove the identical-drug-set group(s) containing NDUF* Complex I genes.",
        "removed_genes": len(drop),
        "groups_removed": [sorted(t.gene for t in g)[:8] + ([f"... {len(g)} genes"] if len(g) > 8 else []) for g in complex_i],
        **_panel(gene_units([t for t in targets if t.gene not in drop])),
    }

    def dep_first(limit: float) -> dict[str, Any]:
        sub = [t for t in targets if t.depmap_p05 is not None and t.depmap_p05 <= limit]
        return test(collapse(groups_by_identical_drugs(sub)))

    sens["S2_dependency_per_gene_then_collapse"] = {
        "what": "Select DepMap-dependent genes on their own p05 first, then collapse identical drug sets within them (the original collapsed first and re-judged dependency on the group median).",
        "dependent": dep_first(DEPENDENT),
        "strong": dep_first(STRONG),
    }
    sens["S3_collapse_by_any_shared_drug"] = {
        "what": "Coarser mechanism: genes join one unit when they share any oncology drug (connected components).",
        "n_units": len(groups_by_shared_drug(targets)),
        **_panel(collapse(groups_by_shared_drug(targets))),
    }
    onto = build_targets(ot, tier_rows, "ontology")
    sens["S4_oncology_trials_by_ontology"] = {
        "what": f"An oncology trial is one whose disease sits under {CANCER_ROOT} in the ontology, instead of the disease-name keyword list.",
        "n_targets": len(onto),
        "gene": _panel(gene_units(onto)),
        "collapsed": _panel(collapse(groups_by_identical_drugs(onto))),
    }

    base = gene_dep
    infl = []
    for g in groups:
        if len(g) < 2:
            continue
        names = {t.gene for t in g}
        r = test(gene_units([t for t in targets if t.gene not in names]), DEPENDENT)
        infl.append({
            "group": sorted(names)[:6] + ([f"... {len(names)} genes"] if len(names) > 6 else []),
            "size": len(names),
            "dependent_gene_or_without": r["or"],
            "p_without": r["p"],
        })
    infl.sort(key=lambda x: (x["dependent_gene_or_without"] if x["dependent_gene_or_without"] not in (None, math.inf) else 99))
    sens["S5_leave_one_group_out"] = {
        "what": "Gene-level DepMap-dependent test with one multi-gene drug-set group removed at a time; the groups whose removal weakens it most.",
        "baseline": base,
        "most_influential": infl[:6],
    }
    # S6: does the gene-level signal rest on individual trial records?
    dep_targets = [t for t in targets if t.depmap_p05 is not None and t.depmap_p05 <= DEPENDENT and (t.tier == T3 or t.tier in T12)]
    candidate_trials = sorted({
        rid for t in dep_targets if t.outcome
        for rid, x in t.trials.items() if 2.0 <= x["rank"] <= 3.0 and "Negative" in x["cats"]
    })

    def without_trial(rid: str) -> list[Target]:
        out = []
        for t in targets:
            if rid in t.trials:
                t = Target(t.gene, t.tier, t.depmap_p05, t.drugs, {k: v for k, v in t.trials.items() if k != rid}, t.approved, t.max_stage)
            out.append(t)
        return out

    trial_rows = []
    for rid in candidate_trials:
        r = test(gene_units(without_trial(rid)), DEPENDENT)
        carried = sum(1 for t in dep_targets if t.tier == T3 and t.outcome and rid in t.trials
                      and t.n_neg_p23 == 1)
        trial_rows.append({"trial": rid, "t3_targets_losing_outcome": carried, "dependent_gene_or_without": r["or"], "ci95": r["ci95"], "p_without": r["p"]})
    trial_rows.sort(key=lambda x: -x["t3_targets_losing_outcome"])
    sens["S6_leave_one_trial_out"] = {
        "what": "Gene-level DepMap-dependent test with one Phase II/III negative-stop trial removed from every target at a time; the trials that carry the most T3 outcomes.",
        "trials_tested": len(candidate_trials),
        "most_influential": trial_rows[:5],
    }
    linked = set(report["index_report"]["clinical_target_rows_by_drug"])
    sens["S7_index_drug_links"] = {
        "what": "Post hoc, fixed eligible genes and disease. Vary only the allowed drug links for NCT04899349. This does not simulate an entire release change.",
        "all_links": linkage_test(targets, linked),
        "without_metformin": linkage_test(targets, linked - {METFORMIN}),
        "only_metformin": linkage_test(targets, linked & {METFORMIN}),
        "only_dapagliflozin": linkage_test(targets, linked & {DAPAGLIFLOZIN}),
        "no_links": linkage_test(targets, set()),
    }
    report["sensitivity"] = sens

    # ---- Verdict --------------------------------------------------------- #
    gene_sig = gene_dep["or"] not in (None,) and gene_dep["or"] > 1 and gene_dep["p"] < 0.05
    col_null = faithful["collapsed"]["dependent"]["p"] >= 0.05
    s1 = sens["S1_drop_complex_I_group_only"]["dependent"]
    report["verdict"] = {
        "gene_level_association_reproduces": gene_sig,
        "collapsed_not_significant": col_null,
        "signal_lost_without_complex_I": gene_sig and not (s1["or"] is not None and s1["or"] > 1 and s1["p"] < 0.05),
        "gene_level_rests_on_one_trial": [
            x["trial"] for x in sens["S6_leave_one_trial_out"]["most_influential"] if x["p_without"] >= 0.05
        ] if gene_sig else [],
        "elapsed_sec": round(time.time() - started, 1),
    }

    # ---- Print ------------------------------------------------------------ #
    log("")
    log("Faithful recomputation (T3 vs T1+T2, outcome: unapproved target with a Phase II/III trial stopped as Negative)")
    for unit in ("gene", "collapsed"):
        for sub in ("all", "dependent", "strong"):
            pub = PUBLISHED[f"{unit}_{sub}"]
            log(f"  {unit:9s} {sub:9s}  recomputed {_fmt(faithful[unit][sub])}   v24 compared={sum(pub['table'])}/{pub['n']} eligible 2x2={pub['table']} OR={pub['or']} p={pub['p']:.3g}")
    rx = report["faithful_in_original_universe"]
    log(f"\nSame recomputation inside the original's {rx['n_targets']} targets (comparison only)")
    for unit in ("gene", "collapsed"):
        for sub in ("all", "dependent", "strong"):
            log(f"  {unit:9s} {sub:9s}  {_fmt(rx[unit][sub])}")
    gb = report["gene_by_gene"]
    log(f"\nGene by gene: {gb['in_both']} targets in both, {len(gb['only_archived'])} only archived, {len(gb['only_recomputed'])} only recomputed")
    for k, v in gb["agreeing"].items():
        log(f"  {k:22s} agrees for {v}/{gb['in_both']}")
    log(f"  archived trial count lower than recomputed for {gb['archived_trial_count_lower']}, higher for {gb['archived_trial_count_higher']}")
    co = report["faithful"]["collapse_order_dependence"]
    log(f"Collapse choices that depend on order: {co['modal_tier_ties']} modal-tier ties, {co['outcome_disagreements']} groups whose members disagree on the outcome")
    log("\nWhere it holds or breaks")
    log(f"  S1 drop the Complex I group only ({sens['S1_drop_complex_I_group_only']['removed_genes']} genes), dependent: {_fmt(s1)}")
    s2 = sens["S2_dependency_per_gene_then_collapse"]
    log(f"  S2 dependency per gene, then collapse:   dependent {_fmt(s2['dependent'])}   strong {_fmt(s2['strong'])}")
    s3 = sens["S3_collapse_by_any_shared_drug"]
    log(f"  S3 collapse by any shared drug ({s3['n_units']} units): dependent {_fmt(s3['dependent'])}")
    s4 = sens["S4_oncology_trials_by_ontology"]
    log(f"  S4 ontology oncology rule: gene dependent {_fmt(s4['gene']['dependent'])}   collapsed dependent {_fmt(s4['collapsed']['dependent'])}")
    log("  S5 groups whose removal weakens the gene-level dependent signal most:")
    for x in sens["S5_leave_one_group_out"]["most_influential"]:
        log(f"     {x['size']:3d} genes {', '.join(x['group'][:4])}: OR {x['dependent_gene_or_without']} p={x['p_without']:.3g}")
    log("  S6 trials whose removal changes the gene-level dependent signal most:")
    for x in sens["S6_leave_one_trial_out"]["most_influential"][:3]:
        log(f"     {x['trial']}: {x['t3_targets_losing_outcome']} T3 targets lose the outcome; OR {x['dependent_gene_or_without']} {x['ci95']} p={x['p_without']:.3g}")
    index = report["index_report"]
    log(f"  {INDEX_TRIAL}: {index['stop_categories']} {index['diseases']} {index['drugs']}")
    log("  S7 index trial only, fixed cohort. Negative is a stop category, not an efficacy adjudication.")
    for name, row in sens["S7_index_drug_links"].items():
        if name != "what":
            log(f"     {name}: {_fmt(row)}")
    v = report["verdict"]
    log(
        f"\nVerdict: gene-level association reproduces: {v['gene_level_association_reproduces']}; "
        f"collapsed test nonsignificant: {v['collapsed_not_significant']}; "
        f"signal lost without Complex I: {v['signal_lost_without_complex_I']}; "
        f"gene-level signal lost by removing one trial: {', '.join(v['gene_level_rests_on_one_trial']) or 'none'}"
    )

    if out_json:
        Path(out_json).write_text(json.dumps(report, indent=2, default=lambda o: sorted(o) if isinstance(o, (set, frozenset)) else str(o)))
        log(f"Report written to {out_json}")
    return report
