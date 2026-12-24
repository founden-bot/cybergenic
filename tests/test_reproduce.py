"""Offline tests for the pseudoreplication reproduction (no network).

The full run downloads about 110 MB of pinned Open Targets files and needs the gene
tier table, which is not public: set CYBERGENIC_TIERS to its path to run it.
"""

from __future__ import annotations

import math
import os

import pytest

from cybergenic.reproduce import pseudoreplication as P


# Two-sided Fisher exact p-values from scipy.stats.fisher_exact for the published tables.
SCIPY = {
    (39, 109, 37, 291): 7.037e-05,
    (31, 39, 18, 122): 1.391e-06,
    (24, 27, 12, 106): 2.880e-07,
    (6, 61, 23, 180): 0.6569,
    (2, 23, 10, 54): 0.4973,
    (2, 12, 4, 45): 0.6071,
}


@pytest.mark.parametrize("table,expected", list(SCIPY.items()))
def test_fisher_matches_scipy_on_published_tables(table, expected):
    oddsr, p = P.fisher_exact(*table)
    assert p == pytest.approx(expected, rel=1e-3)
    a, b, c, d = table
    assert oddsr == pytest.approx(a * d / (b * c))


def test_published_tables_recompute_to_published_statistics():
    for name, pub in P.PUBLISHED.items():
        oddsr, p = P.fisher_exact(*pub["table"])
        assert round(oddsr, 2) == pytest.approx(pub["or"], abs=0.01), name
        assert p == pytest.approx(pub["p"], rel=0.01), name


def test_fisher_edge_cases():
    oddsr, p = P.fisher_exact(5, 0, 0, 5)
    assert math.isinf(oddsr) and p == pytest.approx(0.007937, rel=1e-3)
    assert P.fisher_exact(3, 3, 3, 3)[1] == pytest.approx(1.0)


def test_woolf_ci_brackets_the_estimate():
    lo, hi = P.woolf_ci(31, 39, 18, 122)
    assert lo < 31 * 122 / (39 * 18) < hi
    assert P.woolf_ci(0, 10, 5, 5) is not None  # Haldane correction keeps a zero cell usable


def _t(gene, tier, p05, drugs, negative):
    trials = {"t-" + gene: {"rank": 2.0, "cats": {"Negative"} if negative else set()}}
    return P.Target(gene, tier, p05, frozenset(drugs), trials)


def test_identical_drug_sets_collapse_to_one_mechanism():
    subunits = [_t(f"NDUFA{i}", P.T3, -0.8, {"D1", "D2"}, True) for i in range(1, 6)]
    others = [_t("EGFR", P.T12[0], -0.5, {"D3"}, False), _t("ERBB2", P.T12[0], -0.6, {"D4"}, True)]
    groups = P.groups_by_identical_drugs(subunits + others)
    assert sorted(len(g) for g in groups) == [1, 1, 5]
    units = P.collapse(groups)
    assert len(units) == 3
    gene_level = P.test(P.gene_units(subunits + others))
    mech_level = P.test(units)
    assert gene_level["table"] == [5, 0, 1, 1]
    assert mech_level["table"] == [1, 0, 1, 1]


def test_shared_drug_components_join_partial_overlaps():
    a = _t("A", P.T3, -0.5, {"X"}, False)
    b = _t("B", P.T3, -0.5, {"X", "Y"}, False)
    c = _t("C", P.T3, -0.5, {"Y"}, False)
    d = _t("D", P.T3, -0.5, {"Z"}, False)
    sizes = sorted(len(g) for g in P.groups_by_shared_drug([a, b, c, d]))
    assert sizes == [1, 3]


def test_collapse_reports_order_dependent_choices():
    grp = [_t("A", P.T3, -0.5, {"X"}, True), _t("B", P.T12[0], -0.5, {"X"}, True)]
    diag: dict[str, int] = {}
    P.collapse([grp], diag)
    assert diag.get("modal_tier_ties") == 1


def test_every_download_is_public_and_pinned():
    for release in P.RELEASES:
        for name, (url, sha) in P.downloads_for(release).items():
            assert len(sha) == 64 and url.startswith(P.OT_FTP), (release, name)
        assert P.TIER_FILE not in P.downloads_for(release)
        assert P.TIER_FILE in P.inputs_for(release)


def test_run_refuses_before_downloading_without_the_right_tier_table(tmp_path, monkeypatch):
    def no_network(*_args, **_kwargs):
        raise AssertionError("must not download")

    monkeypatch.setattr(P, "_download", no_network)
    with pytest.raises(ValueError, match="hello@cybergenic.im"):
        P.run(cache_dir=tmp_path, quiet=True)
    with pytest.raises(ValueError, match="no tier table"):
        P.run(cache_dir=tmp_path, quiet=True, tiers=tmp_path / "missing.csv")
    other = tmp_path / "tiers.csv"
    other.write_text("gene,translational_tier\n", encoding="utf-8")
    with pytest.raises(ValueError, match="not the tier table"):
        P.run(cache_dir=tmp_path, quiet=True, tiers=other)


@pytest.mark.skipif(not os.environ.get("CYBERGENIC_TIERS"), reason="needs the gene tier table: set CYBERGENIC_TIERS to its path")
@pytest.mark.parametrize("release", ["26.09", "26.12"])
def test_full_reproduction_gives_the_published_tables(tmp_path, release):
    from cybergenic.preprint_check import check_trial_report

    rep = P.run(
        cache_dir=os.environ.get("CYBERGENIC_REPRODUCE_CACHE") or tmp_path,
        quiet=True, release=release, tiers=os.environ["CYBERGENIC_TIERS"],
    )
    check_trial_report(rep)
    assert rep["verdict"]["collapsed_not_significant"]


def test_count_excludes_other_tiers_after_dependency_filter():
    rows = [_t(str(i), tier, -0.5, {"D"}, False)
            for i, tier in enumerate([P.T3, *P.T12, "T1B", "T4"])]
    rows.append(_t("weak", P.T3, -0.2, {"D"}, True))
    result = P.test(P.gene_units(rows), P.DEPENDENT)
    assert result["n_eligible"] == 5
    assert result["excluded_by_tier"] == {"T1B": 1, "T4": 1}
    assert result["n_compared"] == result["n"] == sum(result["table"]) == 3


def test_link_mask_keeps_other_drugs_and_other_trials():
    def event(*drugs):
        return {"rank": 2, "cats": {"Negative"}, "drug_ids": set(drugs)}
    a, b, c = [_t(g, P.T3, -.5, {"D"}, False) for g in "ABC"]
    a.trials = {P.INDEX_TRIAL: event(P.METFORMIN)}
    b.trials = {P.INDEX_TRIAL: event(P.METFORMIN, "D")}
    c.trials = {P.INDEX_TRIAL: event(P.METFORMIN), "other": event("D")}
    result = P.linkage_test([a, b, c], {"D"})
    assert result["table"] == [2, 1, 0, 0]
    assert result["lost_outcomes"]["T3"] == ["A"]
    assert a.outcome and b.outcome and c.outcome
