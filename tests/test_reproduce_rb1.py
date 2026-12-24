"""Offline tests for the RB1 -> CKS1B reproduction (no network).

The full run downloads about 2.6 GB of pinned public DepMap 24Q4 files plus
160 MB of DEMETER2 (cached after the first run). It is exercised by
.github/workflows/reproduce.yml, or locally with CYBERGENIC_REPRODUCE_RB1=1
(optionally CYBERGENIC_REPRODUCE_CACHE pointing at a directory that already
holds depmap-24q4/ and demeter2/).
"""

from __future__ import annotations

import os
import re

import numpy as np
import pytest
from scipy import stats

from cybergenic.reproduce import rb1_cks1b as R

HEX64 = re.compile(r"^[0-9a-f]{64}$")


def test_all_inputs_pinned_by_sha256_and_public_only():
    # Every DepMap file and DEMETER2 carries a 64-hex SHA-256 and a figshare id.
    for name, (fid, sha, lic, _mb) in R.DEPMAP_FILES.items():
        assert fid.isdigit(), name
        assert HEX64.match(sha), name
        assert "CC BY 4.0" in lic, name
    d2name, d2id, d2sha, d2lic, _d2mb = R.DEMETER2_FILE
    assert d2id.isdigit() and HEX64.match(d2sha) and "CC BY 4.0" in d2lic
    # No input points at a Cybergenic service: the proof must be independent.
    blob = repr(R.DEPMAP_FILES) + repr(R.DEMETER2_FILE) + R.FIGSHARE
    assert "cybergenic" not in blob.lower()
    assert R.FIGSHARE.startswith("https://ndownloader.figshare.com/")


def test_ols_single_matches_a_known_regression():
    # OLS beta on a controlled design: y = 1.5*x + 0.3*cov + noise=0 -> beta=1.5 exactly.
    rng = np.random.default_rng(0)
    n = 200
    x = np.array([1.0] * 60 + [0.0] * 140)
    cov = rng.normal(size=n)
    y = 1.5 * x + 0.3 * cov
    res = R.ols_single(x, y, [cov])
    assert res["beta"] == pytest.approx(1.5, abs=1e-6)
    assert res["n_comp"] == 60 and res["n_wt"] == 140


def test_ols_single_underpowered_returns_none():
    assert R.ols_single([1.0, 1.0, 0.0], [0.1, 0.2, 0.3], []) is None


def test_mw_summary_matches_scipy():
    a = [-1.0, -0.9, -1.1, -0.8, -1.2]
    b = [-0.6, -0.5, -0.7, -0.4, -0.65, -0.55]
    got = R.mw_summary(a, b)
    exp2 = stats.mannwhitneyu(a, b).pvalue
    exp1 = stats.mannwhitneyu(a, b, alternative="less").pvalue
    assert got["mw_p2"] == pytest.approx(exp2)
    assert got["mw_p1_less"] == pytest.approx(exp1)
    assert got["delta_med"] == pytest.approx(float(np.median(a) - np.median(b)), abs=1e-9)


def test_mw_summary_underpowered():
    assert R.mw_summary([1.0, 2.0], [3.0])["status"] == "underpowered"


def test_published_constants_are_coherent():
    # The archived CRISPR signal is strongly negative and significant; the
    # monoallelic control is the thin (n=6) non-significant comparison.
    assert R.PUBLISHED["crispr_full12"]["beta"] < -0.30
    assert R.PUBLISHED["crispr_full12"]["p_two_sided"] < 1e-15
    assert R.PUBLISHED["crispr_monoallelic_mw"]["n_a"] == 6
    assert R.PUBLISHED["crispr_monoallelic_mw"]["mw_p2"] > 0.2
    # CKS1B is not the strongest RB1-null dependency in the archived head-to-head.
    h = R.PUBLISHED["head_to_head_full12_beta"]
    assert h["SKP2"] < h["CKS1B"] and h["E2F3"] < h["CKS1B"]


def test_agree_flags_match_and_mismatch():
    row_ok = R._agree({"beta": -0.3358, "n_comp": 61}, {"beta": -0.3358, "n_comp": 61}, ["beta", "n_comp"])
    assert row_ok["ok"]
    row_bad = R._agree({"beta": -0.10, "n_comp": 61}, {"beta": -0.3358, "n_comp": 61}, ["beta", "n_comp"])
    assert not row_bad["ok"]


@pytest.mark.skipif(
    os.environ.get("CYBERGENIC_REPRODUCE_RB1") != "1",
    reason="set CYBERGENIC_REPRODUCE_RB1=1 to run the full ~2.6 GB DepMap reproduction",
)
def test_full_reproduction_matches_archive_and_holds():
    cache = os.environ.get("CYBERGENIC_REPRODUCE_CACHE")
    rep = R.run(cache_dir=cache, quiet=True)
    v = rep["verdict"]
    # Faithful recompute reproduces the archived statistics exactly.
    assert v["faithful_reproduces"] is True
    # The claim is robust (the point of this reproduction).
    assert v["claim_holds_survives_12conf"]
    assert v["claim_holds_1q21_diploid"]
    assert v["claim_holds_demeter2_rnai"]
    assert v["claim_holds_after_sclc_removal"]
    # The two documented caveats surface.
    assert v["monoallelic_null_rests_on_n"] == 6
    assert v["cks1b_is_top_rb1null_dependency"] is False
    assert any(g == "SKP2" for g, _b in v["stronger_rb1null_dependencies_than_cks1b"])
