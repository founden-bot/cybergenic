"""Reproduce the preprint's RB1 -> CKS1B dependency claim from public inputs alone.

The claim (Cybergenic 2026 Technical Preprint, Program 10 Milestone 3,
corrected edition v2): cancer cell lines with complete (biallelic) loss of the
tumour suppressor RB1 depend more strongly on CKS1B than RB1-wild-type lines, and
this association survives a 12-confounder regression, a strictly 1q21.3-diploid
subset (so it is not the CKS1B amplicon), and an orthogonal RNAi screen
(DEMETER2); six monoallelic lines cannot establish specificity.

What this module does, with no Cybergenic service involved:

1. Downloads the DepMap Public 24Q4 release files it needs (CC BY 4.0, Broad
   Institute, figshare DOI 10.25452/figshare.plus.27993248) and the DEMETER2
   combined RNAi scores (CC BY 4.0, figshare DOI 10.6084/m9.figshare.6025238),
   each pinned by SHA-256. A file whose bytes differ stops the run.
2. Recomputes the original analysis (run_p10_m3_h1_rb1_cks1b_confounders.py in
   the Cybergenic repository) from those files: the same PatientID-deduplicated,
   non-hypermutator model set, the same RB1 complete-loss definition, the same
   confounder ladder, the same 1q21-diploid subset, the same DEMETER2 battery.
3. Compares every recomputed statistic with the value the original run archived.
4. Varies one choice at a time to show where the conclusion holds and where it
   breaks: the RB1 loss definition, the 1q21 copy-number threshold, the
   confounder set, which lineages are kept (SCLC is near-universally RB1-null),
   the monoallelic specificity control, and CKS1B against neighbouring
   cell-cycle dependencies.

Nothing here reads a Cybergenic file or API. Every input is a public figshare
download verified against a pinned SHA-256.
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import os
import re
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Callable

import numpy as np
from scipy import stats

from ..constants import PREPRINT_URL, __version__
from .pseudoreplication import _download, _sha256, default_cache_dir

FIGSHARE = "https://ndownloader.figshare.com/files"
DEPMAP_DOI = "10.25452/figshare.plus.27993248"
DEPMAP_LICENCE = "CC BY 4.0 (Broad Institute, DepMap Public 24Q4)"
DEMETER2_DOI = "10.6084/m9.figshare.6025238.v6"
DEMETER2_LICENCE = "CC BY 4.0 (Broad Institute, DEMETER2 combined RNAi)"

# local name -> (figshare file id, sha256, licence, approx MB). CSV increases the
# size, but only a handful of gene columns are read from each wide file.
DEPMAP_FILES: dict[str, tuple[str, str, str, int]] = {
    "Model.csv": ("51065297", "b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa", DEPMAP_LICENCE, 1),
    "OmicsSignatures.csv": ("51065726", "2eb6d83065db5b591d9904339a1eaeb769a4db8593fe80a135399d7708b39bef", DEPMAP_LICENCE, 1),
    "OmicsSomaticMutations.csv": ("51065732", "92e86ab6a8457ef99908daf2a2c82d9529320e23cd6c6b7adc128adc1e0f41c8", DEPMAP_LICENCE, 339),
    "OmicsCNGene.csv": ("51065324", "4851d3e939d48837a39a0f01294deb90fa507a85703586a927b77474f999134c", DEPMAP_LICENCE, 1395),
    "OmicsExpressionProteinCodingGenesTPMLogp1.csv": ("51065489", "2a71dc94110efcc0221eae821bb93a9f03b54bea16f005818911a09d33383d56", DEPMAP_LICENCE, 507),
    "CRISPRGeneEffect.csv": ("51064667", "3d8f3ec6dbf2db7ff834b79b508622ec0b226f3518003fe96ecf5a4fcf167e3b", DEPMAP_LICENCE, 429),
}
DEMETER2_FILE = ("D2_combined_gene_dep_scores.csv", "13515395", "6bfe7b24ef191debccd502b7dfe61c4b0763caba3e02c6c14e521c8226bb98a7", DEMETER2_LICENCE, 161)

# The archived statistics this module tests (data/p10-m3-rb1-cks1b-and-3axis-atlas-2026-12-19.json).
PUBLISHED = {
    "crispr_unadjusted_mw": {"n_a": 61, "n_b": 598, "delta_med": -0.3576, "mw_p2": 2.568e-16},
    "crispr_full12": {"n_comp": 61, "n_wt": 598, "beta": -0.3358, "se": 0.0393, "t": -8.546, "p_two_sided": 9.888e-17},
    "crispr_diploid_mw": {"n_a": 33, "n_b": 411, "delta_med": -0.4064, "mw_p2": 1.841e-12},
    "crispr_monoallelic_mw": {"n_a": 6, "n_b": 598, "delta_med": -0.1773, "mw_p2": 0.2549},
    "crispr_non_sclc_full12": {"n_comp": 42, "n_wt": 548, "beta": -0.2841, "p_two_sided": 1.059e-10},
    "rnai_full12": {"n_comp": 35, "n_wt": 399, "beta": -0.2182, "se": 0.0425, "t": -5.134, "p_two_sided": 4.434e-07},
    "rnai_unadjusted_mw": {"n_a": 35, "n_b": 399, "delta_med": -0.1657, "mw_p2": 1.327e-05},
    "head_to_head_full12_beta": {"CKS1B": -0.3358, "SKP2": -0.6067, "CDK2": -0.2728, "E2F3": -0.4133, "AURKB": -0.0686, "CKS2": -0.0233},
}

# Verbatim from run_p10_m3_h1_rb1_cks1b_confounders.py.
PROLIF_GENES = ["MKI67", "TOP2A", "PCNA", "MCM2", "CCNA2", "CDK1", "AURKA", "E2F1"]
FOCUS_GENES = [
    "RB1", "TP53", "CDKN2A", "ATRX",
    "CKS1B", "CKS2", "SKP2", "CDKN1B", "CDKN1A", "CDK2", "CCNE1", "E2F3", "AURKB", "RB1",
    "PELO", "FOCAD", "KIF22",
] + PROLIF_GENES
TSGS = {"RB1", "TP53", "CDKN2A", "ATRX", "CDKN1B", "FOCAD"}


# --------------------------------------------------------------------------- #
# Inputs
# --------------------------------------------------------------------------- #

def fetch_inputs(cache_dir: Path, log: Callable[[str], None] = print) -> dict[str, Path]:
    """Download each pinned public input once and verify it against its SHA-256."""
    paths: dict[str, Path] = {}
    depmap_dir = cache_dir / "depmap-24q4"
    depmap_dir.mkdir(parents=True, exist_ok=True)
    for name, (fid, sha, _lic, mb) in DEPMAP_FILES.items():
        dest = depmap_dir / name
        if dest.exists() and _sha256(dest) == sha:
            paths[name] = dest
            continue
        if dest.exists():
            dest.unlink()
        log(f"  fetching {name} (~{mb} MB) ...")
        _download(f"{FIGSHARE}/{fid}", dest, sha)
        log(f"  fetched {name} ({dest.stat().st_size / 1e6:.1f} MB, sha256 ok)")
        paths[name] = dest
    d2name, d2id, d2sha, _d2lic, d2mb = DEMETER2_FILE
    d2dir = cache_dir / "demeter2"
    d2dir.mkdir(parents=True, exist_ok=True)
    dest = d2dir / d2name
    if not (dest.exists() and _sha256(dest) == d2sha):
        if dest.exists():
            dest.unlink()
        log(f"  fetching {d2name} (~{d2mb} MB) ...")
        _download(f"{FIGSHARE}/{d2id}", dest, d2sha)
        log(f"  fetched {d2name} ({dest.stat().st_size / 1e6:.1f} MB, sha256 ok)")
    paths[d2name] = dest
    return paths


# --------------------------------------------------------------------------- #
# Statistics (verbatim from the original analysis)
# --------------------------------------------------------------------------- #

def norm_name(s: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", (s or "").upper())


def ols_single(x_vec, y_vec, cov_cols):
    x = np.asarray(x_vec, dtype=np.float64)
    y = np.asarray(y_vec, dtype=np.float64)
    mask = np.isfinite(x) & np.isfinite(y)
    for c in cov_cols:
        mask &= np.isfinite(c)
    x = x[mask]
    y = y[mask]
    n = len(y)
    n1 = int(np.sum(x == 1))
    n0 = int(np.sum(x == 0))
    if n < 15 or n1 < 3 or n0 < 10:
        return None
    cols = [np.ones(n, dtype=np.float64), x] + [np.asarray(c, dtype=np.float64)[mask] for c in cov_cols]
    X = np.column_stack(cols)
    keep = [0, 1]
    for j in range(2, X.shape[1]):
        if np.std(X[:, j]) > 1e-10:
            keep.append(j)
    X = X[:, keep]
    b, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ b
    rank = np.linalg.matrix_rank(X)
    df = max(n - rank, 1)
    xtx_inv = np.linalg.pinv(X.T @ X)
    cov = xtx_inv * (np.sum(res ** 2) / df)
    se = float(math.sqrt(max(cov[1, 1], 1e-18)))
    t = float(b[1] / se)
    p2 = float(2.0 * stats.t.sf(abs(t), df))
    p1 = float(stats.t.cdf(t, df))
    return {
        "n_comp": n1, "n_wt": n0,
        "beta": round(float(b[1]), 4),
        "se": round(se, 4),
        "t": round(t, 3),
        "p_two_sided": p2,
        "p_one_sided_less": p1,
    }


def mw_summary(a, b):
    a = [x for x in a if x is not None and math.isfinite(x)]
    b = [x for x in b if x is not None and math.isfinite(x)]
    if len(a) < 3 or len(b) < 3:
        return {"n_a": len(a), "n_b": len(b), "status": "underpowered"}
    r2 = stats.mannwhitneyu(a, b)
    r1 = stats.mannwhitneyu(a, b, alternative="less")
    return {
        "n_a": len(a), "n_b": len(b),
        "med_a": round(float(np.median(a)), 4),
        "med_b": round(float(np.median(b)), 4),
        "delta_med": round(float(np.median(a) - np.median(b)), 4),
        "mw_p2": float(r2.pvalue),
        "mw_p1_less": float(r1.pvalue),
    }


def load_wide_csv(path, wanted_genes):
    wanted = set(wanted_genes)
    out = defaultdict(dict)
    with open(path) as f:
        rdr = csv.reader(f)
        hdr = next(rdr)
        col_idx = {}
        for i, h in enumerate(hdr[1:], start=1):
            g = h.split(" ")[0].strip()
            if g in wanted:
                col_idx[g] = i
        for row in rdr:
            mid = row[0].strip()
            for g, ci in col_idx.items():
                v = row[ci]
                if v not in ("", "NA", "NaN"):
                    try:
                        out[g][mid] = float(v)
                    except ValueError:
                        pass
    return out


# --------------------------------------------------------------------------- #
# Model loading and zygosity (verbatim logic)
# --------------------------------------------------------------------------- #

class Data:
    """Everything derived once from the public files, shared by every path."""

    def __init__(self, paths: dict[str, Path], log: Callable[[str], None] = print):
        depmap = paths["Model.csv"].parent
        self.models = {}
        with open(depmap / "Model.csv") as f:
            for r in csv.DictReader(f):
                self.models[r["ModelID"]] = r

        self.sigs = {}
        with open(depmap / "OmicsSignatures.csv") as f:
            for r in csv.DictReader(f):
                mid = r.get("ModelID") or r.get("")
                d = {}
                for k in ("Ploidy", "WGD", "Aneuploidy", "LoHFraction", "MSIScore"):
                    try:
                        if r.get(k) not in (None, "", "NA"):
                            d[k] = float(r[k])
                    except ValueError:
                        pass
                if mid:
                    self.sigs[mid] = d

        self.mut_count = Counter()
        self.lof_hits = defaultdict(list)
        self.any_mut = defaultdict(set)
        with open(depmap / "OmicsSomaticMutations.csv") as f:
            for r in csv.DictReader(f):
                mid = r.get("ModelID", "")
                g = r.get("HugoSymbol", "")
                self.mut_count[mid] += 1
                if g not in TSGS:
                    continue
                self.any_mut[(mid, g)].add(r.get("VariantInfo", ""))
                likely_lof = str(r.get("LikelyLoF", "")).strip().lower() == "true"
                vinfo = (r.get("VariantInfo") or "").upper()
                is_trunc = any(k in vinfo for k in ("NONSENSE", "FRAME_SHIFT", "SPLICE_SITE", "START_CODON"))
                if likely_lof or is_trunc:
                    try:
                        af = float(r.get("AF") or 0.5)
                    except ValueError:
                        af = 0.5
                    self.lof_hits[(mid, g)].append(af)

        self.cn = load_wide_csv(depmap / "OmicsCNGene.csv", set(FOCUS_GENES) | TSGS)
        self.expr = load_wide_csv(depmap / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", set(FOCUS_GENES) | TSGS)
        self.crispr = load_wide_csv(depmap / "CRISPRGeneEffect.csv", set(FOCUS_GENES))

        # PatientID-dedup, exclude hypermutators >= 1500 mutations
        self.clean_mids = []
        seen_pid = set()
        for mid, r in sorted(self.models.items()):
            if self.mut_count[mid] >= 1500:
                continue
            pid = r.get("PatientID") or mid
            if pid in seen_pid:
                continue
            seen_pid.add(pid)
            self.clean_mids.append(mid)

        # Proliferation composite (mean z across 8 proliferation genes)
        prolif_z = {}
        for pg in PROLIF_GENES:
            vals = [self.expr[pg][m] for m in self.clean_mids if m in self.expr[pg]]
            mu, sd = float(np.mean(vals)), float(np.std(vals))
            prolif_z[pg] = {m: (self.expr[pg][m] - mu) / max(sd, 1e-6) for m in self.clean_mids if m in self.expr[pg]}
        self.prolif_score = {}
        for m in self.clean_mids:
            zs = [prolif_z[pg][m] for pg in PROLIF_GENES if m in prolif_z[pg]]
            if len(zs) >= 6:
                self.prolif_score[m] = float(np.mean(zs))

        # DEMETER2 scores mapped onto the clean model set (CKS1B and neighbours)
        self.d2 = defaultdict(dict)
        d2path = paths.get("D2_combined_gene_dep_scores.csv")
        if d2path and d2path.exists():
            pid_to_clean = {(self.models[m].get("PatientID") or m): m for m in self.clean_mids}
            ccle_to_clean = {}
            for mid, r in self.models.items():
                if self.mut_count[mid] >= 1500:
                    continue
                cm = pid_to_clean.get(r.get("PatientID") or mid)
                if not cm:
                    continue
                cn_nm = (r.get("CCLEName") or "").strip().upper()
                if cn_nm and cn_nm not in ccle_to_clean:
                    ccle_to_clean[cn_nm] = cm
                sn = norm_name(r.get("StrippedCellLineName") or "")
                if sn and sn not in ccle_to_clean:
                    ccle_to_clean[sn] = cm
            with open(d2path) as f:
                rdr = csv.reader(f)
                hdr = next(rdr)
                cmap = []
                seen = set()
                for ci, col in enumerate(hdr[1:], start=1):
                    cu = col.strip().upper()
                    cm = ccle_to_clean.get(cu) or (ccle_to_clean.get(norm_name(cu.split("_")[0])) if "_" in cu else None)
                    if cm and cm not in seen:
                        seen.add(cm)
                        cmap.append((ci, cm))
                for row in rdr:
                    g = row[0].strip().split(" ")[0]
                    if g in ("CKS1B", "SKP2", "CDK2", "E2F3", "PELO", "KIF22"):
                        for ci, cm in cmap:
                            v = row[ci]
                            if v not in ("", "NA", "NaN"):
                                try:
                                    self.d2[g][cm] = float(v)
                                except ValueError:
                                    pass

        log(f"  clean PatientID-dedup models: {len(self.clean_mids)}")

    # ---- zygosity, parameterised so a sensitivity can vary one rule ---- #
    def classify_rb1(self, homdel_cn=0.35, mono_af_hi=0.65, mono_cn_lo=0.80):
        comp, mono, wt = set(), set(), set()
        for mid in self.clean_mids:
            rel_cn = self.cn["RB1"].get(mid, 1.0)
            lofs = self.lof_hits.get((mid, "RB1"), [])
            is_homdel = rel_cn <= homdel_cn
            is_biallelic = (len(lofs) >= 2) or (len(lofs) == 1 and (lofs[0] >= 0.70 or rel_cn <= 0.75))
            if is_homdel or is_biallelic:
                comp.add(mid)
            elif len(lofs) == 1 and lofs[0] < mono_af_hi and rel_cn >= mono_cn_lo:
                mono.add(mid)
            elif (mid, "RB1") not in self.any_mut and rel_cn >= mono_cn_lo:
                wt.add(mid)
        return comp, mono, wt

    def tp53_sets(self):
        comp, _, wt = self._classify("TP53")
        alt = set(comp)
        for mid in self.clean_mids:
            if (mid, "TP53") in self.any_mut:
                alt.add(mid)
        return alt, wt

    def _classify(self, g):
        comp, mono, wt = set(), set(), set()
        for mid in self.clean_mids:
            rel_cn = self.cn[g].get(mid, 1.0)
            lofs = self.lof_hits.get((mid, g), [])
            is_homdel = rel_cn <= 0.35
            is_biallelic = (len(lofs) >= 2) or (len(lofs) == 1 and (lofs[0] >= 0.70 or rel_cn <= 0.75))
            if is_homdel or is_biallelic:
                comp.add(mid)
            elif len(lofs) == 1 and lofs[0] < 0.65 and rel_cn >= 0.80:
                mono.add(mid)
            elif (mid, g) not in self.any_mut and rel_cn >= 0.80:
                wt.add(mid)
        return comp, mono, wt

    def is_sclc(self, m):
        st = (self.models[m].get("OncotreeSubtype") or "").lower()
        pd = (self.models[m].get("OncotreePrimaryDisease") or "").lower()
        return "small cell" in st or "small cell" in pd

    # ---- covariates (verbatim) ---- #
    def build_covs(self, ms, mode, target_cn_gene=None):
        cn, expr, sigs, models, prolif, mut_count = self.cn, self.expr, self.sigs, self.models, self.prolif_score, self.mut_count
        cols = []
        if "lin" in mode:
            lins = [models[m].get("OncotreeLineage", "Other") for m in ms]
            lc = Counter(lins)
            alins = sorted([l for l, cnt in lc.items() if cnt >= 5])[:-1]
            cols.extend([np.array([1.0 if sl == l else 0.0 for sl in lins]) for l in alins])
        if "cn" in mode and target_cn_gene:
            cvals = [cn[target_cn_gene][m] for m in ms if m in cn[target_cn_gene]]
            cmed = float(np.median(cvals)) if cvals else 1.0
            cols.append(np.array([cn[target_cn_gene].get(m, cmed) for m in ms]))
        if "prolif" in mode:
            pvals = [prolif[m] for m in ms if m in prolif]
            pmed = float(np.median(pvals)) if pvals else 0.0
            cols.append(np.array([prolif.get(m, pmed) for m in ms]))
        if "cellcycle" in mode:
            for cg in ("CDK2", "CCNE1", "SKP2"):
                ev = [expr[cg][m] for m in ms if m in expr[cg]]
                emed = float(np.median(ev)) if ev else 0.0
                cols.append(np.array([expr[cg].get(m, emed) for m in ms]))
        if "tp53" in mode:
            tp53_alt, _ = self._tp53_cache()
            cols.append(np.array([1.0 if m in tp53_alt else 0.0 for m in ms]))
        if "full12" in mode:
            for sk in ("Ploidy", "WGD", "Aneuploidy", "LoHFraction", "MSIScore"):
                vs = [sigs[m][sk] for m in ms if m in sigs and sk in sigs[m]]
                smed = float(np.median(vs)) if vs else 0.0
                cols.append(np.array([sigs.get(m, {}).get(sk, smed) for m in ms]))
            cols.append(np.array([1.0 if "suspension" in (models[m].get("GrowthPattern") or "").lower() else 0.0 for m in ms]))
            cols.append(np.array([1.0 if "rpmi" in (models[m].get("FormulationID") or "").lower() else 0.0 for m in ms]))
            cols.append(np.array([1.0 if "dmem" in (models[m].get("FormulationID") or "").lower() else 0.0 for m in ms]))
            cols.append(np.array([1.0 if (models[m].get("Sex") or "").lower() == "female" else 0.0 for m in ms]))
            cols.append(np.array([1.0 if (models[m].get("PrimaryOrMetastasis") or "").lower() == "metastatic" else 0.0 for m in ms]))
            cols.append(np.array([math.log10(mut_count[m] + 1.0) for m in ms]))
        return cols

    def _tp53_cache(self):
        if not hasattr(self, "_tp53"):
            self._tp53 = self.tp53_sets()
        return self._tp53


# --------------------------------------------------------------------------- #
# Batteries and sensitivities
# --------------------------------------------------------------------------- #

def run_battery(data: Data, comp_set, wt_set, dep_map, target_gene, mono_set=None):
    ms_c = [m for m in comp_set if m in dep_map]
    ms_w = [m for m in wt_set if m in dep_map]
    ms = ms_c + ms_w
    x = np.array([1.0] * len(ms_c) + [0.0] * len(ms_w))
    y = np.array([dep_map[m] for m in ms])
    res = {
        "unadjusted_mw": mw_summary([dep_map[m] for m in ms_c], [dep_map[m] for m in ms_w]),
        "ols_lineage": ols_single(x, y, data.build_covs(ms, ["lin"])),
        "ols_lineage_plus_1q21cn": ols_single(x, y, data.build_covs(ms, ["lin", "cn"], target_gene)),
        "ols_lineage_plus_prolif": ols_single(x, y, data.build_covs(ms, ["lin", "prolif"])),
        "ols_lineage_plus_cn_prolif_tp53": ols_single(x, y, data.build_covs(ms, ["lin", "cn", "prolif", "tp53"], target_gene)),
        "ols_full12_confounders": ols_single(x, y, data.build_covs(ms, ["lin", "cn", "prolif", "tp53", "full12"], target_gene)),
    }
    dip_c = [m for m in ms_c if data.cn[target_gene].get(m, 1.0) < 1.25]
    dip_w = [m for m in ms_w if data.cn[target_gene].get(m, 1.0) < 1.25]
    res["strict_diploid_subset"] = {"mw": mw_summary([dep_map[m] for m in dip_c], [dep_map[m] for m in dip_w])}
    if mono_set is not None:
        ms_m = [m for m in mono_set if m in dep_map]
        res["monoallelic_vs_wt"] = {"mw": mw_summary([dep_map[m] for m in ms_m], [dep_map[m] for m in ms_w])}
    return res


def _full12_beta_p(data: Data, comp, wt, dep_map, target):
    ms_c = [m for m in comp if m in dep_map]
    ms_w = [m for m in wt if m in dep_map]
    x = [1.0] * len(ms_c) + [0.0] * len(ms_w)
    y = [dep_map[m] for m in ms_c + ms_w]
    return ols_single(x, y, data.build_covs(ms_c + ms_w, ["lin", "cn", "prolif", "tp53", "full12"], target))


def sensitivities(data: Data, comp, mono, wt) -> dict:
    cks = data.crispr["CKS1B"]
    out: dict = {}

    # S1 - RB1 complete-loss definition varied one rule at a time
    s1 = {}
    for label, kw in [
        ("homozygous_deletion_only", dict(homdel_cn=0.35, mono_af_hi=-1, mono_cn_lo=2.0)),  # no mono; comp via homdel/biallelic only (same comp set)
        ("stricter_homdel_0.25", dict(homdel_cn=0.25)),
        ("looser_homdel_0.50", dict(homdel_cn=0.50)),
    ]:
        c2, _m2, w2 = data.classify_rb1(**kw)
        r = _full12_beta_p(data, c2, wt, cks, "CKS1B")
        s1[label] = {"n_comp": len(c2), "full12": r}
    # expression-null add-on: RB1 TPM in the bottom decile among WT-by-genomics
    rb1_expr = {m: data.expr["RB1"][m] for m in data.clean_mids if m in data.expr["RB1"]}
    if rb1_expr:
        thr = float(np.percentile(list(rb1_expr.values()), 10))
        comp_expr = set(comp) | {m for m in wt if rb1_expr.get(m, 9e9) <= thr}
        wt_expr = {m for m in wt if rb1_expr.get(m, 9e9) > thr}
        s1["add_expression_null_bottom_decile"] = {
            "n_comp": len(comp_expr), "n_wt": len(wt_expr),
            "full12": _full12_beta_p(data, comp_expr, wt_expr, cks, "CKS1B"),
        }
    out["S1_rb1_loss_definition"] = s1

    # S2 - 1q21 (CKS1B) copy-number threshold for the diploid subset
    s2 = {}
    ms_c = [m for m in comp if m in cks]
    ms_w = [m for m in wt if m in cks]
    for thr in (1.1, 1.25, 1.5):
        dc = [m for m in ms_c if data.cn["CKS1B"].get(m, 1.0) < thr]
        dw = [m for m in ms_w if data.cn["CKS1B"].get(m, 1.0) < thr]
        s2[f"diploid_cn_lt_{thr}"] = mw_summary([cks[m] for m in dc], [cks[m] for m in dw])
    out["S2_diploid_threshold"] = s2

    # S3 - confounder ladder (unadjusted -> full 12), surfaced from the battery
    batt = run_battery(data, comp, wt, cks, "CKS1B", mono)
    out["S3_confounder_ladder"] = {
        k: ({"beta": batt[k]["beta"], "p": batt[k]["p_two_sided"]} if isinstance(batt.get(k), dict) and "beta" in batt.get(k, {}) else batt.get(k))
        for k in ("unadjusted_mw", "ols_lineage", "ols_lineage_plus_1q21cn", "ols_lineage_plus_prolif",
                  "ols_lineage_plus_cn_prolif_tp53", "ols_full12_confounders")
    }

    # S4 - lineage exclusion; SCLC is near-universally RB1-null
    s4 = {}
    non_sclc_c = [m for m in ms_c if not data.is_sclc(m)]
    non_sclc_w = [m for m in ms_w if not data.is_sclc(m)]
    s4["drop_SCLC"] = {
        "mw": mw_summary([cks[m] for m in non_sclc_c], [cks[m] for m in non_sclc_w]),
        "full12": _full12_beta_p(data, set(non_sclc_c), set(non_sclc_w), cks, "CKS1B"),
    }
    # leave-one-lineage-out: does any single lineage carry it?
    lohl = {}
    lineages = sorted({data.models[m].get("OncotreeLineage", "Other") for m in ms_c + ms_w})
    for lin in lineages:
        cc = [m for m in ms_c if data.models[m].get("OncotreeLineage") != lin]
        ww = [m for m in ms_w if data.models[m].get("OncotreeLineage") != lin]
        r = _full12_beta_p(data, set(cc), set(ww), cks, "CKS1B")
        if r:
            lohl[f"drop_{lin}"] = {"n_comp": r["n_comp"], "beta": r["beta"], "p": r["p_two_sided"]}
    s4["leave_one_lineage_out"] = lohl
    out["S4_lineage_exclusion"] = s4

    # S5 - the monoallelic specificity control, with its sample size and one-sided test
    ms_m = [m for m in mono if m in cks]
    out["S5_monoallelic_control"] = {
        "n_monoallelic": len(ms_m),
        "mw": mw_summary([cks[m] for m in ms_m], [cks[m] for m in ms_w]),
        "note": "the 'specific to complete loss' claim rests on this comparison; read n_monoallelic",
    }

    # S6 - CKS1B against neighbouring cell-cycle dependencies in RB1-null lines
    s6 = {}
    for tg in ("CKS1B", "SKP2", "E2F3", "CDK2", "AURKB", "CKS2"):
        dep = data.crispr.get(tg)
        if dep:
            r = _full12_beta_p(data, comp, wt, dep, tg)
            if r:
                s6[tg] = {"beta": r["beta"], "p": r["p_two_sided"]}
    out["S6_head_to_head_full12"] = s6

    return out


def _agree(got, pub, keys, rel=0.02, abs_p=True):
    """One comparison row: recomputed vs archived, with a pass flag per numeric key."""
    row = {"recomputed": {}, "archived": {}, "ok": True}
    for k in keys:
        gv, pv = got.get(k), pub.get(k)
        row["recomputed"][k] = gv
        row["archived"][k] = pv
        if gv is None or pv is None:
            continue
        if k.startswith(("p_", "mw_p")) or k in ("mw_p2",):
            ok = (gv < 1e-4 and pv < 1e-4) or abs(gv - pv) <= max(1e-9, 0.1 * abs(pv))
        elif isinstance(pv, int):
            ok = gv == pv
        else:
            ok = abs(gv - pv) <= max(0.01, rel * abs(pv))
        row[k + "_ok"] = ok
        row["ok"] = row["ok"] and ok
    return row


def run(cache_dir=None, out_json=None, quiet=False, log: Callable[[str], None] | None = None) -> dict:
    t0 = time.time()
    if log is None:
        log = (lambda *_a, **_k: None) if quiet else print
    cache_dir = Path(cache_dir) if cache_dir else default_cache_dir()

    log("Fetching pinned public inputs (DepMap 24Q4 CC BY 4.0 + DEMETER2 CC BY 4.0)...")
    paths = fetch_inputs(cache_dir, log)
    log("Loading models, mutations, copy number, expression, CRISPR and DEMETER2...")
    data = Data(paths, log)
    comp, mono, wt = data.classify_rb1()
    log(f"  RB1 complete-loss={len(comp)}, monoallelic={len(mono)}, wild-type={len(wt)}")

    cks = data.crispr["CKS1B"]
    crispr_batt = run_battery(data, comp, wt, cks, "CKS1B", mono)
    rnai_batt = run_battery(data, comp, wt, data.d2.get("CKS1B", {}), "CKS1B", mono) if data.d2.get("CKS1B") else {}

    non_sclc_c = [m for m in comp if m in cks and not data.is_sclc(m)]
    non_sclc_w = [m for m in wt if m in cks and not data.is_sclc(m)]
    non_sclc_full12 = _full12_beta_p(data, set(non_sclc_c), set(non_sclc_w), cks, "CKS1B")

    # faithful-vs-archive agreement
    agreement = {
        "crispr_unadjusted_mw": _agree(crispr_batt["unadjusted_mw"], PUBLISHED["crispr_unadjusted_mw"], ["n_a", "n_b", "delta_med", "mw_p2"]),
        "crispr_full12": _agree(crispr_batt["ols_full12_confounders"], PUBLISHED["crispr_full12"], ["n_comp", "n_wt", "beta", "se", "t", "p_two_sided"]),
        "crispr_diploid_mw": _agree(crispr_batt["strict_diploid_subset"]["mw"], PUBLISHED["crispr_diploid_mw"], ["n_a", "n_b", "delta_med", "mw_p2"]),
        "crispr_monoallelic_mw": _agree(crispr_batt.get("monoallelic_vs_wt", {}).get("mw", {}), PUBLISHED["crispr_monoallelic_mw"], ["n_a", "n_b", "delta_med", "mw_p2"]),
        "crispr_non_sclc_full12": _agree(non_sclc_full12 or {}, PUBLISHED["crispr_non_sclc_full12"], ["n_comp", "n_wt", "beta", "p_two_sided"]),
    }
    if rnai_batt:
        agreement["rnai_full12"] = _agree(rnai_batt["ols_full12_confounders"], PUBLISHED["rnai_full12"], ["n_comp", "n_wt", "beta", "se", "t", "p_two_sided"])
        agreement["rnai_unadjusted_mw"] = _agree(rnai_batt["unadjusted_mw"], PUBLISHED["rnai_unadjusted_mw"], ["n_a", "n_b", "delta_med", "mw_p2"])

    faithful_ok = all(row["ok"] for row in agreement.values())

    sens = sensitivities(data, comp, mono, wt)

    # verdicts
    c12 = crispr_batt["ols_full12_confounders"]
    dipmw = crispr_batt["strict_diploid_subset"]["mw"]
    r12 = rnai_batt.get("ols_full12_confounders") if rnai_batt else None
    monomw = crispr_batt.get("monoallelic_vs_wt", {}).get("mw", {})
    h2h = sens["S6_head_to_head_full12"]
    stronger = sorted(
        [(g, v["beta"]) for g, v in h2h.items() if g != "CKS1B" and v["beta"] < h2h.get("CKS1B", {}).get("beta", 0)],
        key=lambda kv: kv[1],
    )
    verdict = {
        "faithful_reproduces": faithful_ok,
        "claim_holds_survives_12conf": bool(c12 and c12["beta"] < -0.30 and c12["p_two_sided"] < 1e-10),
        "claim_holds_1q21_diploid": bool(dipmw and dipmw.get("delta_med", 0) < -0.30 and dipmw.get("mw_p2", 1) < 1e-6),
        "claim_holds_demeter2_rnai": bool(r12 and r12["beta"] < -0.15 and r12["p_two_sided"] < 1e-4),
        "claim_holds_after_sclc_removal": bool(non_sclc_full12 and non_sclc_full12["beta"] < -0.15 and non_sclc_full12["p_two_sided"] < 1e-4),
        "monoallelic_null_rests_on_n": monomw.get("n_a"),
        "monoallelic_one_sided_p": monomw.get("mw_p1_less"),
        "cks1b_is_top_rb1null_dependency": len(stronger) == 0,
        "stronger_rb1null_dependencies_than_cks1b": stronger,
        "elapsed_sec": round(time.time() - t0, 1),
    }

    report = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "preprint_url": PREPRINT_URL,
        "software_version": __version__,
        "claim": "Complete RB1 loss is associated with stronger CKS1B dependency. Six monoallelic lines cannot establish specificity.",
        "inputs": {
            "depmap_24q4": {"doi": DEPMAP_DOI, "licence": DEPMAP_LICENCE, "files": {n: {"figshare": fid, "sha256": sha} for n, (fid, sha, _l, _mb) in DEPMAP_FILES.items()}},
            "demeter2": {"doi": DEMETER2_DOI, "licence": DEMETER2_LICENCE, "figshare": DEMETER2_FILE[1], "sha256": DEMETER2_FILE[2]},
        },
        "rb1_sets": {"complete_loss": len(comp), "monoallelic": len(mono), "wild_type": len(wt)},
        "faithful": {
            "crispr_full12": c12,
            "crispr_unadjusted_mw": crispr_batt["unadjusted_mw"],
            "crispr_diploid_mw": dipmw,
            "crispr_monoallelic_mw": monomw,
            "crispr_non_sclc_full12": non_sclc_full12,
            "rnai_full12": r12,
            "rnai_unadjusted_mw": rnai_batt.get("unadjusted_mw") if rnai_batt else None,
        },
        "agreement_with_archive": agreement,
        "sensitivities": sens,
        "verdict": verdict,
    }
    if out_json:
        Path(out_json).write_text(json.dumps(report, indent=2, allow_nan=False))
        log(f"wrote {out_json}")
    return report


def print_verdict(rep: dict) -> None:
    """Say in a few lines where the claim held and where it did not."""
    v = rep["verdict"]
    print("\n=== RB1 -> CKS1B reproduction verdict ===")
    print(f"  recompute matches the archived values : {v['faithful_reproduces']}")
    print(f"  survives 12 confounders (CRISPR)      : {v['claim_holds_survives_12conf']}")
    print(f"  holds in the 1q21-diploid subset      : {v['claim_holds_1q21_diploid']}")
    print(f"  holds in DEMETER2 RNAi                : {v['claim_holds_demeter2_rnai']}")
    print(f"  holds after SCLC removal              : {v['claim_holds_after_sclc_removal']}")
    print(f"  lines with one RB1 copy lost          : {v['monoallelic_null_rests_on_n']} (one-sided p={v['monoallelic_one_sided_p']})")
    print(f"  CKS1B is the top RB1-null dependency  : {v['cks1b_is_top_rb1null_dependency']}")
    if v["stronger_rb1null_dependencies_than_cks1b"]:
        print("  stronger dependencies:", ", ".join(f"{g} ({b:+.3f})" for g, b in v["stronger_rb1null_dependencies_than_cks1b"]))
