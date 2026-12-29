# cybergenic

[![CI](https://github.com/founden-bot/cybergenic/actions/workflows/ci.yml/badge.svg)](https://github.com/founden-bot/cybergenic/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/cybergenic.svg)](https://pypi.org/project/cybergenic/)

A small Python package that does two things:

- **Checks cancer cell lines** against 98 confirmed errors in the DepMap 26Q3 and Cellosaurus 57 records, such as a
  tumour filed under the wrong type. It works offline.
- **Reruns two analyses** of the [Cybergenic 2026 preprint](https://doi.org/10.5281/zenodo.25427527), so you can see
  where each claim holds and where it breaks.

```bash
python -m pip install cybergenic
```

It needs Python 3.11 or later and has no dependencies. The reproductions need three more packages, which
`cybergenic[reproduce]` installs.

## Check cell lines

```bash
cybergenic audit-labels OE-19 A549
cybergenic audit-labels --csv Model.csv
cybergenic audit-labels --all --format csv
```

Lines can be given by name, DepMap ModelID or Cellosaurus accession. Every error comes with the value on record, the
corrected value and the evidence for it. In Python:

```python
from cybergenic import audit_labels

report = audit_labels(["OE-19", "A549"])
for record in report["records"]:
    for error in record["corrections"]:
        print(record["line"], error["owner"], error["field"], error["recorded"], "->", error["corrected"])
```

The list is also [on Zenodo](https://doi.org/10.5281/zenodo.25490042) and
[on our site](https://cybergenic.im/cell-lines/corrections). A line that is not on it has no error we have confirmed,
which is not proof that its record is right.

## Rerun the analyses

```bash
python -m pip install "cybergenic[reproduce]"
cybergenic reproduce rb1-cks1b --json rb1-v2.json
cybergenic reproduce pseudoreplication --release 26.09 --tiers tiers.csv --json ot-26.09.json
```

| Claim | What it tests | Inputs | Method |
|---|---|---|---|
| `rb1-cks1b` | Cell lines that lost RB1 completely depend more on CKS1B | Public: DepMap 24Q4 and DEMETER2, about 2.8 GB | [REPRODUCING-RB1-CKS1B.md](REPRODUCING-RB1-CKS1B.md) |
| `pseudoreplication` | One trial counted as many gene outcomes | Public: Open Targets, about 110 MB per release. Also our gene tier table, which reviewers can ask for at hello@cybergenic.im | [REPRODUCING.md](REPRODUCING.md) |

Every input is pinned by SHA-256 and a file with other bytes stops the run. Neither analysis calls a Cybergenic service.

## Check the published files

```bash
cybergenic check-preprint
cybergenic check-preprint ot-26.09.json
```

Without a file, this downloads the archived PDF and reports, checks their SHA-256, and recomputes every odds ratio and
p-value from the counts printed beside it. With one, it checks a report you made yourself against the published tables.

## Cite

`cybergenic cite` prints BibTeX for the preprint, the record corrections and this software.

## Preclinical Panel Audit (Commercial / AWS Marketplace)

For full planned-panel audits across cancer cell lines, organoids, and patient-derived models (identity faults, duplicate donors, modality-specific target and pathway readiness, and transient in-memory confidential HTML reports), teams can either:

- Subscribe directly via [AWS Marketplace (Cybergenic Preclinical Panel Audit)](https://aws.amazon.com/marketplace/pp/prodview-dzohi7nnoh3la) using existing AWS billing, or
- Request a non-confidential evaluation scope at [cybergenic.im/licensing](https://cybergenic.im/licensing).

## Versions 1.x

Version 2 leaves out the gene, drug and model audits of earlier versions. Those are now
[licensed](https://cybergenic.im/licensing).

## Licence

The code is under Apache-2.0. The list of record errors is under CC BY 4.0. Questions and corrections:
hello@cybergenic.im.

## Pre-Registered Decision-Change Proof (Thin Method-Level Summary)

Evaluated read-only against held-back, independent public ground truth Cybergenic never used to build its model-selection signal (pre-registered and cryptographically hashed before execution; full method summary at https://cybergenic.im/model-match/decision-change-proof):

- **Genomic suitability (Domcke et al., Nature Communications 2013, doi:10.1038/ncomms3126):** Across 47 ovarian lines for high-grade serous ovarian cancer (HGSOC), engine resemblance tracks independent copy-number/mutational suitability with Spearman rho ~+0.6 (95% bootstrap CI excludes zero) and separates suitable from unsuitable lines with AUC ~0.9, moving the top pick from near the bottom of citation usage to near the top.
- **Mislabeled model separation (Cellosaurus / ICLAC STR & SNP identity):** Flags every verified tumour-type mismatch and separates mislabeled lines from clean matched controls with AUC ~0.86 (p < 0.01).
- **Screening panel lift & 7-cancer-type generalization:** Engine-selected 5-line ovarian panels cover substantially more independently suitable lines than citation-selected panels, and top-recommended models are genomically concordant in **5 of 7 tumour types** tested.
- **Honest boundaries:** Across full within-type rankings, copy-number correlation is strong in ovarian and breast cancer and weak or null in pancreatic and gastric cancer; the signal measures tumour-type fidelity and does not replace STR contamination testing. Full per-line diligence dossiers with pre-registration hashes and bootstrap intervals are available under evaluation terms. Live self-serve SaaS: https://aws.amazon.com/marketplace/pp/prodview-dzohi7nnoh3la ($99/mo or $990/yr) and $0 confidential blinded evaluation: https://cybergenic.im/licensing.
