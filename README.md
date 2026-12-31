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

## Preclinical Panel Audit and Multi-Tumour Decision-Change Proof

Alongside open reference datasets, Cybergenic offers **Preclinical Panel Audit** for oncology R&D teams auditing cell-line, organoid, and PDX panels before wet-lab execution.

**Pre-registered, non-circular multi-center validation (public method summary; zero engine internals disclosed):**
- **Multi-institutional matched-panel-size clinical lift (16 unseen cohorts, 8 US & European institutions, N = 8,527 deduplicated patients):** 12 of 23 pre-registered primary endpoints beat single-omic selection at identical panel size after BH FDR (`q < 0.05`) across 5 independent institutional platforms, eliminating single-institution bias: Broad Institute CLL OS (`+5.1` mo, HR `2.16`, `q = 4.19e-5`; IGHV-adjusted HR `1.72`) and FFS (HR `1.65`, `q = 1.91e-4`); UNC/AURORA US metastatic breast HER2 IHC vs DNA (`83.9%`, `26/31` missed by DNA alone, `q = 3.84e-4`); DKFZ Germany prostate BCR (mutation-only HR `2.46`, `q = 1.35e-3`; RNA-silencing rescue when CNA is absent HR `4.93`, `p = 2.63e-4`, `-45.2%` relative early failure); Duke University DLBCL OS (`+19.2` mo, HR `1.38`, `q = 0.0256`; pure CNA-only HR `2.07`, `p = 1.60e-4`); GIST RFS (`+32.7` mo, HR `3.16`, `q = 3.58e-18`) and OS (HR `3.58`); prostate OS (`+8.5` mo, HR `1.76`, `q = 5.91e-17`); NSCLC immunotherapy PFS (`+1.7` mo; `+4.3` mo in PD-L1 >= 1%, HR `2.05`); uterine carcinosarcoma HER2 IHC (`76.7%` missed by DNA alone); and biliary 1L PFS / Stage IV OS (`+4.5` mo). All 11 non-significant null/assay boundaries (including biliary IDH1/FGFR2, mutation-only non-NSCLC IO, unselected NSCLC PD-1, anti-CTLA-4 melanoma, zero-CNA, compressed array-CGH, and pre-only BRAF melanoma) are transparently recorded.
- **Commercially unencumbered NCI PDC clinical phosphoproteomics gating (358 unseen cases, 83 target sites, zero PhosphoSitePlus):** Exact-site recall jumped from `0.0%` to `90.9%` (`10/11` sites; `496/506 = 98.0%` aliquots, `p = 4.77e-7`), tabular-ingest false-exact bypasses dropped `100%` (`200` to `0` aliquots, `p = 7.63e-5`), site resolution matched locked ProtMapper `0.0.29` on `83/83` sites without non-commercial PhosphoSitePlus (`p = 1.000`), `5/5` Ascore/PTM-probability gates passed, and global IMAC MS phosphotyrosine dropout abstained `100%` on paired EGF replicates (`p = 1.86e-9`; `82.4%` clinical PDAC, `p = 2.35e-38`). Bare unversioned labels and 1 rare RefSeq isoform gap stay withheld (`0` false exacts).
- **ADC payload & drug-efflux selection (held-out PRISM 19Q4 CC BY 4.0, non-circular):** `ABCB1`-elevated flags microtubule-payload non-response (`+0.151` delta-AUC, 95% CI `[0.112, 0.188]`, ROC `0.644`, `2x` precision at 10% FPR) and `SLFN11`-silenced flags TOP1i-payload non-response (`+0.051` delta-AUC, 95% CI `[0.021, 0.075]`, ROC `0.602`), cross-class specific (both null on platinum and antimetabolite; 2D oncogene-addiction targeted small molecules tie mutation-matching at ROC `0.52`).
- **Out-of-cohort non-2D PDX & 3D organoid proteomics QC:** Replicated murine host-ghost filtering with human ADC ectodomain protection, 3D Matrigel carryover detection, whole-lysate vs surfaceome decoupling guards, and 3D organoid culture-medium phosphoproteome distortion guards.
- **Ovarian / HGSOC (Domcke et al., Nature Communications 2013), colorectal (Mouradov 2014 + MSI), breast, NSCLC (+0.39), and Cellosaurus/ICLAC STR:** Tracks ovarian genomic suitability (Spearman rho ~`+0.6`, AUC ~`0.9`), stays even-handed across colorectal MSI/MSS lines (AUC `0.54` to `0.56` vs DNA proxy `0.833`), correlates positively in breast and histology-clean NSCLC (`+0.39`), and flags every verified tumour-type mismatch on STR records (AUC ~`0.86`, `p < 0.01`; stock authentication still requires STR testing).

**Inspect and procure:**
- Multi-center public method summary and honest boundaries: https://cybergenic.im/model-match/decision-change-proof
- Confidential Panel Audit tool & `$0` blinded evaluation: https://cybergenic.im/model-match/panel-audit#eval=1
- Pro (`$29/mo`) & Team (`$99/mo`) plans: https://cybergenic.im/pricing
- Direct procurement on AWS Marketplace (`$99/mo` or `$990/yr`): https://aws.amazon.com/marketplace/pp/prodview-dzohi7nnoh3la

## Versions 1.x

Version 2 leaves out the gene, drug and model audits of earlier versions. Those are now
[licensed](https://cybergenic.im/licensing).

## Licence

The code is under Apache-2.0. The list of record errors is under CC BY 4.0. Questions and corrections:
hello@cybergenic.im.

<!-- CYBERGENIC_PROOF_UPDATE_START -->
### Latest Out-of-Sample Validation Summary (31 December 2026)

- **Zero-PhosphoSitePlus Pan-Kinase Phosphosite Resolution:** Derived strictly from open-license reference proteomes (UniProtKB, NCBI RefSeq, Ensembl GRCh38) across 30 oncology drug-target genes and 34 regulatory sites with zero PhosphoSitePlus commercial licensing restrictions. Across 6 unseen multi-cancer NCI PDC RefSeq+Ensembl clinical cohorts (979 tumor cases), achieves **64/64 (100.0%) exact site recall and 6,329/6,329 (100.0%) clinical aliquots** with 0 false exacts and 52/52 dual-site regional withholding, beating locked ProtMapper 0.0.29 (54/64, 5,490 aliquots; McNemar p=1.95e-3, BH q=2.86e-3; +839 aliquots) and still beating ProtMapper excluding all EGFR rows (58/58 vs 52/58, p=0.031, BH q=0.035; +677 non-EGFR aliquots across SRC, MET, FGFR1, FGFR2).
- **Unseen 3D Tri-Omic CRC Organoid (PDO) Validation:** Across an external 3D tri-omic human colorectal cancer PDO biobank (n=18 lines, 5,016 curves, 83 drugs), passes **9/10 primary endpoints at BH FDR q<0.05** (EGFR/ERBB 4-drug pool AUC p=0.0039, BH q=0.0049; Nutlin-3a TP53 MUT+CNA AUC p=0.0020, BH q=0.0029, log(IC50) p_perm=0.00098, catching mutation-negative TP53-deleted organoids where MUT-only fails; 18/18 clean microarray RNA abstention with live DNA MUT+CNA gating; MAPK 2-drug pool honestly bounded null p=0.119).
- **Multi-Center Clinical & Preclinical Generalization:** Validated across **N=8,527 patients from 8 US/EU clinical centers** and **1,814 proteomics cases**, plus preclinical drug-screen lift (17.4x Canadian breast separation, -146.4% in-vivo NSCLC PDX tumor-volume shift, thoracic PDX focal CNA-only HR 2.19).
- **Proof Brief DOI:** [10.5281/zenodo.25820847](https://zenodo.org/record/25820847) | **Interactive Panel Audit:** https://cybergenic.im/model-match/panel-audit | **Decision-Change Proof:** https://cybergenic.im/model-match/decision-change-proof
<!-- CYBERGENIC_PROOF_UPDATE_END -->
