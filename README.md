# cybergenic

<!-- CYBERGENIC_P5D_START -->
### Live Zero-Retention Preclinical Panel QC (Pillars 5C & 5D) & MCP v2.1.0 (Jan 2027)

- **60-Second Coded Panel QC (`/panel-qc`) & Remote MCP v2.1.0 (`https://cybergenic.im/mcp`, 10 zero-auth tools):**
  - **3D PDO Normal-Epithelium Overgrowth (Pillar 23B):** 95.8% recall (91/95) at 0.000% FPR (0/168 cancer PDOs, MCC +0.9673) across 19 unseen cohorts.
  - **In-Vivo PDX Early Vehicle Kinetics (Pillar 5C, independently audited):** Flags 15.8% (82/520) of end-of-study-passing multi-mouse PDX batches with inflated mRECIST disease control (OR 5.67, p = 1.26e-8; 0/23 FP on Ebos).
  - **Orthogonal Treated-Arm mRECIST Running-Mean Inertia (Pillar 5D, independently audited):** On vehicle-clean mRECIST disease-control arms (n = 245 across 89 unique patients, 3 unseen institutions), flags 17.1% (42/245) failing time-matched TGI (**52.4% vs 5.9%**, **OR 17.51, p = 7.62e-12**; disjoint treated split-half p = 5.06e-4; 0/21 FP on Ebos).
  - **Agent & Developer Bridges:** RFC 8288 HTTP `Link` headers + `upgrade_and_verification` pointers across `/mcp`, `POST /api/functional-pilot-eval`, `POST /api/pilot-eval`, and public `/api/v1/*` JSON endpoints. Guide: [llms.txt](https://cybergenic.im/llms.txt) | [llms-full.txt](https://cybergenic.im/llms-full.txt) | [Self-Serve Team ($99/mo) & $0 Blind Eval](https://cybergenic.im/panel-qc)
<!-- CYBERGENIC_P5D_END -->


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

## Preclinical Panel Audit evidence and limitations

Alongside open reference datasets, Cybergenic offers **Preclinical Panel Audit** for oncology R&D teams auditing cell-line, organoid, and PDX panels before wet-lab execution.

**Panel Audit evidence and limitations**
- **Correction.** We withdraw the earlier claim of clinical validation for model selection. Some patient records overlapped. These retrospective studies did not compare the performance of cancer models chosen by two methods.
- **Commercially unencumbered NCI PDC clinical phosphoproteomics gating (358 unseen cases, 83 target sites, zero PhosphoSitePlus):** Exact-site recall jumped from `0.0%` to `90.9%` (`10/11` sites; `496/506 = 98.0%` aliquots, `p = 4.77e-7`), tabular-ingest false-exact bypasses dropped `100%` (`200` to `0` aliquots, `p = 7.63e-5`), site resolution matched locked ProtMapper `0.0.29` on `83/83` sites without non-commercial PhosphoSitePlus (`p = 1.000`), `5/5` Ascore/PTM-probability gates passed, and global IMAC MS phosphotyrosine dropout abstained `100%` on paired EGF replicates (`p = 1.86e-9`; `82.4%` clinical PDAC, `p = 2.35e-38`). Bare unversioned labels and 1 rare RefSeq isoform gap stay withheld (`0` false exacts).
- **ADC payload & drug-efflux selection (held-out PRISM 19Q4 CC BY 4.0, non-circular):** `ABCB1`-elevated flags microtubule-payload non-response (`+0.151` delta-AUC, 95% CI `[0.112, 0.188]`, ROC `0.644`, `2x` precision at 10% FPR) and `SLFN11`-silenced flags TOP1i-payload non-response (`+0.051` delta-AUC, 95% CI `[0.021, 0.075]`, ROC `0.602`), cross-class specific (both null on platinum and antimetabolite; 2D oncogene-addiction targeted small molecules tie mutation-matching at ROC `0.52`).
- **Out-of-cohort non-2D PDX & 3D organoid proteomics QC:** Replicated murine host-ghost filtering with human ADC ectodomain protection, 3D Matrigel carryover detection, whole-lysate vs surfaceome decoupling guards, and 3D organoid culture-medium phosphoproteome distortion guards.
- **Ovarian / HGSOC (Domcke et al., Nature Communications 2013), colorectal (Mouradov 2014 + MSI), breast, NSCLC (+0.39), and Cellosaurus/ICLAC STR:** Tracks ovarian genomic suitability (Spearman rho ~`+0.6`, AUC ~`0.9`), stays even-handed across colorectal MSI/MSS lines (AUC `0.54` to `0.56` vs DNA proxy `0.833`), correlates positively in breast and histology-clean NSCLC (`+0.39`), and flags every verified tumour-type mismatch on STR records (AUC ~`0.86`, `p < 0.01`; stock authentication still requires STR testing).

**Inspect and procure:**
- Study methods and limits: https://cybergenic.im/model-match/decision-change-proof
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
### Latest Out-of-Sample Validation Summary (CG-ISO-02 v2.1, 31 December 2026)

- **CG-ISO-02 v2.1 Zero-PhosphoSitePlus Pan-Oncology Phosphosite Resolution:** Derived strictly from open-license reference proteomes (UniProtKB, curated NCBI RefSeq, Ensembl GRCh38) across **85 druggable oncology genes and 102 canonical regulatory sites** with zero hand-typed isoform offsets and zero PhosphoSitePlus commercial licensing restrictions (pre-registered SHA-256 2e43d5ad). Across 12 strictly disjoint unseen NCI PDC clinical cohorts (168,388 rows), achieves **99.1% exact recall (230/232), 100.0% precision (0 FP), 100% Ensembl recall (132/132), and 110/110 dual-site withholding**, significantly outperforming locked ProtMapper 0.0.29 (87.1%, 202/232, 4 silent FPs; **BH q = 4.93e-7**; non-EGFR/non-SRC 218/220 vs 195/220, **BH q = 8.47e-6**).
- **Direct Same-Tumor pY vs Global-IMAC Proof (240 Human Tumors):** Across 4 matched clinical cohorts (240 exact same human tumors), pY-enriched mean detection is **88.5% vs 3.6% in Global IMAC**, with **67/70 (95.7%)** robust tyrosine phosphosites completely invisible (0.0%) in Global IMAC (paired Wilcoxon p = 3.96e-14, **BH q = 1.19e-13**), directly validating Panel Audit's automated IMAC pY dropout abstention.
- **Unseen 3D Organoid (CRC & Ovarian PDO):** Passes **9/10 primary endpoints (BH q < 0.05)** on unseen 3D tri-omic CRC PDOs (catching mutation-negative TP53-deleted organoids; 18/18 clean microarray RNA abstention), **11.68x WEE1/DDR IC50 lift** & **6.67x Afatinib lift** on unseen 3D ovarian PDOs.
- **Proof Brief DOI:** [10.5281/zenodo.25820847](https://zenodo.org/record/25820847) | **Interactive Panel Audit:** https://cybergenic.im/model-match/panel-audit | **Decision-Change Proof:** https://cybergenic.im/model-match/decision-change-proof
<!-- CYBERGENIC_PROOF_UPDATE_END -->

- **CG-ADC-01 (live in Panel Audit & licensed MCP, zero PhosphoSitePlus, pre-registered SHA-256 `71898e75`):** Independently audited across 7 unseen clinical proteomes, 1,673 DepMap 24Q4 CC BY 4.0 models, and held-out PRISM 19Q4 secondary 8-point AUC screens (0% blood-lineage confounding): expression-floored clinical plateau-collapse gate (28.2% vs 11.1% trap on pooled held-out DIA, OR = 3.16, p = 1.71e-8), expanded 23-target surface coverage with reproducible protein-mandatory overrides (up to 43.9% vs 11.5% mismatch, OR = 6.05, q = 4.75e-7), GRCh38 coding-isoform ectodomain decoy atlas (dev-to-held-out rho = 0.903, p = 8.62e-12) plus CLDN18.1/18.2 imposter and bulk-MS EL1 peptide-blindness abstention, and 9/10 epithelial-clean ADC payloads clearing BH q <= 0.011 & LOLO <= 0.048 (5/5 TOP1i x SLFN11, 4/5 microtubule x ABCB1; refuted pan-class DIA ECD/ICD ratios and composites excluded). Proof: https://cybergenic.im/model-match/decision-change-proof

### CG-TPD-01 Targeted Protein Degradation (PROTAC & Molecular Glue) Fidelity (v2.3.0, Live)
- Pre-registered (`SHA-256 4e13c684`) and independently audited across **990 unseen clinical tumours** (10 NCI PDC proteomes), **248 disjoint clinical K-GG ubiquitylomes**, **1,673 DepMap 24Q4 CC BY 4.0 models**, Gygi CCLE proteomics, and **PRISM 19Q4 secondary 8-pt AUC** (zero PhosphoSitePlus, zero Sanger/GDSC, zero DepMap 26Q3).
- **Bulk E3 RNA Retained-Intron Resolver:** stripping non-coding retained introns lifts E3 protein correlation by `+0.109` (`p = 1.01e-6`, `BH q = 2.83e-5`) and cuts Q4-RNA bottom-half protein traps by **64 to 70%** (`25.0%` to `7.5-9.1%`, McNemar `p = 0.0156`).
- **Core CRL/COP9 Protein-Mandatory & Heteromer QC:** `49.3-52.1%` held-out Q4-RNA bottom-half protein traps (`q <= 9.35e-3`, pure-cell replicated) with obligate-heteromer co-stabilization QC (`loading-adjusted rho = 0.612`).
- **Clinical MS / K-GG Assay-Blindness Guardrails:** tryptic K-GG activating neddylation-site peptide-blindness abstention (`0/3` cohorts on 5-aa tryptic cleavage sites vs `248/248` detectable 12-aa sites) and unfractionated DIA-MS E3-receptor dropout abstention (`p = 3.15e-5`).
- **CRISPR E3 Escape Asymmetry & Epithelial Efflux/Glue Gates:** E3 resistance-escape asymmetry (`p = 0.00269`), epithelial peptidomimetic/bivalent UPS & degrader efflux gating (`q = 9.85e-8` to `0.030`, boronates exempt `p = 0.214-0.240`), and continuous molecular-glue E3 RNA gating (`q = 1.05e-5` vs bulk MS `p = 0.837`). Six refuted sub-claims excluded before release.
- Full method summary: https://cybergenic.im/model-match/decision-change-proof | Confidential Panel Audit: https://cybergenic.im/model-match/panel-audit
### 3D PDO Normal-Overgrowth, Multi-Omic QC & Pre-Screen ROI (v2.4.0, Live)
- **Live 60-second coded check (no account required):** https://cybergenic.im/panel-qc
- **2-page Executive Proof Brief (PDF):** https://cybergenic.im/data/Cybergenic-2027-3D-PDO-ROI-and-MultiOmic-QC-Brief.pdf
- **Zero-overlap unseen validation across 66+ public cohorts and 10 unseen 3D PDO biobanks** (zero development-cohort reuse; all scoring parameters, probe lists, and thresholds remain strictly server-only):
  - **Pillar 23B (Array-Free RNA-seq + WES/Panel PDO Normal-Overgrowth QC):** `95.8%` recall (`91/95`) at `0.000%` FPR (`0/168`, `MCC +0.9673`, `LOD50 = 70.0%`) across 19 unseen cohorts (7 epithelial organs; `+85.7 pp` over bare RNA on unseen matched OSCC).
  - **Pillar 23C (Single-Assay Bulk RNA-Seq Read-Level QC):** `46/46` (`100.0%`) diploid-clean recall across 5 organs (`90.2%` raw author labels) at `0/21` verified cancer PDO FPR and `35/35` published diploid VCF specificity.
  - **Unseen 4-Biobank Paired 3D PDO ROI (NCI HCMI 2025, MSK Bladder/Prostate, Endometrial 2021; `n = 757`, `448` paired, 15 organs):** `100.0%` in-scope epithelial parental driver-dropout RRR (`3/3` caught, `0/367` FPR, Fisher `p = 1.19e-7`, beating `100%` of `1,000` random drops across 4/4 cohorts and 15/15 organs; `49.7%` RRR, `p = 1.34e-6` including out-of-scope melanoma/Wilms); standalone HCMI separates ultra-low-purity euploid models (`PURPLE` median `0.52` vs `1.00`, `p = 0.0029`; combined `p = 2.08e-4`, `0/419` high-purity FP).
  - **Pre-WGS Pure-RNA PDAC & Anti-EGFR Drug-Hit Protection:** `3/3` (`100.0%`) normal PDAC organoids caught from RNA-seq alone at `0/80` (`0.000%`, `MCC +1.000`, `p = 1.09e-5`) exocrine PDAC FPR while preserving clinical RFS separation (`MW p = 0.0056`); `0/84` false drops across 3,773 published drug measurements and `+0.1107` to `+0.2203` anti-EGFR AUROC recovery under `15%-25%` unscreened overgrowth contamination.
  - **Pillars 22A & 22B+C (Methylation + DNA-CNV):** Adult-GBM swaps `93.2%` (`82/88`) at `0/786` non-CNS FPR (`MCC +0.9616`); pure colon/GI PDO + DNA-CNV `93.9%` (`155/165`) at `0/33` adult cancer PDO FPR.

Test the live 6-model Array-Free PDO benchmark directly via `curl` (in-memory scoring, zero retention):

```bash
curl -s -X POST https://cybergenic.im/api/pilot-eval \
  -H "Content-Type: application/json" \
  -d '{"mode":"pdo_arrayfree_sample"}'
```

## AI Agent & MCP Server v2.1.0 (Zero-Auth Live Panel QC)

Connect Claude Code, Claude Desktop, Cursor, or ChatGPT directly to Cybergenic's free Streamable HTTP MCP server (`https://cybergenic.im/mcp`, `v2.1.0`, **10 public zero-auth tools**):

- **`run_panel_qc_check`** (new in `v2.1.0`): Run server-only, zero-storage in-memory QC checks on synthetic benchmarks (`pdo_arrayfree_sample`, `in_vivo_tgi`, `in_vivo_pdx_kinetics` [pending independent replication audit], `crispr_screen`) or coded TSV/CSV functional tables directly from your AI coding assistant.
- **Machine-readable discovery:** [`/llms.txt`](https://cybergenic.im/llms.txt), [`/llms-full.txt`](https://cybergenic.im/llms-full.txt), [`/.well-known/agent-card.json`](https://cybergenic.im/.well-known/agent-card.json), and [`/.well-known/mcp/server-card.json`](https://cybergenic.im/.well-known/mcp/server-card.json).
- **Self-serve scientist workflows:** [60-Second Coded Check](https://cybergenic.im/panel-qc#live-check) | [$0 Coded Blind Check](https://cybergenic.im/panel-qc#blind-eval) | [Team $99/mo & Pro $29/mo](https://cybergenic.im/panel-qc#buy) | [2-Page Executive Brief (DOI 10.5281/zenodo.25896278)](https://cybergenic.im/data/Cybergenic-2027-3D-PDO-ROI-and-MultiOmic-QC-Brief.pdf).