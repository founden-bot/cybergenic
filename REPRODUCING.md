# Trial annotations and pseudoreplication

[Corrected preprint v2, section 3.1](https://cybergenic-open-cancer-genomics.s3.us-east-1.amazonaws.com/preprints/v2/Cybergenic-2026-Technical-Preprint-v2.pdf) · [RB1 analysis](REPRODUCING-RB1-CKS1B.md)

The original v24 paper reported odds ratios of 5.39 by gene and 0.47 by identical
drug set for dependent targets. Those exact estimates did not reproduce. The bulk
26.09 values are 5.25 and 0.75. The endpoint is a **Negative stop annotation**
on an unapproved target. Interpreting it as drug efficacy failure was an error.

## Run it

```bash
python -m pip install "cybergenic[reproduce]"
cybergenic reproduce pseudoreplication --release 26.09 --tiers tiers.csv --cache-dir ./inputs --json ot-26.09.json
cybergenic reproduce pseudoreplication --release 26.12 --tiers tiers.csv --cache-dir ./inputs --json ot-26.12.json
cybergenic check-preprint ot-26.09.json ot-26.12.json
```

| Input | Source | Licence | Used for |
|---|---|---|---|
| `clinical_target`, `clinical_report`, `disease`, `target` | [Open Targets Platform bulk release](https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/) 26.09 (or 26.12) | CC0 1.0 | drug-target links, trials, stages, stop reasons, the cancer ontology, gene symbols |
| Gene tier table (`--tiers`) | Not a public download. Reviewers can ask for it at hello@cybergenic.im | Cybergenic. Copies published before 24 December 2026 stay under CC BY 4.0 | `translational_tier` and `depmap_p05` only |

Every file is pinned by SHA-256, the tier table included. It also carries the Open Targets values the original run produced.
They are read only to compare the recomputation with the original, gene by gene,
never as inputs.

**What this does not reproduce:** the translational tiers themselves and the
DepMap 5th-percentile dependency scores are taken from the archived table. They
come from the 3-Axis Atlas (DepMap 24Q4 CRISPR, 2D versus 3D and in vivo CRISPR
screens, hyperoxia screens and CPTAC proteomics), which is a separate analysis.
This reproduction tests what the preprint concludes from those tiers.

## Method

The same definitions as the original script
(`run_p10_m2_h1_clinical_trial_attrition.py`), applied to the bulk release
instead of the live API:

- **Targets:** every target with clinical evidence on a disease under
  `MONDO_0004992` (cancer) that has at least one oncology trial and is in the
  tier table.
- **Oncology trial:** a clinical report whose disease name contains one of the
  original keywords (cancer, carcinoma, leukemia, and so on).
- **Outcome:** the target has no approval in oncology and at least one Phase II
  to III trial whose stop reason Open Targets classifies as `Negative`.
- **Test:** two-sided Fisher exact test, T3 versus T1+T2, in all targets,
  DepMap-dependent targets (5th-percentile gene effect at or below -0.4) and
  strongly dependent targets (at or below -0.7). Fisher's test is implemented
  in the standard library and matches `scipy.stats.fisher_exact` to 1e-15. The
  95% intervals are Woolf intervals.
- **Collapse:** targets with an identical set of oncology drugs become one
  mechanism (modal tier, median dependency), as in the original.

## Recomputed tables

Eligible counts include all tiers passing the indicated filter. T1B and T4 are then
excluded. Compared (`n` and `n_compared` since 1.3.0) is the sum of the four cells,
ordered T3 with and without the outcome, then pooled T1/T2 with and without it.
Earlier versions used `n` for `n_eligible`. The denominator correction itself changes no odds ratio.
Nominal tests ignore residual shared trials. Drug sets are a grouping rule, not proven independent mechanisms.

| Release | Unit | Filter | Eligible | T1B | T4 | Compared | Cells | OR | 95% CI | p |
|---|---|---|---:|---:|---:|---:|---|---:|---|---:|
| 26.09 | gene | all | 1050 | 66 | 326 | 658 | 46, 143, 49, 420 | 2.757 | 1.77 to 4.3 | 1.31e-05 |
| 26.09 | gene | dependent | 298 | 5 | 18 | 275 | 31, 47, 22, 175 | 5.247 | 2.78 to 9.89 | 3.03e-07 |
| 26.09 | gene | strong | 232 | 1 | 5 | 226 | 24, 33, 15, 154 | 7.467 | 3.54 to 15.75 | 9.34e-08 |
| 26.09 | collapsed | all | 576 | 41 | 185 | 350 | 9, 69, 32, 240 | 0.978 | 0.45 to 2.15 | 1 |
| 26.09 | collapsed | dependent | 111 | 3 | 8 | 100 | 3, 23, 11, 63 | 0.747 | 0.19 to 2.92 | 1 |
| 26.09 | collapsed | strong | 72 | 0 | 3 | 69 | 3, 11, 5, 50 | 2.727 | 0.57 to 13.15 | 0.345 |
| 26.12 | gene | all | 1138 | 77 | 296 | 765 | 23, 200, 41, 501 | 1.405 | 0.82 to 2.4 | 0.25 |
| 26.12 | gene | dependent | 356 | 6 | 23 | 327 | 6, 93, 18, 210 | 0.753 | 0.29 to 1.96 | 0.65 |
| 26.12 | gene | strong | 274 | 1 | 12 | 261 | 5, 63, 12, 181 | 1.197 | 0.41 to 3.53 | 0.777 |
| 26.12 | collapsed | all | 713 | 52 | 195 | 466 | 12, 110, 37, 307 | 0.905 | 0.46 to 1.8 | 0.865 |
| 26.12 | collapsed | dependent | 166 | 3 | 14 | 149 | 3, 45, 16, 85 | 0.354 | 0.1 to 1.28 | 0.12 |
| 26.12 | collapsed | strong | 109 | 0 | 7 | 102 | 3, 23, 10, 66 | 0.861 | 0.22 to 3.4 | 1 |

## What changed in NCT04899349

Both pinned `clinical_report` records list Phase 2 and `Negative`. In 26.09 the disease
is breast cancer (MONDO_0007254), with fulvestrant, metformin, dapagliflozin and alpelisib.
In 26.12 it is hyperglycemia (HP_0003074), with dapagliflozin only. The `clinical_target`
join yields 51 metformin rows in 26.09 and none in 26.12. This describes release annotations.
The [registry](https://clinicaltrials.gov/study/NCT04899349) cites slow recruitment and
emerging metformin prophylaxis evidence. A category label cannot adjudicate efficacy.

**Post hoc within-release test (S7).** Keep the same 275 compared genes, disease, category
and other trials. Mask only links between metformin and this report. 27 T3 and 9 T1/T2 genes
lose their sole qualifying event. The cells become 4, 74, 13, 184 (OR 0.77, p = 0.786),
identical to omitting the trial. Keeping only metformin links for this report restores the
original table. Other release changes preclude attributing the full cross-release difference
to this single edit. The JSON includes every affected gene. The separate recount script
(`scripts/check_trial_tables.py`) checks all cells, excluded tiers, effect estimates, Fisher tests and masks from input files.

Restricted to the 752 targets the original analysed, the gene-level DepMap-dependent
table is 31/39 versus 19/121 (OR 5.06), one target away from the published
31/39 versus 18/122.

## Where it holds

- **The gene-level association** reproduces on 26.09 in both target universes
  and with either rule for what counts as an oncology trial (keywords: OR 5.25;
  ontology descendants of `MONDO_0004992`: OR 6.92, p = 4.8e-9).
- **Complex I alone carries it.** Removing only the 41 Complex I subunits, which
  share one drug set (metformin `CHEMBL1431`, metformin hydrochloride
  `CHEMBL1703`, ME-344 `CHEMBL5314386`), leaves OR 1.15 [0.36 to 3.68], p = 0.76.
  The preprint's attribution to Complex I is right.
- **The collapse to no significant association** holds under three definitions of
  a mechanism (identical drug set; dependency judged per gene before collapsing:
  OR 1.06, p = 1; any shared drug: OR 1.08, p = 1), under both oncology-trial
  rules, and on both releases.

## Where it breaks, and every discrepancy

1. The trial-level result is driven by the links above. The earlier reference to efficacy failure is withdrawn.
2. There is no significant gene-level association in the next release. Both releases retain the Negative category.
3. **The collapsed result is imprecise.** DepMap-dependent OR 0.75 with a
   95% interval of 0.19 to 2.92, and the strongly dependent point estimate stays
   above 1 (2.73, interval 0.57 to 13.15). This analysis does not show that translational tier is unrelated to trial
   attrition.
4. **The published 0.47 does not reproduce exactly.** The recomputation gives 0.75
   (0.72 within the original's targets). In 35 collapsed groups the modal tier is
   tied, and the original broke ties by the order the API returned genes, so its
   collapsed tables depend on that order. This module sorts members by symbol and
   reports the number of ties.
5. **The original analysed 752 of 1,050 eligible targets.** Its query read the
   first 5,000 of the 22,709 targets Open Targets associates with cancer (10 pages
   of 500 by overall score). 261 of the 298 missing targets rank beyond 5,000; the
   other 37 rank inside it with clinical evidence, and the archive does not show
   why they are missing.
6. **The original under-counted trials for 85 of 752 targets** (never over-counted)
   compared with both the 26.09 bulk release and the live 26.09 API queried on
   19 Dec 2026 (for GRB2: archived 4, bulk 5, live API 5). Whether each target has
   a Phase II/III Negative stop agrees for 744 of 752.
7. **754 versus 752.** The archived summary reports 754 mapped targets; the archived
   per-gene table lists 752 with oncology trials.
8. **The original script's comment** names the Complex I drug set as
   "metformin/IACS-010759". In 26.09 the shared set is metformin, metformin
   hydrochloride and ME-344.

## What this means for the preprint's claim

The unit of observation and the clinical meaning of the event both matter. The
grouped interval admits effects in either direction. A nonsignificant test cannot establish equivalence.
