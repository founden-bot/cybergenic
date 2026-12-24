# Reproducing the RB1 -> CKS1B dependency claim

The preprint's second headline claim ([v2, section 3.2](https://cybergenic-open-cancer-genomics.s3.us-east-1.amazonaws.com/preprints/v2/Cybergenic-2026-Technical-Preprint-v2.pdf)):
cancer cell lines with complete (biallelic) loss of the tumour suppressor **RB1**
depend more strongly on **CKS1B** than RB1-wild-type lines, and the association
survives a 12-confounder regression, a strictly 1q21.3-diploid subset (so it is not
just the CKS1B amplicon), and an orthogonal RNAi screen (DEMETER2); monoallelic RB1
loss was inconclusive in six lines.

This is the counterpart to [REPRODUCING.md](REPRODUCING.md) (the section 3.1
pseudoreplication claim). Unlike that one, this claim **reproduces exactly and is
robust**. The useful findings are two documented caveats, not a collapse.

## Run it

```bash
python -m pip install "cybergenic[reproduce]"
cybergenic reproduce rb1-cks1b --json rb1-v2.json
cybergenic check-preprint rb1-v2.json
```

No Cybergenic service is called. Every input is a public download verified against a
pinned SHA-256:

- **DepMap Public 24Q4** (CC BY 4.0, Broad Institute, figshare DOI
  10.25452/figshare.plus.27993248): `Model.csv`, `OmicsSignatures.csv`,
  `OmicsSomaticMutations.csv`, `OmicsCNGene.csv`,
  `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `CRISPRGeneEffect.csv`.
- **DEMETER2 combined RNAi** (CC BY 4.0, Broad Institute, figshare DOI
  10.6084/m9.figshare.6025238).

The first run downloads about **2.6 GB** of DepMap files plus 160 MB of DEMETER2 and
caches them under `~/.cache/cybergenic/reproduce`. Only a handful of gene columns are
read from each wide file; the size is the DepMap distribution's, not ours.

## Method

Applies the definitions of the original analysis script:

- **Model set.** PatientID-deduplicated (first model per patient), hypermutators
  (>= 1500 somatic mutations) excluded.
- **RB1 complete loss.** Homozygous deletion (relative CN <= 0.35) or biallelic
  loss-of-function (two LoF calls, or one at allele fraction >= 0.70 or with CN <=
  0.75). Monoallelic = one sub-clonal LoF with diploid CN. Wild-type = no RB1 mutation
  and CN >= 0.80.
- **Dependency.** CRISPR gene effect (Chronos) for CKS1B; lower = more essential.
- **Confounder ladder.** Unadjusted Mann-Whitney, then OLS adding lineage, the CKS1B
  (1q21) copy number, an 8-gene proliferation score, TP53 status, and the full set of
  12 (ploidy, WGD, aneuploidy, LoH fraction, MSI, growth pattern, medium, sex,
  metastasis, mutation burden).
- **1q21-diploid subset.** Lines with CKS1B relative CN < 1.25 (so the amplicon cannot
  drive it).
- **Orthogonal screen.** The same battery on DEMETER2 combined RNAi.

The run reproduces every archived statistic exactly, then varies one choice at a time.

## Results on DepMap 24Q4 (the preprint's release)

| Test | Recomputed | Archived |
|---|---|---|
| CRISPR, full 12 confounders | beta -0.3358, p 9.9e-17 (n 61 vs 598) | -0.3358, 9.9e-17 |
| CRISPR, unadjusted | delta median -0.358, p 2.6e-16 | -0.358, 2.6e-16 |
| 1q21-diploid subset | delta median -0.406, p 1.8e-12 (n 33 vs 411) | -0.406, 1.8e-12 |
| DEMETER2 RNAi, full 12 | beta -0.2182, p 4.4e-7 (n 35 vs 399) | -0.2182, 4.4e-7 |
| Monoallelic vs wild-type | delta median -0.177, p 0.255 (n 6 vs 598) | -0.177, 0.255 |

Every value matches the archived summary to the last digit printed.

## Where it holds

- **Every confounder step.** Adding confounders does not pull the effect toward zero:
  unadjusted -0.358, +lineage -0.375, +1q21 CN -0.369, +proliferation -0.385, +TP53
  -0.383, full 12 -0.336 (all p < 1e-16). This is the opposite of a confound-driven
  artifact.
- **The RB1 loss definition.** Stricter homozygous-deletion threshold (<= 0.25): beta
  -0.322, p 1.4e-14. Looser (<= 0.50): -0.251, p 9.9e-14. Adding expression-null lines:
  -0.245, p 3.2e-11. Sign and significance survive every reasonable definition; only n
  moves.
- **The 1q21 threshold.** Diploid-subset delta is -0.41 at CN cut-offs 1.1, 1.25 and
  1.5 (p 1.2e-9 to 1.4e-16). The CKS1B amplicon is not the explanation.
- **Lineage.** Removing SCLC (near-universally RB1-null) leaves beta -0.284, p 1.1e-10.
  **Leave-one-lineage-out: dropping any single lineage keeps p < 8e-11** (the largest
  attenuation, dropping all Lung, is beta -0.286, p 7.9e-11). No single lineage carries
  it. This is the decisive contrast with the section 3.1 claim, where dropping one trial
  record erased the signal.
- **Orthogonal screen.** DEMETER2 RNAi agrees (beta -0.22, p 4.4e-7), so it is not a
  CRISPR copy-number artifact.

## Where it breaks, and the honest caveats

1. **The "specific to complete loss" conclusion rests on only 6 monoallelic lines.**
   The monoallelic-vs-wild-type comparison (n = 6) is non-significant (two-sided
   p = 0.255), which the preprint reads as specificity to biallelic loss. But n = 6 is
   underpowered, and those 6 lines trend in the **same** direction as complete loss
   (median -0.82 vs wild-type -0.65; one-sided p = 0.127). A monoallelic effect cannot
   be excluded. The specificity sub-claim is weakly supported, not demonstrated.

2. **CKS1B is not the top RB1-null dependency; it is one node of a broader module.**
   Under the same 12-confounder model in the same lines, SKP2 (beta -0.607, p 2.2e-30)
   and E2F3 (beta -0.413, p 4.6e-25) are **stronger** than CKS1B (-0.336); CDK2 is
   comparable (-0.273, p 3.3e-10); AURKB (-0.069) and CKS2 (-0.023) are null. RB1-null
   (fast-cycling) lines are broadly more dependent on the E2F/SKP2/cell-cycle module.
   CKS1B is a real, confounder-robust member of it, not a uniquely CKS1B vulnerability.

## What this means for the preprint's claim

The central association is **reproduced and robust**: complete RB1 loss is genuinely
associated with greater CKS1B essentiality across DepMap 24Q4 CRISPR and DEMETER2 RNAi,
and no confounder, copy-number threshold, loss definition or single lineage removes it.
Two statements should be softened: (1) that the effect is specific to **complete** loss
(it rests on 6 monoallelic lines and cannot exclude a monoallelic effect), and (2) any
reading of CKS1B as a standout RB1-synthetic-lethal target (SKP2 and E2F3 score higher
in the same model). State it as "complete RB1 loss raises dependency on CKS1B and the
neighbouring E2F/SKP2 cell-cycle module", not "CKS1B specifically".
