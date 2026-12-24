# Changelog

## 2.0.0 (2026-12-24)

- The package now does two things: `reproduce` reruns two analyses of the 2026 preprint, and `audit-labels` checks cell
  lines against 98 confirmed record errors. `cite` prints the citations.
- New: `check-preprint` checks the archived PDF and reports and recomputes their trial statistics from the published
  counts. It replaces `scripts/verify_preprint_claims.py`, part of which compared the paper's figures with a copy of
  themselves.
- Changed: `reproduce pseudoreplication` takes the gene tier table through `--tiers`. The table is no longer a public
  download; reviewers can ask for it at hello@cybergenic.im. The analysis is unchanged.
- Changed: `cybergenic.bibtex()` replaces `CybergenicClient.bibtex()`.
- Removed: the gene, drug and model audits, their data, the web client and the R helper. They are now licensed:
  https://cybergenic.im/licensing.
- Python 3.11 or later.
