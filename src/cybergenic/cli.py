"""Command line interface."""

from __future__ import annotations

import argparse
import csv
import io
import json
import sys
from pathlib import Path

from .citations import bibtex
from .constants import CONTACT, ERRATA_DOI, __version__
from .labels import audit_csv_file, audit_labels, list_record_corrections


def _print_rows(headers: list[str], rows: list[list[str]], fmt: str) -> None:
    if fmt == "csv":
        buf = io.StringIO()
        writer = csv.writer(buf, lineterminator="\n")
        writer.writerow(headers)
        writer.writerows(rows)
        print(buf.getvalue(), end="")
        return
    widths = [max(len(str(r[i])) for r in [headers, *rows]) for i in range(len(headers))]
    for r in [headers, ["-" * w for w in widths], *rows]:
        print("  ".join(str(c).ljust(w) for c, w in zip(r, widths)).rstrip())


def _read_items(positional: list[str], file_path: str | None) -> list[str]:
    items = list(positional)
    if file_path:
        text = sys.stdin.read() if file_path == "-" else Path(file_path).read_text(encoding="utf-8")
        items += text.replace(",", "\n").splitlines()
    return [i.strip() for i in items if i.strip()]


def _cmd_audit_labels(args: argparse.Namespace) -> int:
    if args.all:
        found = list_record_corrections(owner=args.owner, field=args.field)
        if args.format == "json":
            print(json.dumps(found, indent=2))
        else:
            _print_rows(
                ["ID", "LINE", "DEPMAP_ID", "OWNER", "FIELD", "RECORDED", "CORRECTED"],
                [[r["id"], r["line"], r.get("depmap") or "-", r["owner"], r["field"], r["recorded"], r["corrected"]] for r in found],
                args.format,
            )
        return 0

    if args.csv_file:
        res = audit_csv_file(args.csv_file, owner=args.owner, field=args.field)
    else:
        models = _read_items(args.models, args.file)
        if not models:
            print("Error: give cell line names or DepMap IDs, or use --file, --csv or --all.", file=sys.stderr)
            return 2
        res = audit_labels(models, owner=args.owner, field=args.field)

    if args.format == "json":
        print(json.dumps(res, indent=2))
        return 0
    rows = [
        [rec["query"], rec["line"], rec.get("depmap_id") or "-", c["owner"], c["field"], c["recorded"], c["corrected"]]
        for rec in res["records"]
        for c in rec["corrections"]
    ]
    if rows or args.format == "csv":
        _print_rows(["QUERY", "LINE", "DEPMAP_ID", "OWNER", "FIELD", "RECORDED", "CORRECTED"], rows, args.format)
    if args.format == "table":
        print(
            f"{chr(10) if rows else ''}{res['flagged_models']} of {res['requested']} lines have a confirmed record error "
            f"({res['catalog_total']} errors in the list, doi:{ERRATA_DOI})."
        )
    return 0


def _cmd_reproduce(args: argparse.Namespace) -> int:
    # A reproduction is a measurement: it reports where the claim holds or breaks and exits 0.
    # It fails only when an input is missing or its SHA-256 does not match.
    if args.claim == "rb1-cks1b":
        try:
            from .reproduce import rb1_cks1b
        except ImportError as exc:
            raise SystemExit(f'This analysis needs numpy and scipy ({exc}). Install them with:\n  pip install "cybergenic[reproduce]"') from exc
        rb1_cks1b.print_verdict(rb1_cks1b.run(cache_dir=args.cache_dir, out_json=args.json))
        return 0
    from .reproduce import pseudoreplication

    pseudoreplication.run(args.cache_dir, args.json, release=args.release, tiers=args.tiers)
    return 0


def _cmd_check_preprint(args: argparse.Namespace) -> int:
    from .preprint_check import check_archive, check_files

    for line in check_files(args.reports) if args.reports else check_archive():
        print(f"ok  {line}")
    return 0


def _cmd_cite(_args: argparse.Namespace) -> int:
    print(bibtex(), end="")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="cybergenic",
        description="Rerun two analyses of the Cybergenic 2026 preprint, and check cancer cell lines against confirmed errors in public records.",
    )
    p.add_argument("--version", action="version", version=f"cybergenic {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    lab = sub.add_parser("audit-labels", help="Check cell lines, or a DepMap Model.csv, against 98 confirmed errors in DepMap 26Q3 and Cellosaurus 57. Works offline.")
    lab.add_argument("models", nargs="*", help="Cell line names, DepMap ModelIDs (ACH-...) or Cellosaurus accessions (CVCL_...).")
    lab.add_argument("--file", help="File with one line per row or separated by commas; - reads standard input.")
    lab.add_argument("--csv", dest="csv_file", help="DepMap Model.csv, or any CSV or TSV with a ModelID, RRID or CellLineName column.")
    lab.add_argument("--owner", choices=["DepMap", "Cellosaurus"], help="Only errors in this source.")
    lab.add_argument("--field", choices=["sex", "age", "ancestry", "origin", "type", "subtype", "identity", "msi", "variant"], help="Only errors in this field.")
    lab.add_argument("--all", action="store_true", help="List every error.")
    lab.add_argument("--format", choices=["table", "json", "csv"], default="table")
    lab.set_defaults(func=_cmd_audit_labels)

    rep = sub.add_parser("reproduce", help="Recompute a claim of the preprint from inputs pinned by SHA-256.")
    rep.add_argument("claim", choices=["pseudoreplication", "rb1-cks1b"], help="pseudoreplication: section 3.1, trial stops by gene and by drug set. rb1-cks1b: section 3.2, RB1 loss and CKS1B dependency.")
    rep.add_argument("--release", default="26.09", choices=["26.09", "26.12"], help="Open Targets release for pseudoreplication (default 26.09, the one the preprint used).")
    rep.add_argument("--tiers", help=f"Path to the gene tier table, needed for pseudoreplication. Reviewers can ask for it at {CONTACT}.")
    rep.add_argument("--json", help="Write the full report to this file.")
    rep.add_argument("--cache-dir", dest="cache_dir", help="Where downloaded inputs are kept (default ~/.cache/cybergenic/reproduce).")
    rep.set_defaults(func=_cmd_reproduce)

    chk = sub.add_parser("check-preprint", help="Check the archived preprint files and recompute their trial statistics from the published counts.")
    chk.add_argument("reports", nargs="*", help="Reports you made with `cybergenic reproduce ... --json`. Without any, the archived ones are downloaded and checked.")
    chk.set_defaults(func=_cmd_check_preprint)

    cite = sub.add_parser("cite", help="Print BibTeX for the preprint, the record corrections and this software.")
    cite.set_defaults(func=_cmd_cite)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return int(args.func(args))
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
