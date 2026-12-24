"""Offline tests for the command line and the contents of the package."""

from __future__ import annotations

from importlib import resources

import pytest

import cybergenic
from cybergenic.cli import build_parser, main


def test_version_and_citations(capsys):
    assert main(["cite"]) == 0
    out = capsys.readouterr().out
    assert f"version = {{{cybergenic.__version__}}}" in out
    assert cybergenic.PREPRINT_DOI in out and cybergenic.ERRATA_DOI in out


def test_commands_and_their_help(capsys):
    for command in ("audit-labels", "reproduce", "check-preprint", "cite"):
        with pytest.raises(SystemExit) as stop:
            build_parser().parse_args([command, "--help"])
        assert stop.value.code == 0
    capsys.readouterr()


def test_errors_are_one_line(capsys):
    assert main(["reproduce", "pseudoreplication"]) == 1
    err = capsys.readouterr().err
    assert err.startswith("Error: ") and err.count("\n") == 1 and "--tiers" in err
    assert main(["audit-labels"]) == 2
    assert main(["audit-labels", "--csv", "/no/such/Model.csv"]) == 1


def test_audit_labels_table_csv_and_stdin(capsys, monkeypatch):
    import io

    assert main(["audit-labels", "TASK1", "A549"]) == 0
    assert "1 of 2 lines have a confirmed record error" in capsys.readouterr().out
    monkeypatch.setattr("sys.stdin", io.StringIO("TASK1, A549\nSW982\n"))
    assert main(["audit-labels", "--file", "-", "--format", "csv"]) == 0
    assert len(capsys.readouterr().out.strip().splitlines()) == 3


def test_the_package_ships_the_record_corrections_and_no_other_data():
    shipped = sorted(p.name for p in resources.files("cybergenic.data").iterdir() if not p.name.startswith("__"))
    assert shipped == ["cell-line-record-corrections-2026-12-21.json"]
