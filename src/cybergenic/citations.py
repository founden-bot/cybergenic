"""BibTeX for the preprint, the record corrections and this software."""

from __future__ import annotations

from .constants import ERRATA_DOI, ERRATA_DOI_URL, GITHUB_REPO_URL, PREPRINT_DOI, PREPRINT_URL, __version__


def bibtex() -> str:
    """The preprint, the corrections dataset and the installed software, cited separately."""
    return (
        "@techreport{cybergenic2026fidelityV2,\n"
        "  title = {{Preclinical Fidelity Failure Modes Across 17,916 Human Genes and 41 Single-Cell Tumour States: "
        "A 3-Axis Translational Atlas, In-Vivo MRD VHL Timing Liability for BCL-xL Degraders, and Open Reproducibility Audits}},\n"
        "  author = {{Cybergenic Research}},\n"
        "  institution = {Cybergenic Research},\n"
        "  year = {2026},\n"
        "  type = {Technical preprint},\n"
        "  number = {v2},\n"
        f"  doi = {{{PREPRINT_DOI}}},\n"
        "  note = {Corrected edition, 19 December 2026. Supersedes the original in snapshot v24},\n"
        f"  url = {{{PREPRINT_URL}}}\n"
        "}\n\n"
        "@dataset{cybergenic2026errata,\n"
        "  title = {{Corrections to DepMap Public 26Q3 and Cellosaurus 57 cancer cell line records: 98 confirmed errors}},\n"
        "  author = {{Cybergenic Research}},\n"
        "  year = {2026},\n"
        "  publisher = {Zenodo},\n"
        "  version = {2026-12-21},\n"
        f"  doi = {{{ERRATA_DOI}}},\n"
        f"  url = {{{ERRATA_DOI_URL}}}\n"
        "}\n\n"
        "@software{cybergenic2026cli,\n"
        "  title = {cybergenic: reproductions of the 2026 preprints and checks of cell line records},\n"
        "  author = {{Cybergenic Research}},\n"
        "  year = {2026},\n"
        f"  version = {{{__version__}}},\n"
        "  license = {Apache-2.0},\n"
        f"  url = {{{GITHUB_REPO_URL}}}\n"
        "}\n"
    )
