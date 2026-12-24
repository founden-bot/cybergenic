"""Version, identifiers and public addresses used by the package."""

from __future__ import annotations

import os

__version__ = "2.0.0"

S3_BASE = "https://cybergenic-open-cancer-genomics.s3.us-east-1.amazonaws.com"
GITHUB_REPO_URL = "https://github.com/founden-bot/cybergenic"
LICENSING_URL = "https://cybergenic.im/licensing"
CONTACT = "hello@cybergenic.im"

PREPRINT_DOI = "10.5281/zenodo.25427527"
PREPRINT_KEY = "preprints/v2/Cybergenic-2026-Technical-Preprint-v2.pdf"
PREPRINT_URL = f"{S3_BASE}/{PREPRINT_KEY}"
PREPRINT_SHA256 = "f913a0baf3f70b6ac4cff6ba76158b1025879ba98e75ed19f6fe24813a41753a"

ERRATA_DOI = "10.5281/zenodo.25490042"
ERRATA_DOI_URL = f"https://doi.org/{ERRATA_DOI}"
ERRATA_CONCEPT_DOI = "10.5281/zenodo.25490041"
ERRATA_SHA256 = "fb2dc54be876c27b101c582190680aa691db9a974be9490787172c046840d112"

# Continuous integration says so in the user agent, so automated runs are never counted as readers.
_CI = os.environ.get("GITHUB_ACTIONS") == "true" or os.environ.get("CI", "").lower() == "true"
USER_AGENT = f"cybergenic-py/{__version__} (+{GITHUB_REPO_URL}){' ci' if _CI else ''}"
