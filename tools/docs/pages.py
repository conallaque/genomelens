# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which documents the documentation site carries, where each goes, and who may read each (milestone C14, 2026-11-23).

Layer: outside the product (developer tooling), standard library only.

The site is built from the documents the repository already has. This list is the whole decision: add a page by adding a line
here (`python -m tools.docs.build_site` then carries it, with its links fixed), remove one by removing its line.

AUDIENCE says who may be handed the page, in the order of `docs/PUBLIC-DISCLOSURE-MATRIX.md`:

* `public`   - what the matrix classes PUBLIC. A `--audience public` build carries only these.
* `partner`  - safe to give a partner under a pilot agreement. A `--audience partner` build carries these and the public ones.
* `internal` - everything else, and the default: documents that name the program's own modules, its data files or its
  decisions. A default build carries all of them and says so in every page's footer.

A page tagged `public` or `partner` is checked by `tools/audit/partner_disclosure_scan.py` on every build for that audience, and
the build stops on any finding; so the tag cannot be a hope. The existing documents all name internal modules, so they are
`internal` (measured on 2026-11-23: each one of them has findings). The partner-facing pages are the home page, the partner API guide and the generated contract page.
"""
from __future__ import annotations

from dataclasses import dataclass

AUDIENCES = ("public", "partner", "internal")   # most open first; a build for one audience carries its own and the more open ones


@dataclass(frozen=True)
class Page:
    path: str                  # where the page goes in the site, from its root
    title: str                 # the name in the navigation
    source: str | None = None  # the repository document it is made from, or None for a page the build generates
    generator: str = ""        # for a generated page: "home", "api" or "contract"
    audience: str = "internal"


#: (section name, pages). The first section holds the home page, which is generated.
SECTIONS: tuple[tuple[str, tuple[Page, ...]], ...] = (
    ("Home", (Page("index.md", "Home", generator="home", audience="public"),)),
    ("User guide", (
        Page("user/what-v2-changes.md", "What v2.0 changes", "docs/WHAT_V2_CHANGES.md", audience="partner"),
        Page("user/about.md", "About GenomeLens", "README.md"),
        Page("user/architecture.md", "How a run flows", "ARCHITECTURE.md"),
        Page("user/running.md", "Running GenomeLens", "docs/USAGE.md"),
        Page("user/report-modes.md", "Report modes", "docs/REPORT_MODES.md"),
        Page("user/intended-use.md", "Intended use", "docs/INTENDED_USE.md"),
        Page("user/limitations.md", "Limitations", "docs/LIMITATIONS.md"),
        Page("user/data-handling.md", "Data handling", "docs/DATA_HANDLING.md"),
        Page("user/accessibility.md", "Accessibility checks", "docs/ACCESSIBILITY.md"),
        Page("user/checking-an-install.md", "Checking an install", "docs/CHECKING_AN_INSTALL.md"),
        Page("user/local-web.md", "The local web page", "docs/LOCAL_WEB.md"),
        Page("user/fastq.md", "Raw reads (FASTQ) as input", "docs/FASTQ_INPUT.md"),
        Page("user/wgs-coverage.md", "Whole-genome coverage", "docs/WGS_COVERAGE.md"),
        Page("user/gene-detection.md", "Gene detection", "docs/GENE_DETECTION.md"),
        Page("user/hard-genes.md", "Genes that need special callers", "docs/HARD_GENE_CALLERS.md"),
        Page("user/distribution.md", "The desktop app and the local CI gate", "docs/DISTRIBUTION.md"),
        Page("user/privacy.md", "Privacy rules", "PRIVACY.md"),
        Page("user/glossary.md", "Glossary", "GLOSSARY.md"),
        Page("user/troubleshooting.md", "Troubleshooting log", "docs/TROUBLESHOOTING.md"),
    )),
    ("Partner guide", (
        Page("partner/api-v2.md", "The partner API, version 2", "docs/PARTNER_API.md", audience="partner"),
        Page("partner/api.md", "Local API reference", generator="api", audience="internal"),
        Page("partner/contract.md", "The partner contract", generator="contract", audience="partner"),
        Page("partner/case-result.md", "Case result", "docs/CASE_RESULT.md"),
        Page("partner/pilot.md", "Pilot architecture", "docs/PARTNER-PILOT-ARCHITECTURE.md"),
        Page("partner/pilot-protocol.md", "Pilot protocol (a template)", "docs/PILOT_PROTOCOL.md"),
        Page("partner/commercial-release.md", "Commercial release", "docs/COMMERCIAL_RELEASE.md"),
        Page("partner/disclosure.md", "Public disclosure matrix", "docs/PUBLIC-DISCLOSURE-MATRIX.md"),
        Page("partner/supply-chain.md", "Supply chain", "docs/SUPPLY_CHAIN.md"),
    )),
    ("Validation guide", (
        Page("validation/methods.md", "Methods", "docs/METHODS.md"),
        Page("validation/governance.md", "Model governance", "docs/MODEL-GOVERNANCE.md"),
        Page("validation/verification-status.md", "Verification and validation status", "docs/VERIFICATION_STATUS.md"),
        Page("validation/additivity.md", "Additivity", "docs/ADDITIVITY.md"),
        Page("validation/hg002.md", "HG002 validation results", "docs/HG002-VALIDATION-RESULTS.md"),
        Page("validation/protocol.md", "Public real-genome protocol", "docs/PUBLIC-REAL-GENOME-VALIDATION-PROTOCOL.md"),
        Page("validation/benchmarks.md", "Benchmark fixtures", "docs/BENCHMARK-FIXTURES.md"),
        Page("validation/models.md", "How the economic models calculate", "docs/reference/ECONOMIC_MODELS.md"),
        Page("validation/models-engine.md", "Models: engine and decisions", "docs/reference/models/engine-and-decisions.md"),
        Page("validation/models-pediatric.md", "Models: pediatric and conditions", "docs/reference/models/pediatric-and-conditions.md"),
        Page("validation/models-reproductive.md", "Models: reproductive, VOI and wellness", "docs/reference/models/reproductive-voi-wellness.md"),
        Page("validation/models-coverage.md", "Models: coverage and findings", "docs/reference/models/coverage.md"),
    )),
)


def all_pages() -> list[Page]:
    return [page for _, pages in SECTIONS for page in pages]


def for_audience(audience: str) -> list[tuple[str, list[Page]]]:
    """The sections of a build for `audience`: each page that audience may read, in order, and no empty section."""
    if audience not in AUDIENCES:
        raise ValueError(f"unknown audience {audience!r}; choose one of {', '.join(AUDIENCES)}")
    allowed = set(AUDIENCES[:AUDIENCES.index(audience) + 1])
    chosen = [(name, [p for p in pages if p.audience in allowed]) for name, pages in SECTIONS]
    return [(name, pages) for name, pages in chosen if pages]
