# The documentation site

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

The repository's documents are also a small static website: three guides (user, partner and validation) with search, built from the
documents already in the repository. It opens from the disk (`index.html`, no server), loads nothing from the web, and is not part
of the program. Milestone C14 (2026-11-23). The code is `tools/docs/`; `tests/unit/test_docs_site.py` pins what follows.

## Build it

The tools (MkDocs and its Material theme) are not in the shared Python. Make a virtual environment of their own, once; the lock
`requirements-docs.lock` pins every package with its hashes:

```text
python3 -m venv ~/.cache/genomelens/docs-venv
~/.cache/genomelens/docs-venv/bin/pip install --require-hashes --only-binary :all: -r requirements-docs.lock
python3 -m tools.docs.fetch_vendor
```

`fetch_vendor` downloads two small npm packages from the public registry (KaTeX, which typesets formulas, and iframe-worker, which
lets the search run in a page opened from the disk), refuses a tarball whose SHA-512 differs from the value pinned in
`tools/docs/vendored.json`, and unpacks them into `build/docs-vendor/`. It is the only step that uses the network; the site it
helps build uses none. Then, from the repository root:

```text
~/.cache/genomelens/docs-venv/bin/python -m tools.docs.build_site
open build/docs-site/site/index.html
```

A build takes a few seconds and writes `build/docs-site/` (`src/` the prepared pages, `mkdocs.yml`, `site/` the result; git ignores
`build/`). Without `build/docs-vendor/` it still builds, and the site works when served over http, but it does not search from the
disk and a formula stays as the TeX it was written in. `--audience`, `--out` and `--stage-only` are in `--help`.

## What is in it

| Guide | Pages |
|---|---|
| User guide | the front page, how a run flows, running the program, the local web page, FASTQ input, coverage, gene detection, hard genes, privacy rules, the glossary, the troubleshooting log |
| Partner guide | the local API reference and the partner contract (both generated from the code), the case result, the pilot architecture, the commercial release, the disclosure matrix, the supply chain |
| Validation guide | methods, model governance, additivity, the HG002 results, the public real-genome protocol, the benchmark fixtures, and the economic models' equations (four pages) |

`tools/docs/pages.py` is the whole list: add a document to the site by adding a line, remove one by removing its line. The sources
sheet (`docs/reference/SOURCES.md`, 4 MB of generated tables) and the program index stay in the repository: they are searched with
an editor, and the site would carry 4,800 links into 4 MB more.

The two reference pages are generated, so they cannot drift from the code: the API page from `serve.api.openapi()` (the table of
routes the server dispatches on; the OpenAPI file itself is served beside it), the contract page from the JSON Schema of every
version of the partner contract. Everything else is the document as written. The build changes only how a document is read, never
what it says:

* a link to another page of the site is recomputed; a link to a file the site does not carry keeps its text and gains the
  repository path in code style (a historical document's stale link shows up as a path to a file that no longer exists, and the
  build record lists them);
* a picture on the web is replaced by its description (the site loads nothing from the web); the front page's diagram, which the
  repository writes in Mermaid, appears as its source, because Mermaid is a larger package than the site is worth;
* a list that follows a paragraph gets the blank line MkDocs needs, and a heading that follows an `<a id="...">` line takes the id.

## Who may read which page

Each page carries an audience (`public`, `partner` or `internal`) in `tools/docs/pages.py`, in the order of
`docs/PUBLIC-DISCLOSURE-MATRIX.md`. The default build is `internal`, carries everything, and says so in every page's footer: the
existing documents name the program's own modules, data files and decisions (each one has findings in
`tools/audit/partner_disclosure_scan.py`, measured on 2026-11-23), so none of them is for a partner or the public. A
`--audience partner` or `--audience public` build carries only the pages tagged for it, **scans every one of them with the
disclosure scanner, and stops on any finding**: a tag cannot be a hope. Today a partner build is three pages: the home page, the
partner API guide (`docs/PARTNER_API.md`, written to pass the scan) and the contract page (generated from the schemas, so clean by
construction). A partner edition of any other page needs a rewritten document that
passes the scan, not a change of tag.

## Checks on every build

The build stops when: MkDocs's strict mode finds a missing file or a link it cannot place; a page or stylesheet would fetch
anything from the web (a script, stylesheet, font, picture or `@import`); a file it copies from KaTeX or iframe-worker is not the
pinned one; or, for a partner or public build, a page has a disclosure finding. A link to a heading that is not on the page it
points at is listed in `site-build.json` instead of stopping the build, because some documents are historical records.
`site-build.json` (in the site) names the commit, the date, the audience, and each page with its source document and that
document's SHA-256.

## Licenses

MkDocs is BSD-2-Clause; Material for MkDocs, KaTeX and iframe-worker are MIT (the build copies the last two licenses into
`assets/`); Material's inlined icons are Material Design Icons (Apache-2.0). The lock holds two MPL-2.0 packages, `certifi` and
`pathspec`; they are used to build the site and are not in it. None of this is part of the program, and the program's own
requirements (`requirements.txt`, `docs/SUPPLY_CHAIN.md`) are unchanged. Material's maintainers have announced that it reaches end
of life on 2027-05-05, with security fixes until then; the site is plain files, so a later move to another builder changes the
build, not the pages.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
