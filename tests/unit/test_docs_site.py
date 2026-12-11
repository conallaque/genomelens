# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The documentation site's builder (C14, 2026-11-23): `tools/docs/` (pages, markdown_prep, generated, build_site, fetch_vendor).

What is pinned, in the order of the promises in `tools/docs/build_site.py`:

* every page of the manifest exists, and each audience gets only the pages it may read: a partner or public build scans every page
  with `tools/audit/partner_disclosure_scan.py` and stops on any finding, so a page tagged `internal` cannot reach a partner;
* a document's links are fixed for the site (to another page, or to a repository file the site does not carry, or left alone);
* the site loads nothing from the web (`external_loads` finds a planted script, stylesheet, image, font and `@import`);
* the two npm packages shipped inside the site are the pinned ones (a changed file or tarball is refused);
* the generated reference pages hold every route of the local API and every field of every version of the partner contract;
* the real MkDocs build, when MkDocs is installed (it is not in the shared environment: `docs/DOCS_SITE.md`), passes strict mode.
"""
from __future__ import annotations

import hashlib
import io
import json
import os
import tarfile
from pathlib import Path

import pytest

from tools.docs import build_site as bs
from tools.docs import fetch_vendor as fv
from tools.docs import generated, markdown_prep, pages

ROOT = Path(__file__).resolve().parents[2]


# ── the manifest ──────────────────────────────────────────────────────────────────────────────────────────────────────

def test_every_page_of_the_manifest_exists_and_none_is_listed_twice():
    listed = pages.all_pages()
    assert len({p.path for p in listed}) == len(listed) and len({p.title for p in listed}) == len(listed)
    for page in listed:
        assert page.path.endswith(".md") and page.audience in pages.AUDIENCES
        if page.source:
            assert (ROOT / page.source).is_file(), f"{page.path} is made from {page.source}, which is not in the repository"
        else:
            assert page.generator in {"home", "api", "contract"}
    assert len({p.source for p in listed if p.source}) == sum(1 for p in listed if p.source)


def test_each_audience_gets_its_own_pages_and_the_more_open_ones():
    names = {a: {p.path for _, ps in pages.for_audience(a) for p in ps} for a in pages.AUDIENCES}
    assert names["public"] < names["partner"] < names["internal"] == {p.path for p in pages.all_pages()}
    assert "index.md" in names["public"] and "partner/contract.md" in names["partner"] - names["public"]
    with pytest.raises(ValueError):
        pages.for_audience("everyone")


def test_a_partner_or_public_build_stages_only_pages_that_pass_the_disclosure_scan(tmp_path):
    for audience in ("public", "partner"):
        record = bs.stage(tmp_path / audience, audience, built="2026-11-23")
        assert record.audience == audience and record.pages
        assert all(p["audience"] in pages.AUDIENCES[:pages.AUDIENCES.index(audience) + 1] for p in record.pages)
    assert {p["path"] for p in bs.stage(tmp_path / "x", "partner", built="2026-11-23").pages} == {
        "index.md", "partner/api-v2.md", "partner/contract.md", "user/what-v2-changes.md"}                 # the page for readers who have not followed the work (2026-11-25)


def test_the_build_stops_when_a_page_for_a_partner_names_the_programs_own_modules(tmp_path, monkeypatch):
    leaky = pages.Page("user/architecture.md", "How a run flows", "ARCHITECTURE.md", audience="partner")
    monkeypatch.setattr(pages, "SECTIONS", (("Home", (pages.SECTIONS[0][1][0],)), ("User guide", (leaky,))))
    with pytest.raises(bs.BuildError, match="disclosure finding"):
        bs.stage(tmp_path, "partner", built="2026-11-23")
    bs.stage(tmp_path, "internal", built="2026-11-23")        # the same page is fine in an internal build


def test_every_existing_document_the_scan_flags_is_tagged_internal():
    from tools.audit import partner_disclosure_scan as scan
    for page in pages.all_pages():
        if page.source and page.audience != "internal":
            assert not scan.scan((ROOT / page.source).read_text(encoding="utf-8")), f"{page.source} has findings; tag it internal"


# ── links, images, anchors and lists ──────────────────────────────────────────────────────────────────────────────────

CARRIED = {"docs/USAGE.md": "user/running.md", "README.md": "user/about.md", "docs/reference/models/coverage.md": "validation/models-coverage.md"}


def prep(text: str, source: str = "docs/LOCAL_WEB.md", page: str = "user/local-web.md", exists=lambda p: True, image=lambda p: None):
    return markdown_prep.prepare(text, source=source, page=page, pages=CARRIED, exists=exists, image=image)


def test_a_link_to_another_page_of_the_site_is_recomputed_from_the_new_places_and_keeps_its_anchor_and_title():
    text, report = prep('See [usage](USAGE.md#options "the options") and [the front page](../README.md).')
    assert text == 'See [usage](running.md#options "the options") and [the front page](about.md).'
    assert report.to_pages == 2 and report.to_repository == 0
    text, _ = prep("[coverage](reference/models/coverage.md)")
    assert text == "[coverage](../validation/models-coverage.md)"        # the pages sit in different folders of the site
    text, _ = prep("[coverage](models/coverage.md)", source="docs/reference/SOURCES.md", page="validation/sources.md")
    assert text == "[coverage](models-coverage.md)"                      # the same folder


def test_a_link_to_a_file_the_site_does_not_carry_keeps_its_text_and_gains_the_path_in_code_style():
    text, report = prep("The [parser](../cli.py) and [`cli.py`](../cli.py) and [folder](../serve/) and [gone](../old/gone.py).",
                        exists=lambda p: p != "old/gone.py")
    assert text == "The parser (`cli.py`) and `cli.py` and folder (`serve/`) and gone (`old/gone.py`)."
    assert report.to_repository == 4 and report.missing == ["old/gone.py"]


def test_links_to_the_web_and_within_the_page_are_left_as_they_are():
    source = "[a](https://example.org/x) [b](mailto:x@example.org) [c](#section) [d]()"
    assert prep(source)[0] == source


def test_code_spans_and_fenced_blocks_are_never_touched_but_a_link_whose_text_holds_code_is():
    text = "Write `[x](USAGE.md)` as is, and [`USAGE.md`](USAGE.md) links.\n```\n[y](USAGE.md)\n```\n"
    assert prep(text)[0] == "Write `[x](USAGE.md)` as is, and [`USAGE.md`](running.md) links.\n```\n[y](USAGE.md)\n```\n"


def test_formulas_are_never_read_as_links_but_dollar_amounts_are_not_formulas():
    text = "Inline $a[i](1+r)$ stays, and so does\n$$\n[x](USAGE.md)\n$$\nbut [usage](USAGE.md) links, and costs of $100 and $200 around [this](USAGE.md) are prose."
    out, report = prep(text)
    assert "$a[i](1+r)$" in out and "$$\n[x](USAGE.md)\n$$" in out and report.missing == []
    assert out.count("(running.md)") == 2 and report.to_pages == 2


def test_a_picture_in_the_repository_is_carried_and_a_picture_on_the_web_becomes_its_description():
    carried = []
    text, report = prep("![chart](../docs/img/chart.png) ![badge](https://img.shields.io/x) ![big](../docs/img/big.png)",
                        image=lambda p: carried.append(p) or ("assets/img/c.png" if p.endswith("chart.png") else None))
    assert text == "![chart](../assets/img/c.png) *badge* *big*"
    assert report.images_copied == 1 and report.images_dropped == 2 and carried == ["docs/img/chart.png", "docs/img/big.png"]


def test_a_linked_picture_on_the_web_such_as_a_badge_becomes_its_description_and_keeps_its_link():
    badge = "[![tests](https://github.com/o/r/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/o/r/actions/workflows/ci.yml)"
    text, report = prep(f"{badge} ![python](https://img.shields.io/x)")
    assert text == "[*tests*](https://github.com/o/r/actions/workflows/ci.yml) *python*"
    assert report.images_dropped == 2 and "badge.svg" not in text
    text, report = prep("[![chart](../docs/img/chart.png)](USAGE.md) and `[![x](https://e.org/b.svg)](https://e.org)`",
                        image=lambda p: "assets/img/c.png")
    assert text == "[![chart](../assets/img/c.png)](running.md) and `[![x](https://e.org/b.svg)](https://e.org)`"
    assert report.images_copied == 1 and report.to_pages == 1 and report.images_dropped == 0


def test_an_anchor_line_gives_its_id_to_the_heading_below_it_and_is_otherwise_a_block_of_its_own():
    text, report = prep('<a id="a074"></a>\n### PGx value\n\ntext\n\n<a id="x1"></a>\nplain paragraph\n\n```\n<a id="in-code"></a>\n```\n')
    assert "### PGx value {#a074}" in text and '<div id="x1"></div>' in text and '<a id="in-code"></a>' in text
    assert "<a id=" not in text.replace('<a id="in-code"></a>', "") and report.anchors == 2


def test_a_list_after_a_paragraph_gets_its_blank_line_and_a_nested_item_four_spaces_but_no_prose_becomes_a_list():
    text, report = prep("Steps:\n- one\n  - nested\n- two\n\nIn 2026. We changed it.\n1. first\n2. second\n")
    assert text == "Steps:\n\n- one\n    - nested\n- two\n\nIn 2026. We changed it.\n\n1. first\n2. second\n"
    assert report.list_fixes == 3
    already, again = prep("Intro\n\n- a\n- b\n")
    assert already == "Intro\n\n- a\n- b\n" and again.list_fixes == 0
    prose, _ = prep("The year\n2026. was long\n")
    assert prose == "The year\n2026. was long\n"          # a numbered line other than 1. does not interrupt a paragraph


# ── the generated reference pages ─────────────────────────────────────────────────────────────────────────────────────

def test_the_api_page_has_every_route_of_the_server_and_the_errors_once():
    from serve import api
    spec = api.openapi()
    page = generated.api_page(spec, "../files/openapi.json")
    operations = [(m.upper(), p) for p, ops in spec["paths"].items() for m in ops]
    assert operations, "the server has routes"
    for method, path in operations:
        assert f"### `{method} {path}`" in page and f"| {method} | `{path}` |" in page
    assert page.count("## Errors") == 1 and page.count("| 401 |") == 1
    assert api.TOKEN_HEADER in page and "../files/openapi.json" in page


def test_the_contract_page_has_every_field_of_every_version_newest_first():
    schemas = {json.loads(f.read_text())["title"]: json.loads(f.read_text()) for f in sorted((ROOT / "econ" / "partner").glob("genomelens_partner_v*.schema.json"))}
    assert len(schemas) >= 2
    page = generated.contract_page(schemas, {t: f"../files/{t}.schema.json" for t in schemas})
    for title, schema in schemas.items():
        assert f"## {title}" in page
        for name in list(schema["properties"]) + [f for d in schema.get("$defs", {}).values() for f in d.get("properties", {})]:
            assert f"| `{name}` |" in page, f"{title}: field {name} is missing from the page"
    titles = sorted(schemas, key=lambda t: [int(n) for n in __import__("re").findall(r"\d+", t)], reverse=True)
    assert [page.index(f"## {t}") for t in titles] == sorted(page.index(f"## {t}") for t in titles)


# ── the configuration, the staged pages and the self-containment check ────────────────────────────────────────────────

def test_the_config_is_yaml_with_every_page_in_the_navigation_and_nothing_from_the_web(tmp_path):
    yaml = pytest.importorskip("yaml")
    sections = pages.for_audience("internal")
    for vendored in (False, True):
        config = bs.mkdocs_config(sections, "internal", "abc12345def", "2026-11-23", vendored=vendored)
        parsed = yaml.safe_load("\n".join(bs._yaml(config)))
        assert parsed == json.loads(json.dumps(config))
        assert "http" not in json.dumps({k: v for k, v in parsed.items() if k != "copyright"})
        assert parsed["theme"]["font"] is False and parsed["use_directory_urls"] is False
        listed = [next(iter(entry.values())) for group in parsed["nav"][1:] for entry in next(iter(group.values()))]
        assert sorted([*listed, "index.md"]) == sorted(p.path for p in pages.all_pages())
    assert parsed["plugins"] == ["search", "offline"] and parsed["extra"]["polyfills"] == ["assets/iframe-worker/shim.js"]
    assert bs.mkdocs_config(sections, "internal", "c", "d")["plugins"] == ["search"]


def test_staging_writes_each_page_with_the_hash_of_its_document_and_records_what_it_did_to_the_links(tmp_path):
    record = bs.stage(tmp_path, "internal", built="2026-11-23")
    assert len(record.pages) == len(pages.all_pages()) and record.audience == "internal" and record.built == "2026-11-23"
    for entry in record.pages:
        assert (tmp_path / "src" / entry["path"]).is_file() and (tmp_path / "src" / entry["path"]).stat().st_size > 0
        if entry["source"]:
            assert entry["source_sha256"] == hashlib.sha256((ROOT / entry["source"]).read_bytes()).hexdigest()
    assert (tmp_path / "mkdocs.yml").is_file() and (tmp_path / "src" / "files" / "openapi.json").is_file()
    assert record.totals["to_pages"] > 0 and record.totals["anchors"] > 0
    contract = (tmp_path / "src" / "partner" / "contract.md").read_text()
    assert "genomelens_partner_v1.1.schema.json](../files/genomelens_partner_v1.1.schema.json)" in contract


def test_the_check_for_loads_from_the_web_finds_a_planted_one_of_each_kind_and_ignores_links_to_read(tmp_path):
    (tmp_path / "css").mkdir()
    (tmp_path / "a.html").write_text(
        '<link rel="stylesheet" href="https://fonts.example/a.css"><link rel="canonical" href="https://example.org/a">'
        '<script src="https://cdn.example/x.js"></script><script src="local.js"></script><img src="//cdn.example/i.png">'
        '<img srcset="https://cdn.example/1.png 1x, local.png 2x"><a href="https://example.org/read">read</a>')
    (tmp_path / "css" / "m.css").write_text('@import url("https://fonts.example/b.css"); a { background: url(https://cdn.example/b.png) }')
    found = bs.external_loads(tmp_path)
    assert sorted(f.split(": ", 1)[1] for f in found) == sorted([
        "https://fonts.example/a.css", "https://cdn.example/x.js", "//cdn.example/i.png", "https://cdn.example/1.png",
        "https://cdn.example/b.png", "https://fonts.example/b.css"])
    (tmp_path / "a.html").write_text('<a href="https://example.org/">x</a><link rel="canonical" href="https://e.org/">')
    (tmp_path / "css" / "m.css").write_text("a { background: url(local.png) }")
    assert bs.external_loads(tmp_path) == []


# ── the two shipped npm packages ──────────────────────────────────────────────────────────────────────────────────────

def _tarball(files: dict[str, bytes]) -> bytes:
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
        for name, data in files.items():
            info = tarfile.TarInfo(f"package/{name}")
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return buffer.getvalue()


def _fake_pin(files: dict[str, bytes], data: bytes) -> dict:
    return {"version": "1.0.0", "tarball": "https://registry.npmjs.org/x/-/x-1.0.0.tgz", "tarball_integrity": fv.integrity(data),
            "files": {n: hashlib.sha256(b).hexdigest() for n, b in files.items()}}


def test_the_real_pins_name_the_registry_a_sha512_integrity_value_and_a_hash_for_every_file_used():
    pins = fv.packages()
    assert set(pins) == {"katex", "iframe-worker"}
    for name, pin in pins.items():
        assert pin["tarball"].startswith(f"https://registry.npmjs.org/{name}/-/{name}-{pin['version']}.tgz") and pin["license"] == "MIT"
        assert pin["tarball_integrity"].startswith("sha512-") and len(pin["tarball_sha256"]) == 64
        assert pin["files"] and all(len(h) == 64 for h in pin["files"].values())


def test_a_tarball_is_unpacked_only_when_it_is_the_pinned_one_and_cannot_write_outside_its_folder(tmp_path):
    files = {"dist/a.js": b"console.log(1)", "LICENSE": b"MIT"}
    data = _tarball(files)
    pin = _fake_pin(files, data)
    fv.unpack(data, pin, tmp_path / "pkg" / "package")
    assert fv.files_match(tmp_path / "pkg" / "package", pin)
    with pytest.raises(fv.VendorError, match="integrity"):
        fv.unpack(data + b"x", pin, tmp_path / "other" / "package")
    escape = io.BytesIO()
    with tarfile.open(fileobj=escape, mode="w:gz") as tar:
        info = tarfile.TarInfo("../evil.txt")
        info.size = 1
        tar.addfile(info, io.BytesIO(b"x"))
    with pytest.raises(fv.VendorError, match="unpacked safely"):
        fv.unpack(escape.getvalue(), _fake_pin({}, escape.getvalue()), tmp_path / "bad" / "package")
    assert not (tmp_path / "evil.txt").exists() and not (tmp_path / "bad" / "evil.txt").exists()


def test_fetching_unpacks_each_package_once_and_a_second_run_fetches_nothing(tmp_path, monkeypatch, capsys):
    files = {"dist/a.js": b"1", "LICENSE": b"MIT"}
    data = _tarball(files)
    monkeypatch.setattr(fv, "packages", lambda: {"demo": _fake_pin(files, data)})
    calls = []
    monkeypatch.setattr(fv, "fetch", lambda url: calls.append(url) or data)
    assert fv.main(["--dir", str(tmp_path)]) == 0 and len(calls) == 1 and "fetched" in capsys.readouterr().out
    assert fv.main(["--dir", str(tmp_path)]) == 0 and len(calls) == 1 and "already" in capsys.readouterr().out
    monkeypatch.setattr(fv, "fetch", lambda url: b"not the pinned tarball")
    (tmp_path / "demo" / "package" / "LICENSE").write_text("changed")
    assert fv.main(["--dir", str(tmp_path)]) == 1 and "integrity" in capsys.readouterr().err


def test_the_build_refuses_a_vendor_folder_whose_file_is_not_the_pinned_one(tmp_path, monkeypatch):
    k = {"dist/katex.min.js": b"k", "dist/katex.min.css": b"c", "dist/contrib/auto-render.min.js": b"r", "LICENSE": b"MIT", "dist/fonts/F.woff2": b"f"}
    i = {"shim/index.js": b"s", "LICENSE": b"MIT"}
    pins = {"katex": _fake_pin(k, b"1"), "iframe-worker": _fake_pin(i, b"2")}
    monkeypatch.setattr(fv, "packages", lambda: pins)
    vendor = tmp_path / "vendor"
    for pkg, files in (("katex", k), ("iframe-worker", i)):
        for name, data in files.items():
            (vendor / pkg / "package" / name).parent.mkdir(parents=True, exist_ok=True)
            (vendor / pkg / "package" / name).write_bytes(data)
    src = tmp_path / "src"
    assert bs._install_vendor(src, vendor) == "1.0.0"
    assert (src / "assets/katex/katex.min.js").read_bytes() == b"k" and (src / "assets/iframe-worker/shim.js").read_bytes() == b"s"
    assert (src / "assets/katex/fonts/F.woff2").is_file() and (src / "assets/katex/init.js").read_text().count("renderMathInElement") == 1
    (vendor / "iframe-worker" / "package" / "shim" / "index.js").write_bytes(b"tampered")
    with pytest.raises(bs.BuildError, match="fetch_vendor"):
        bs._install_vendor(tmp_path / "src2", vendor)


# ── the real build (only where MkDocs is installed) ───────────────────────────────────────────────────────────────────

def _real_vendor() -> Path | None:
    candidate = Path(os.environ.get("GENOMELENS_DOCS_VENDOR", bs.VENDOR_DIR))
    return candidate if all(fv.files_match(candidate / n / "package", p) for n, p in fv.packages().items()) else None


def test_the_real_build_passes_mkdocs_strict_mode_loads_nothing_from_the_web_and_says_what_it_was_made_from(tmp_path):
    pytest.importorskip("mkdocs")
    pytest.importorskip("material")
    vendor = _real_vendor()
    record = bs.build(tmp_path, "internal", built="2026-11-23", vendor=vendor)
    site = tmp_path / "site"
    assert (site / "index.html").is_file() and bs.external_loads(site) == []
    built = json.loads((site / "site-build.json").read_text())
    assert [p["path"] for p in built["pages"]] == [p.path for p in pages.all_pages()] and built["audience"] == "internal"
    assert all((site / p.path.replace(".md", ".html")).is_file() for p in pages.all_pages())
    assert built["math"].startswith("typeset by KaTeX") == bool(vendor)
    assert (vendor is None) or (site / "assets" / "katex" / "katex.min.js").is_file()
    assert record.unresolved_anchors == [] or all("engineering-notes" in link for _, link in record.unresolved_anchors), record.unresolved_anchors


def test_the_real_partner_build_is_the_home_page_the_api_guide_and_the_contract_only(tmp_path):
    pytest.importorskip("mkdocs")
    pytest.importorskip("material")
    record = bs.build(tmp_path, "partner", built="2026-11-23", vendor=_real_vendor())
    assert sorted(p["path"] for p in record.pages) == ["index.md", "partner/api-v2.md", "partner/contract.md"]
    assert sorted(p.name for p in (tmp_path / "site" / "partner").glob("*.html")) == ["api-v2.html", "contract.html"]
