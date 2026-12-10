# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every identifier table says which release of its source it reflects (E-426; `data/identifier_table_releases.json`, `tools/builders/table_release.py`, `data/PROVENANCE.md`).

A table of rsIDs, alleles, genes or classifications is a copy of a database on some day; one that does not say which day cannot be checked against the right release or refreshed on purpose, and a
classification that moved since looks like an error in the table. What is pinned: every `data/` table that has an `rsid` column, and the rsID-keyed JSON, is named in the manifest; each says how it
was made and carries a release that is either established from NCBI (the build and last-update time its own `einfo` reports) or exactly `unknown, rebuild needed`; a table that is derived names the
tables it is derived from and a self-describing one names where it says so, and those places exist; a built table names a builder that records its release; a builder records only a release it
established and changes no row; the block in `data/PROVENANCE.md` is what the manifest says. Nothing here reads the network: NCBI's answer is a fake.
"""
from __future__ import annotations

import ast
import importlib
import json
import shutil
import sys
from pathlib import Path

import pytest

from tools.builders import table_release as tr

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RELEASE = "NCBI snp Build250306-1408.1, updated 2025/03/11 08:22, retrieved 2026-11-28"
EINFO_SNP = json.dumps({"header": {"type": "einfo"}, "einforesult": {"dbinfo": [{"dbname": "snp", "dbbuild": "Build250306-1408.1", "count": "1197210835", "lastupdate": "2025/03/11 08:22"}]}}).encode()
EINFO_CLINVAR = json.dumps({"einforesult": {"dbinfo": [{"dbname": "clinvar", "dbbuild": "Build261123-1425.2", "lastupdate": "2026/11/24 09:36"}]}}).encode()


def first_row(path: Path) -> list[str]:
    with path.open(newline="", encoding="utf-8") as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                return line.rstrip("\n").split("\t")
    return []


def identifier_tables() -> list[str]:
    """Every table a reader can take for a table of identifiers: a `data/` TSV with an `rsid` column, and the JSON whose keys are rsIDs."""
    found = [p.relative_to(ROOT).as_posix() for p in sorted(DATA.glob("*.tsv")) if "rsid" in first_row(p)]
    found += [p.relative_to(ROOT).as_posix() for p in sorted(DATA.glob("*.json"))
              if isinstance(d := json.loads(p.read_text(encoding="utf-8")), dict) and sum(1 for k in d if str(k).startswith("rs")) >= 10]
    return found


MANIFEST = tr.load()
TABLES = MANIFEST["tables"]


# ── the committed manifest ────────────────────────────────────────────────────

def test_the_manifest_has_its_schema_and_the_discovery_finds_the_tables_it_should():
    assert MANIFEST["schema"] == tr.SCHEMA
    found = identifier_tables()
    assert len(found) >= 11 and {"data/clinvar_named_variants.tsv", "data/rsid_gene_map.tsv", "data/dbsnp_alleles.tsv", "data/carrier_coordinates.tsv", "data/snp_database.json"} <= set(found)


@pytest.mark.parametrize("table", identifier_tables())
def test_every_identifier_table_says_which_release_it_reflects(table):
    assert table in TABLES, f"{table} is an identifier table with no entry in data/identifier_table_releases.json: say how it was made and which release of its source it reflects, or `{tr.UNKNOWN}`"
    entry = TABLES[table]
    assert entry["release"].strip() and entry["source"].strip() and entry["basis"].strip()


def test_the_manifest_names_only_files_that_exist_and_nothing_is_listed_twice():
    assert not [t for t in TABLES if not (ROOT / t).is_file()]
    assert list(TABLES) == sorted(TABLES)


@pytest.mark.parametrize("table", sorted(TABLES))
def test_each_entry_is_of_a_known_kind_with_a_release_it_can_stand_behind(table):
    entry = TABLES[table]
    assert entry["kind"] in tr.KINDS
    release = entry["release"]
    if entry["kind"] in ("built", "hand-edited"):
        assert release == tr.UNKNOWN or tr.ESTABLISHED.fullmatch(release), f"{table}: {release!r} is neither established nor `{tr.UNKNOWN}`"
    elif entry["kind"] == "derived":
        assert release == "derived"
    else:
        assert release in ("per row", "per file")


@pytest.mark.parametrize("table", [t for t, e in sorted(TABLES.items()) if e["kind"] == "built"])
def test_a_built_table_names_a_builder_that_records_its_release_after_writing_it(table):
    entry = TABLES[table]
    builder = ROOT / entry["builder"]
    assert builder.is_file()
    tree = ast.parse(builder.read_text(encoding="utf-8"))
    functions = {n.name: n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
    assert "record_release" in functions and "main" in functions, f"{entry['builder']} does not record the release it writes"
    calls = [n for n in ast.walk(functions["main"]) if isinstance(n, ast.Call) and getattr(n.func, "id", "") == "record_release"]
    assert calls, "main() never calls record_release()"
    recorded = [n for n in ast.walk(functions["record_release"]) if isinstance(n, ast.Call) and getattr(n.func, "attr", "") == "record"]
    assert recorded and recorded[0].args[0].value == table                                      # and it records this table
    writes = [n.lineno for n in ast.walk(functions["main"]) if isinstance(n, ast.Attribute) and n.attr in ("writerows", "write_text")]
    assert writes and min(c.lineno for c in calls) > min(writes)                                # after the table is written


@pytest.mark.parametrize("table", [t for t, e in sorted(TABLES.items()) if e["kind"] == "hand-edited"])
def test_a_hand_edited_table_names_no_builder_because_none_is_committed(table):
    assert "builder" not in TABLES[table]


@pytest.mark.parametrize("table", [t for t, e in sorted(TABLES.items()) if e["kind"] == "derived"])
def test_a_derived_table_names_the_tables_it_is_derived_from_and_the_tool_that_makes_it(table):
    entry = TABLES[table]
    assert (ROOT / entry["builder"]).is_file() and entry["derived_from"]
    assert all(source in TABLES and source != table for source in entry["derived_from"])      # each is itself an entry, so the chain ends at a release
    assert entry["derived_from"] == sorted(entry["derived_from"])


@pytest.mark.parametrize("table", [t for t, e in sorted(TABLES.items()) if e["kind"] == "self-describing"])
def test_a_self_describing_table_has_the_columns_or_keys_it_says_carry_its_source(table):
    entry = TABLES[table]
    assert bool(entry.get("columns")) != bool(entry.get("json_keys"))
    if entry.get("columns"):
        assert set(entry["columns"]) <= set(first_row(ROOT / table))
    else:
        assert set(entry["json_keys"]) <= set(json.loads((ROOT / table).read_text(encoding="utf-8")))


def test_a_table_is_not_called_derived_from_itself_and_no_chain_loops():
    def reaches(start: str, seen: tuple[str, ...] = ()) -> bool:
        return any(d in seen or reaches(d, (*seen, start)) for d in TABLES[start].get("derived_from", []))
    assert not [t for t in TABLES if reaches(t)]


def test_the_block_in_the_provenance_file_is_what_the_manifest_says():
    assert tr.provenance_is_current(), "run `python -m tools.builders.table_release --write`"
    assert tr.main(["--check"]) == 0
    text = (DATA / "PROVENANCE.md").read_text(encoding="utf-8")
    assert text.count(tr.BEGIN) == 1 and text.count(tr.END) == 1
    for table in TABLES:
        assert f"`{table}`" in text


def test_the_tables_that_cannot_say_their_release_say_so_in_the_words_the_pass_was_given():
    unknown = sorted(t for t, e in TABLES.items() if e["release"] == tr.UNKNOWN)
    assert {"data/clinvar_named_variants.tsv", "data/rsid_gene_map.tsv", "data/dbsnp_alleles.tsv", "data/carrier_coordinates.tsv", "data/snp_database.json"} <= set(unknown)
    assert tr.UNKNOWN == "unknown, rebuild needed"


# ── what NCBI says ────────────────────────────────────────────────────────────

def test_the_release_is_read_from_einfo_for_each_database():
    assert tr.ncbi_release("snp", fetch=lambda url: EINFO_SNP, day="2026-11-28") == (
        RELEASE, "NCBI E-utilities einfo for db=snp, read when the table was written: build Build250306-1408.1, last update 2025/03/11 08:22.")
    release, _basis = tr.ncbi_release("clinvar", fetch=lambda url: EINFO_CLINVAR, day="2026-11-28")
    assert release == "NCBI clinvar Build261123-1425.2, updated 2026/11/24 09:36, retrieved 2026-11-28" and tr.ESTABLISHED.fullmatch(release)


def test_the_request_asks_for_the_database_by_name_and_sends_nothing_else():
    asked = []
    tr.ncbi_release("clinvar", fetch=lambda url: asked.append(url) or EINFO_CLINVAR, day="2026-11-28")
    assert asked == ["https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?retmode=json&db=clinvar"]


def raises(exc):
    def fetch(url):
        raise exc
    return fetch


@pytest.mark.parametrize("fetch, why", [
    (raises(OSError("no network")), "OSError"), (raises(TimeoutError("slow")), "TimeoutError"), (lambda url: b"not json", "JSONDecodeError"),
    (lambda url: b"{}", "KeyError"), (lambda url: json.dumps({"einforesult": {"dbinfo": []}}).encode(), "IndexError"),
    (lambda url: json.dumps({"einforesult": {"dbinfo": [{"dbbuild": "Build250306-1408.1"}]}}).encode(), "KeyError"),
    (lambda url: json.dumps({"einforesult": {"dbinfo": [{"dbbuild": "", "lastupdate": "2025/03/11 08:22"}]}}).encode(), "words this does not read"),
    (lambda url: json.dumps({"einforesult": {"dbinfo": [{"dbbuild": "Build 2025", "lastupdate": "March 2025"}]}}).encode(), "words this does not read"),
])
def test_when_ncbi_cannot_be_asked_or_answers_in_other_words_the_release_is_unknown_and_the_day_is_kept(fetch, why):
    release, basis = tr.ncbi_release("snp", fetch=fetch, day="2026-11-28")
    assert release == tr.UNKNOWN and why in basis and "2026-11-28" in basis


# ── recording ─────────────────────────────────────────────────────────────────

@pytest.fixture
def copies(tmp_path):
    manifest, provenance = tmp_path / "identifier_table_releases.json", tmp_path / "PROVENANCE.md"
    shutil.copy(tr.MANIFEST, manifest)
    shutil.copy(tr.PROVENANCE, provenance)
    return manifest, provenance


def test_a_record_changes_one_entry_and_the_block_and_nothing_else(copies):
    manifest, provenance = copies
    before_manifest, before_text = tr.load(manifest), provenance.read_text(encoding="utf-8")
    tr.record("data/rsid_gene_map.tsv", RELEASE, "read from einfo", manifest_path=manifest, provenance_path=provenance)
    after = tr.load(manifest)
    assert after["tables"]["data/rsid_gene_map.tsv"] == {**before_manifest["tables"]["data/rsid_gene_map.tsv"], "release": RELEASE, "basis": "read from einfo"}
    assert {t: e for t, e in after["tables"].items() if t != "data/rsid_gene_map.tsv"} == {t: e for t, e in before_manifest["tables"].items() if t != "data/rsid_gene_map.tsv"}
    text = provenance.read_text(encoding="utf-8")
    assert RELEASE in text and tr.provenance_is_current(manifest, provenance)
    head, tail = text.split(tr.BEGIN)[0], text.split(tr.END)[1]
    assert (head, tail) == (before_text.split(tr.BEGIN)[0], before_text.split(tr.END)[1])        # outside the block, the provenance file is untouched
    assert list(after["tables"]) == sorted(after["tables"])


def test_a_record_keeps_what_made_the_table_unless_the_builder_says_otherwise(copies):
    manifest, provenance = copies
    entry = tr.load(manifest)["tables"]["data/dbsnp_alleles.tsv"]
    tr.record("data/dbsnp_alleles.tsv", RELEASE, "x", manifest_path=manifest, provenance_path=provenance)
    kept = tr.load(manifest)["tables"]["data/dbsnp_alleles.tsv"]
    assert (kept["builder"], kept["source"], kept["kind"]) == (entry["builder"], entry["source"], "built")
    tr.record("data/dbsnp_alleles.tsv", RELEASE, "x", builder="tools/builders/other.py", source="somewhere", manifest_path=manifest, provenance_path=provenance)
    assert tr.load(manifest)["tables"]["data/dbsnp_alleles.tsv"]["builder"] == "tools/builders/other.py"


@pytest.mark.parametrize("release", ["", "2026-11-28", "dbSNP 157", "NCBI snp Build250306-1408.1", "Unknown, rebuild needed", "unknown", RELEASE + " (about)"])
def test_a_release_that_is_not_established_and_not_the_agreed_words_is_refused_and_nothing_is_written(copies, release):
    manifest, provenance = copies
    before = (manifest.read_bytes(), provenance.read_bytes())
    with pytest.raises(ValueError, match="neither an established NCBI release"):
        tr.record("data/rsid_gene_map.tsv", release, "x", manifest_path=manifest, provenance_path=provenance)
    assert (manifest.read_bytes(), provenance.read_bytes()) == before


def test_the_unknown_words_are_accepted_as_they_are(copies):
    manifest, provenance = copies
    tr.record("data/rsid_gene_map.tsv", tr.UNKNOWN, "NCBI did not answer", manifest_path=manifest, provenance_path=provenance)
    assert tr.load(manifest)["tables"]["data/rsid_gene_map.tsv"]["release"] == tr.UNKNOWN


def test_the_block_is_replaced_never_duplicated_and_a_file_without_one_gets_it_at_the_end(copies, tmp_path):
    manifest, provenance = copies
    assert tr.write_provenance(manifest, provenance) is False                                  # already current
    tr.write_provenance(manifest, provenance)
    assert provenance.read_text(encoding="utf-8").count(tr.BEGIN) == 1
    bare = tmp_path / "bare.md"
    bare.write_text("# Data provenance\n\nA section.\n", encoding="utf-8")
    assert tr.write_provenance(manifest, bare) is True
    text = bare.read_text(encoding="utf-8")
    assert text.startswith("# Data provenance\n\nA section.\n\n" + tr.BEGIN) and text.endswith(tr.END + "\n") and tr.provenance_is_current(manifest, bare)
    stale = bare.read_text(encoding="utf-8").replace(RELEASE, "x")
    bare.write_text(stale.replace("unknown, rebuild needed", "changed by hand", 1), encoding="utf-8")
    assert tr.provenance_is_current(manifest, bare) is False and tr.write_provenance(manifest, bare) is True


def test_the_check_says_what_to_run_when_the_block_is_stale(capsys, monkeypatch, tmp_path):
    stale = tmp_path / "PROVENANCE.md"
    stale.write_text("# nothing here\n", encoding="utf-8")
    monkeypatch.setattr(tr, "PROVENANCE", stale)
    assert tr.main(["--check"]) == 1 and "python -m tools.builders.table_release --write" in capsys.readouterr().out
    assert tr.main(["--write"]) == 0 and tr.main(["--check"]) == 0


# ── the builders ──────────────────────────────────────────────────────────────

def redirect(monkeypatch, copies):
    manifest, provenance = copies
    monkeypatch.setattr(tr, "MANIFEST", manifest)
    monkeypatch.setattr(tr, "PROVENANCE", provenance)
    monkeypatch.setattr(tr, "ncbi_release", lambda db, **kw: (RELEASE.replace("snp", db) if db != "snp" else RELEASE, f"read for {db}"))
    return manifest, provenance


def test_the_rsid_map_builder_records_the_release_and_leaves_the_table_as_it_wrote_it(monkeypatch, copies, tmp_path):
    builder = importlib.import_module("tools.builders.refresh_rsid_map")
    manifest, provenance = redirect(monkeypatch, copies)
    table = tmp_path / "rsid_gene_map.tsv"
    monkeypatch.setattr(builder, "OUT", table)
    monkeypatch.setattr(builder, "claimed_rsids", lambda: {"rs1": {"AAA"}, "rs2": {"BBB"}})
    monkeypatch.setattr(builder, "fetch", lambda rsids: {"rs1": ["AAA"], "rs2": ["BBB", "CCC"]})
    monkeypatch.setattr(builder, "ROOT", tmp_path)
    monkeypatch.setattr(sys, "path", [p for p in sys.path if p != str(tmp_path)])
    assert builder.main() == 0
    assert table.read_text() == "rsid\tdbsnp_genes\nrs1\tAAA\nrs2\tBBB,CCC\n"                       # the rows are exactly what the builder wrote
    entry = tr.load(manifest)["tables"]["data/rsid_gene_map.tsv"]
    assert (entry["release"], entry["basis"], entry["builder"]) == (RELEASE, "read for snp", "tools/builders/refresh_rsid_map.py") and tr.provenance_is_current(manifest, provenance)
    assert RELEASE in provenance.read_text(encoding="utf-8")


@pytest.mark.parametrize("module, table, db", [
    ("tools.builders.refresh_rsid_map", "data/rsid_gene_map.tsv", "snp"), ("tools.builders.refresh_dbsnp_alleles", "data/dbsnp_alleles.tsv", "snp"),
    ("tools.builders.refresh_clinvar_variants", "data/clinvar_named_variants.tsv", "clinvar")])
def test_each_builders_record_release_asks_ncbi_about_its_own_database_and_names_its_own_table(monkeypatch, copies, module, table, db, capsys):
    builder = importlib.import_module(module)
    manifest, provenance = redirect(monkeypatch, copies)
    asked = []
    monkeypatch.setattr(tr, "ncbi_release", lambda database, **kw: asked.append(database) or (tr.UNKNOWN, "NCBI did not answer"))
    builder.record_release()
    assert asked == [db]
    entry = tr.load(manifest)["tables"][table]
    assert (entry["release"], entry["basis"], entry["builder"]) == (tr.UNKNOWN, "NCBI did not answer", f"tools/builders/{module.rsplit('.', 1)[1]}.py")
    assert "release of the source: unknown, rebuild needed" in capsys.readouterr().out
