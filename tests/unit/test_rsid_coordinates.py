# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The canonical GRCh38 coordinate registry, and its provenance discipline.

WHY IT EXISTS, measured: 497 rsIDs are requested by production modules and
138 had a GRCh38 coordinate anywhere in this repository. A reference block is
addressed BY POSITION, so the other 359 — every Y-DNA backbone marker among
them — could not be resolved homozygous-reference at all. Downstream that
read as "not typed", which is how a 30x genome reported "Not tested on this
chip".

The empirical confirmation of the build diagnosis is in this data: dbSNP
places rs2032595 at Y:14813991 on GRCh37 and Y:12702062 on GRCh38, and
`ancestry/y_haplogroup.py` stores 14813991.
"""
from __future__ import annotations

import csv

import pytest

from core import rsid_coordinates as RC


def test_the_registry_is_not_empty() -> None:
    """An empty registry would make every downstream coverage figure
    vacuously complete — the failure mode this repository keeps hitting."""
    assert RC.registry_size() >= 400


def test_coverage_raises_rather_than_reporting_a_clean_zero(
        monkeypatch, tmp_path) -> None:
    """An empty registry must be an error, not a measurement of zero."""
    monkeypatch.setattr(RC, "REGISTRY_PATH", tmp_path / "absent.tsv")
    RC._load.cache_clear()
    try:
        with pytest.raises(RuntimeError, match="as though that were a measurement"):
            RC.coverage()
    finally:
        RC._load.cache_clear()


# ── provenance is mandatory ──────────────────────────────────────────────

def test_every_validated_row_records_where_it_came_from() -> None:
    coords, _ = RC._load()
    for c in coords.values():
        assert c.source, c.rsid
        assert c.transform in ("direct_grch38", "liftover"), c.rsid
        assert c.source_accession.startswith("NC_"), (
            f"{c.rsid}: accession {c.source_accession!r} is not a primary "
            f"chromosome RefSeq record")


def test_a_lifted_coordinate_would_keep_its_original() -> None:
    """Whether or not any row is currently lifted, the columns that carry
    the original build must exist and be populated where dbSNP supplied a
    previous-assembly placement."""
    coords, _ = RC._load()
    withprev = [c for c in coords.values() if c.original_pos]
    assert withprev, "no row carries a previous-assembly position"
    for c in withprev[:50]:
        assert c.original_build == "GRCh37"
        assert c.original_pos.isdigit()


def test_no_coordinate_is_derived_from_a_gene_or_a_neighbour() -> None:
    """§14. The builder has no such code path; asserted on its source so a
    future 'helpful' fallback fails here."""
    import inspect

    import tools.build_rsid_coordinates as B
    src = inspect.getsource(B)
    for banned in ("gene_start", "nearest", "approximate", "estimate_pos",
                   "interpolat"):
        assert banned not in src.lower(), banned


# ── merges and failures are explicit ─────────────────────────────────────

def test_dbsnp_merges_are_recorded_not_silently_rewritten() -> None:
    cov = RC.coverage()
    assert cov["merged"] >= 1
    for requested, canonical in cov["merges"].items():
        c = RC.lookup(requested)
        assert c is not None and c.is_merge
        assert c.canonical_rsid == canonical != requested
        assert "merge" in c.notes.lower()


def test_an_unresolved_rsid_returns_none_and_says_why() -> None:
    _, unres = RC._load()
    assert unres, "the registry should record its failures, not drop them"
    rs = sorted(unres)[0]
    assert RC.lookup(rs) is None
    assert RC.unresolved_reason(rs)


def test_an_unknown_rsid_is_none_not_a_guess() -> None:
    assert RC.lookup("rs999999999999") is None


# ── the Y-DNA build diagnosis, in the data ───────────────────────────────

def test_the_y_marker_build_mismatch_is_visible_in_the_registry() -> None:
    c = RC.lookup("rs2032595")
    assert c is not None
    assert c.chrom == "Y"
    assert c.original_build == "GRCh37"
    assert int(c.original_pos) != c.pos, (
        "if these ever match, the build mismatch is gone and "
        "ancestry/y_haplogroup.py's stored positions can be used directly")


def test_every_y_backbone_marker_now_has_a_grch38_coordinate() -> None:
    from ancestry import y_haplogroup as Y

    def collect(node, out=None):
        out = [] if out is None else out
        out.extend(node.get("markers", []) or [])
        for child in (node.get("children") or []):
            collect(child, out)
        return out

    markers = {m[1] for m in collect(Y.HAPLOGROUP_TREE) if m[1]}
    assert markers, "the tree must define markers"
    missing = sorted(m for m in markers if RC.lookup(m) is None)
    assert missing == [], missing


def test_the_stored_y_position_matches_the_registrys_grch37_column() -> None:
    """Cross-check: the module's number should BE the GRCh37 placement.
    If it is not, the table is something other than what its docstring
    claims and the whole diagnosis needs revisiting."""
    from ancestry import y_haplogroup as Y

    def collect(node, out=None):
        out = [] if out is None else out
        out.extend(node.get("markers", []) or [])
        for child in (node.get("children") or []):
            collect(child, out)
        return out

    checked = 0
    for _name, rsid, pos, _anc, _der in collect(Y.HAPLOGROUP_TREE):
        c = RC.lookup(rsid) if rsid else None
        if c is None or not c.original_pos:
            continue
        assert int(c.original_pos) == int(pos), (
            f"{rsid}: module says {pos}, dbSNP GRCh37 says {c.original_pos}")
        checked += 1
    assert checked >= 20, f"only {checked} markers cross-checked"


# ── the back-fill denominator actually widened ───────────────────────────

def test_the_backfill_denominator_now_includes_the_registry() -> None:
    from core.genome_input import _registry_position_map
    m = _registry_position_map("grch38")
    assert len(m) > 400, (
        f"only {len(m)} positions eligible for reference-block resolution; "
        f"the registry merge has regressed")
    y = [k for k in m if str(k[0]).upper() in ("Y", "24")]
    assert len(y) >= 40, f"only {len(y)} chrY positions eligible"


def test_a_grch37_callset_does_not_get_grch38_coordinates() -> None:
    """The registry is GRCh38. Offering it on a 37 callset would look up
    the wrong locus — the exact error being fixed, in reverse."""
    from core.genome_input import _registry_position_map
    m37 = _registry_position_map("grch37")
    m38 = _registry_position_map("grch38")
    assert len(m37) < len(m38)


# ── the file itself ──────────────────────────────────────────────────────

def test_the_tsv_has_every_mandated_column() -> None:
    with RC.REGISTRY_PATH.open(encoding="utf-8") as fh:
        header = next(csv.reader(fh, delimiter="\t"))
    for col in ("rsid", "canonical_rsid", "chrom", "pos_grch38", "ref",
                "alt", "source", "source_version", "source_accession",
                "source_build", "transform", "original_chrom",
                "original_pos", "original_build", "validation_status",
                "notes"):
        assert col in header, col


def test_the_registry_contains_only_reference_metadata() -> None:
    """Public reference metadata only: rsIDs, coordinates, alleles.

    Asserted as a POSITIVE schema property rather than as a denylist of
    personal strings. The first version listed the operator's name and
    sample id as forbidden tokens — which put both of them into a committed
    file to check they were not in a committed file. A schema assertion is
    also stronger: it rejects anything unexpected, not just four things
    somebody thought of.
    """
    import re
    with RC.REGISTRY_PATH.open(encoding="utf-8") as fh:
        header = next(fh).rstrip("\n").split("\t")
        for lineno, line in enumerate(fh, start=2):
            f = line.rstrip("\n").split("\t")
            assert len(f) == len(header), f"line {lineno}: ragged row"
            row = dict(zip(header, f))
            assert re.fullmatch(r"rs\d+", row["rsid"]), lineno
            assert re.fullmatch(r"rs\d+", row["canonical_rsid"]), lineno
            assert re.fullmatch(r"[0-9]{1,2}|X|Y|MT|", row["chrom"]), lineno
            assert re.fullmatch(r"\d*", row["pos_grch38"]), lineno
            assert re.fullmatch(r"[ACGTN]*", row["ref"]), lineno
            assert re.fullmatch(r"[ACGTN,]*", row["alt"]), lineno
            assert row["source"] in ("dbSNP esummary", ""), lineno
            assert re.fullmatch(r"N[CTW]_[0-9.]*|", row["source_accession"]), \
                lineno


def test_lookup_performs_no_network_access(monkeypatch) -> None:
    """§15: a personal run reads the committed file and never dials out."""
    import socket

    def boom(*a, **k):
        raise AssertionError("lookup attempted a network connection")

    monkeypatch.setattr(socket.socket, "connect", boom)
    monkeypatch.setattr(socket, "getaddrinfo", boom)
    RC._load.cache_clear()
    assert RC.lookup("rs4680") is not None
    assert RC.registry_size() >= 400


def test_a_scaffold_placement_is_refused_not_stored_as_validated() -> None:
    """dbSNP returned `NT_187633.1:270497` for rs4630 — a real placement on
    an unplaced scaffold. A callset is keyed by chromosome, so a scaffold
    coordinate can never match, and storing it as validated would hand the
    resolver an address that silently resolves nothing."""
    coords, unres = RC._load()
    for c in coords.values():
        assert c.chrom in [str(i) for i in range(1, 23)] + ["X", "Y", "MT"], (
            f"{c.rsid} placed on {c.chrom}")
    scaffolded = [r for r, why in unres.items() if "scaffold" in why
                  or "primary chromosome" in why]
    assert scaffolded, "the scaffold rule should have caught at least one"
