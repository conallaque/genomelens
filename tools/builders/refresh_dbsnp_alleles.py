#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Refresh data/dbsnp_alleles.tsv from dbSNP.

WHY THIS EXISTS. Every `risk_allele`, `pathogenic_allele` and `derived` value
in this repository is documented as being on the + strand of GRCh38, but
several were found stored in transcript (minus-strand) orientation instead.
The worst case is silent and severe: when the stored allele happens to equal
the GRCh38 REF base, a homozygous-*reference* genotype counts as two
pathogenic copies and the report calls a healthy sample affected. `_dose`
counts letters inside a plus-strand genotype, so the mirror failure -- a real
carrier scored as zero copies -- is just as invisible.

An audit that compares two internal tables cannot catch this, because an
allele stored on the wrong strand in one table was usually copied to the
other. This table is the EXTERNAL reference: for every rsID the repository
asserts an allele for, it records the GRCh38 plus-strand REF and the full ALT
set exactly as dbSNP places them, so a test can ask "is the asserted allele
one of dbSNP's alleles at all, and is it the REF?" without a network call.

    python tools/refresh_dbsnp_alleles.py

POSITION CONVENTION -- read before touching this file. `pos_grch38_1based` is
always ``spdi_pos + 1``, because SPDI positions are 0-based. It is never taken
from esummary's `chrpos`, which uses a different anchoring convention for
indels and must not be paired with SPDI allele strings; data/PROVENANCE and
data/carrier_coordinates.tsv record two rows that were refused when built that
way. `chrpos` is used here only as an independent check, and a disagreement is
reported in `note`, never in `assembly_uncertain` -- that flag means one thing
only, "the assembly could not be determined", so the audit can act on it.

SPDI spells a pure deletion with an empty alt (``ACC:POS:REF:``) and a pure
insertion with an empty ref (``ACC:POS::ALT``); both are written `-` so the
comma-joined `alts` column stays unambiguous and an insertion is not mistaken
for a failed lookup. For an insertion the position is the boundary the bases
land at, matching dbSNP's own ``g.{pos-1}_{pos}insALT``.

A row counts as RESOLVED when it has a GRCh38 chromosome and position.
Unresolved rsIDs still get a row, with those fields empty and the reason in
`note`; because esummary says only "cannot get document summary" for every
kind of miss, the reason is sharpened with one lookup per failure against the
NCBI variation refsnp API, which distinguishes withdrawn from nonexistent.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.refresh_dbsnp_alleles` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.refresh_dbsnp_alleles"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "refresh_dbsnp_alleles", _sys.modules[__name__])
import csv, json, re, sys, time, urllib.error, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "dbsnp_alleles.tsv"
ESUMMARY = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            "?db=snp&retmode=json&id=")
REFSNP = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/"
BATCH = 100                                 # dbSNP takes comma-separated ids
SLEEP = 0.4                                 # NCBI asks for <=3 req/sec
RETRIES = 3

COLUMNS = ["rsid", "chrom", "pos_grch38_1based", "ref", "alts", "n_alts",
           "assembly_uncertain", "note"]
NO_SEQ = "-"                                # empty SPDI ref (ins) or alt (del)
# Must be anchored. `"rsid".startswith("rs")` is true, so a startswith test
# silently admits the literal header of data/carrier_coordinates.tsv as a
# variant whose chromosome is the string "chrom".
RSID = re.compile(r"rs\d+\Z")

# RefSeq accession -> chromosome name. Version-independent on purpose: the
# assembly is decided per record from esummary's own `acc`, not from a version
# number this file would have to keep in step with dbSNP.
ACC_CHROM = {f"NC_{n:06d}": str(n) for n in range(1, 23)} | {
    "NC_000023": "X", "NC_000024": "Y", "NC_012920": "MT"}

# GRCh38 accessions as of dbSNP b157. ADVISORY ONLY -- an accession missing
# from this set is reported, never rejected, so that a stale entry here cannot
# quietly discard a good row when NCBI bumps a chromosome version.
KNOWN_GRCH38 = {
    "NC_000001.11", "NC_000002.12", "NC_000003.12", "NC_000004.12",
    "NC_000005.10", "NC_000006.12", "NC_000007.14", "NC_000008.11",
    "NC_000009.12", "NC_000010.11", "NC_000011.10", "NC_000012.12",
    "NC_000013.11", "NC_000014.9", "NC_000015.10", "NC_000016.10",
    "NC_000017.11", "NC_000018.10", "NC_000019.10", "NC_000020.11",
    "NC_000021.9", "NC_000022.11", "NC_000023.11", "NC_000024.10",
    "NC_012920.1"}

# Hard self-check on the 0-based -> 1-based conversion. Getting this wrong
# corrupts every comparison the table exists to support, so a mismatch is a
# non-zero exit, not a warning.
VERIFY = {"rs28940579": ("16", 3243310, "A", "C,G,T")}


def claimed_rsids() -> dict[str, set[str]]:
    """Every rsID the repository asserts an allele for, mapped to its sources.

    Deliberately NOT `refresh_rsid_map.claimed_rsids()`: that one also pulls
    `core.cftr_panel.CFTR_PANEL`, whose records assert a gene but take their
    alleles from data/carrier_coordinates.tsv. The four sources below are the
    ones that hard-code an allele letter, which is what needs checking.
    """
    sys.path.insert(0, str(ROOT))
    out: dict[str, set[str]] = {}

    def add(rsid, source):
        if RSID.fullmatch(str(rsid or "")):
            out.setdefault(rsid, set()).add(source)

    db = json.loads((ROOT / "data" / "snp_database.json").read_text())
    for rsid in db:                         # keys are rsIDs
        add(rsid, "snp_database.json")      # risk_allele / normal_allele
    from risk.carrier import CARRIER_VARIANTS
    for e in CARRIER_VARIANTS:
        add(e.get("rsid"), "carrier.py")    # pathogenic_allele
    from core.snp_registry import SNPS
    for rsid in SNPS:
        add(rsid, "snp_registry.py")        # derived / ancestral
    import pgx.core as pc
    for gene, spec in (getattr(pc, "GENES", {}) or {}).items():
        for v in spec.get("variants") or []:
            add(v.get("rsid"), "pgx/core.py")
    return out


def _esummary(ids: list[str]) -> dict | None:
    """One esummary call, retried on transient failure. None if it never came."""
    for attempt in range(RETRIES):
        try:
            with urllib.request.urlopen(
                    ESUMMARY + ",".join(ids), timeout=60) as fh:
                return json.load(fh)["result"]
        except (urllib.error.URLError, urllib.error.HTTPError, OSError,
                ValueError, KeyError) as exc:
            if attempt == RETRIES - 1:
                print(f"  esummary failed for {len(ids)} id(s): {exc}",
                      file=sys.stderr)
                return None
            time.sleep(2 ** (attempt + 1))
    return None


def fetch(rsids: list[str]) -> tuple[dict[str, dict], dict[str, str]]:
    """rsID -> esummary docsum, plus rsID -> reason for the ones that failed.

    A dead batch is retried one rsID at a time before anything is written off.
    The model script drops the whole batch on the first exception, which turns
    a network blip into 100 rsIDs indistinguishable from 100 that dbSNP has no
    record of -- and the reason an rsID is missing is the useful half.
    """
    got: dict[str, dict] = {}
    failed: dict[str, str] = {}
    for i in range(0, len(rsids), BATCH):
        chunk = rsids[i:i + BATCH]
        payload = _esummary([r[2:] for r in chunk])
        if payload is None:                 # fall back to one id at a time
            print(f"  batch at {i} unreachable; retrying individually",
                  file=sys.stderr)
            for rsid in chunk:
                single = _esummary([rsid[2:]])
                if single is None:
                    failed[rsid] = "esummary unreachable after retries"
                else:
                    got.update(_harvest(single))
                time.sleep(SLEEP)
        else:
            got.update(_harvest(payload))
        time.sleep(SLEEP)
    return got, failed


def _harvest(payload: dict) -> dict[str, dict]:
    return {"rs" + key: rec for key, rec in payload.items()
            if key != "uids" and isinstance(rec, dict)}


def _spdi_groups(spdi: str) -> dict[tuple[str, int, str], list[str]]:
    """`ACC:POS:REF:ALT,...` -> {(acc, 0-based pos, ref): [alts]}, order kept."""
    groups: dict[tuple[str, int, str], list[str]] = {}
    for entry in (spdi or "").split(","):
        entry = entry.strip()
        if not entry:
            continue
        parts = entry.split(":")
        if len(parts) != 4 or not parts[1].isdigit():
            continue                        # unparseable; caller notes the gap
        acc, pos, ref, alt = parts[0], int(parts[1]), parts[2], parts[3]
        alts = groups.setdefault((acc, pos, ref), [])
        alt = alt or NO_SEQ                 # pure deletion
        if alt not in alts:
            alts.append(alt)
    return groups


def diagnose(rsid: str) -> str:
    """Why esummary had no docsum. "cannot get document summary" covers a
    withdrawn rsID, one merged away and one that never existed alike, and the
    audit needs to tell those apart: a withdrawn rsID means the repository is
    asserting an allele for a variant dbSNP no longer recognizes."""
    try:
        with urllib.request.urlopen(REFSNP + rsid[2:], timeout=60) as fh:
            rec = json.load(fh)
    except urllib.error.HTTPError as exc:
        if exc.code == 404:                 # the 404 *is* the answer
            return "no dbSNP record for this rsID (refsnp API: HTTP 404)"
        return f"esummary returned no docsum; refsnp lookup failed: {exc}"
    except (urllib.error.URLError, OSError, ValueError) as exc:
        return f"esummary returned no docsum; refsnp lookup failed: {exc}"
    if rec.get("error") or not rec.get("refsnp_id"):
        return "no dbSNP record for this rsID (refsnp API: not found)"
    withdrawn = rec.get("withdrawn_snapshot_data")
    if withdrawn:
        when = str(withdrawn.get("withdrawn_time") or "")[:10]
        return ("WITHDRAWN from dbSNP"
                + (f" ({when})" if when else "")
                + f"; last update build {rec.get('last_update_build_id')}")
    merged = (rec.get("merged_snapshot_data") or {}).get("merged_into")
    if merged:
        return f"merged into rs{merged[0] if merged else '?'}"
    return "esummary returned no docsum; refsnp API reports no placement"


def _chrpos_pos(rec: dict) -> int | None:
    chrpos = str(rec.get("chrpos") or "")
    if ":" in chrpos and chrpos.rsplit(":", 1)[1].isdigit():
        return int(chrpos.rsplit(":", 1)[1])
    return None


def resolve(rsid: str, rec: dict) -> dict:
    """One esummary docsum -> one output row."""
    row = dict.fromkeys(COLUMNS, "")
    row |= {"rsid": rsid, "n_alts": 0, "assembly_uncertain": 0}
    notes: list[str] = []

    if rec.get("error"):
        row["note"] = diagnose(rsid)
        return row
    snp_id = rec.get("snp_id")
    if snp_id and f"rs{snp_id}" != rsid:
        notes.append(f"esummary returned rs{snp_id}; likely merged")

    groups = _spdi_groups(rec.get("spdi", ""))
    if not groups:
        row["note"] = "no parseable spdi field in esummary docsum"
        return row

    # Assembly. The record's own `acc` IS the current-assembly (GRCh38)
    # placement, so it is the first choice and needs no version table. Second
    # choice is a primary-chromosome accession in the spdi field, for the case
    # where dbSNP's headline placement is a scaffold but a chromosome exists.
    acc = str(rec.get("acc") or "")
    in_spdi = {k[0] for k in groups}
    if acc in in_spdi and ACC_CHROM.get(acc.split(".")[0]):
        pass                                # dbSNP's own choice, on a chromosome
    else:
        # No KNOWN_GRCH38 test here: that set is advisory, and using it as a
        # filter would drop a resolvable row the day NCBI bumps a chromosome
        # version. ACC_CHROM already restricts this to primary chromosomes,
        # and if a GRCh37 and a GRCh38 entry both survive then len > 1 and the
        # row falls through to assembly_uncertain rather than being guessed.
        primary = sorted(a for a in in_spdi if ACC_CHROM.get(a.split(".")[0]))
        if len(primary) == 1:
            notes.append(f"esummary acc={acc or 'missing'}; used GRCh38 "
                         f"chromosome placement {primary[0]}")
            acc = primary[0]
        elif acc.startswith(("NT_", "NW_")):
            # Assembly is NOT uncertain -- `acc` is the GRCh38 placement. There
            # simply is no primary-chromosome coordinate to audit against.
            spdi = ",".join(f"{k[1]}:{k[2] or NO_SEQ}:{'/'.join(v)}"
                            for k, v in sorted(groups.items()) if k[0] == acc)
            row["note"] = "; ".join(notes + [
                f"GRCh38 placement is on non-chromosomal scaffold {acc} "
                f"({spdi}); no primary-chromosome coordinate"])
            return row
        else:
            row["assembly_uncertain"] = 1
            row["note"] = "; ".join(notes + [
                f"cannot identify a GRCh38 placement (acc={acc or 'missing'}, "
                f"spdi accessions={sorted(in_spdi)})"])
            return row

    keep = {k: v for k, v in groups.items() if k[0] == acc}
    chrom = ACC_CHROM[acc.split(".")[0]]
    if acc not in KNOWN_GRCH38:             # advisory only, never a rejection
        notes.append(f"{acc} not in this script's GRCh38 accession set "
                     "(advisory; row kept)")

    # Multiple (pos, ref) groups on the same accession: prefer the one that
    # agrees with `chrpos`, keep it, and record what was dropped.
    chrpos_pos = _chrpos_pos(rec)
    if len(keep) > 1:
        by_chrpos = [k for k in keep if chrpos_pos and k[1] + 1 == chrpos_pos]
        chosen = by_chrpos[0] if by_chrpos else sorted(keep)[0]
        dropped = [f"{k[0]}:{k[1]}:{k[2]}" for k in sorted(keep) if k != chosen]
        notes.append("multiple spdi placements on " + acc +
                     "; dropped " + ",".join(dropped))
    else:
        chosen = next(iter(keep))

    _, spdi_pos, ref = chosen
    pos = spdi_pos + 1                      # SPDI is 0-based; VCF is 1-based
    alts = keep[chosen]
    if not ref:                             # pure insertion, SPDI ref is empty
        notes.append(f"insertion: empty SPDI ref, bases land at {pos} "
                     f"(dbSNP g.{pos - 1}_{pos}ins)")
    if chrpos_pos is not None and chrpos_pos != pos:
        # Expected for indels -- esummary anchors `chrpos` differently there,
        # which is why the emitted position never comes from `chrpos`.
        notes.append(f"chrpos {chrpos_pos} != spdi+1 {pos} "
                     f"(snp_class={rec.get('snp_class') or '?'})")
    if str(rec.get("chr") or "") and str(rec["chr"]) != chrom:
        notes.append(f"esummary chr={rec['chr']} but {acc} maps to {chrom}")

    row |= {"chrom": chrom, "pos_grch38_1based": pos, "ref": ref or NO_SEQ,
            "alts": ",".join(alts), "n_alts": len(alts),
            "note": "; ".join(notes)}
    return row


def _read_local(path: Path) -> dict[str, tuple[str, str]]:
    """rsid -> (chrom, pos) from a repo coordinate table.

    Handles both shapes in data/: `#`-commented with a header
    (carrier_coordinates.tsv) and bare headerless rows
    (key_variant_positions.tsv).
    """
    out: dict[str, tuple[str, str]] = {}
    if not path.exists():
        return out
    for parts in csv.reader(
            (ln for ln in path.read_text().splitlines()
             if ln.strip() and not ln.startswith("#")), delimiter="\t"):
        if len(parts) < 3 or not RSID.fullmatch(parts[0].strip()):
            continue                        # header row, or not a variant
        out[parts[0]] = (parts[1].strip(), parts[2].strip())
    return out


def norm_chrom(value: str) -> str:
    """Compare chromosomes across files that spell them differently."""
    v = str(value or "").strip()
    if v.lower().startswith("chr"):
        v = v[3:]
    v = v.upper()
    return {"23": "X", "24": "Y", "M": "MT", "25": "MT", "26": "MT"}.get(v, v)


def record_release() -> None:
    """Say which release of dbSNP the table just written reflects: NCBI's own build and last-update time, read now (`tools/builders/table_release.py`; it writes
    `data/identifier_table_releases.json` and the matching block of `data/PROVENANCE.md`). The table itself is not touched."""
    sys.path.insert(0, str(ROOT))
    from tools.builders import table_release
    release, basis = table_release.ncbi_release("snp")
    table_release.record("data/dbsnp_alleles.tsv", release, basis, builder="tools/builders/refresh_dbsnp_alleles.py")
    print(f"release of the source: {release}")

def main() -> int:
    claims = claimed_rsids()
    print(f"{len(claims)} distinct rsIDs asserted across 4 sources")
    records, failed = fetch(sorted(claims))

    rows = []
    for rsid in sorted(claims):
        if rsid in records:
            rows.append(resolve(rsid, records[rsid]))
        else:
            row = dict.fromkeys(COLUMNS, "")
            row |= {"rsid": rsid, "n_alts": 0, "assembly_uncertain": 0,
                    "note": failed.get(rsid, "not returned by esummary")}
            rows.append(row)

    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    record_release()

    resolved = [r for r in rows if r["chrom"]]      # has a GRCh38 coordinate
    unresolved = [r for r in rows if not r["chrom"]]
    multi = [r for r in resolved if int(r["n_alts"]) > 1]
    uncertain = [r for r in rows if r["assembly_uncertain"] == 1]
    print(f"wrote {OUT.relative_to(ROOT)}: {len(rows)} rows")
    print(f"  resolved      {len(resolved)}")
    print(f"  multiallelic  {len(multi)} (n_alts>1)")
    print(f"  unresolved    {len(unresolved)}")
    print(f"  assembly_uncertain {len(uncertain)}")
    accs = sorted({str(records[r['rsid']].get('acc') or '')
                   for r in resolved if r['rsid'] in records})
    print(f"  accessions seen: {', '.join(a for a in accs if a)}")
    for a in accs:
        if a and a not in KNOWN_GRCH38:
            print(f"  WARNING unrecognized accession {a} -- verify assembly")
    for r in unresolved:
        print(f"  unresolved {r['rsid']}: {r['note']}")

    # ── Conversion checks ────────────────────────────────────────────────────
    by_id = {r["rsid"]: r for r in rows}
    bad = []
    for rsid, (chrom, pos, ref, alts) in VERIFY.items():
        r = by_id.get(rsid)
        got = r and (r["chrom"], r["pos_grch38_1based"], r["ref"], r["alts"])
        if got != (chrom, pos, ref, alts):
            bad.append(f"{rsid}: expected {(chrom, pos, ref, alts)}, got {got}")
    print("conversion self-check: " + ("PASS" if not bad else "FAIL"))
    for b in bad:
        print(f"  {b}", file=sys.stderr)

    # carrier_coordinates.tsv was built from SPDI and its REF verified against
    # reference/genome/GRCh38.fa, so every overlapping rsID is one more
    # independent confirmation of the 0-based -> 1-based conversion.
    #
    # Indels will not match literally and are not expected to: that file holds
    # LEFT-ALIGNED canonical form, one base to the left of raw SPDI. Such a row
    # counts as agreeing when it sits exactly one base earlier AND some dbSNP
    # alt makes the same net length change -- the signature of the same event
    # spelled differently. Anything else is a real disagreement.
    exact = equiv = differs = 0
    for parts in csv.reader(
            (ln for ln in (ROOT / "data" / "carrier_coordinates.tsv")
             .read_text().splitlines()
             if ln.strip() and not ln.startswith("#")), delimiter="\t"):
        if len(parts) < 5 or not RSID.fullmatch(parts[0].strip()):
            continue
        r = by_id.get(parts[0])
        if not r or not r["chrom"]:
            continue
        lchrom, lpos, lref, lalt = (parts[1].strip(), parts[2].strip(),
                                    parts[3].strip(), parts[4].strip())
        alts = str(r["alts"]).split(",")
        if (norm_chrom(r["chrom"]) == norm_chrom(lchrom)
                and str(r["pos_grch38_1based"]) == lpos and r["ref"] == lref
                and lalt in alts):
            exact += 1
            continue
        dbref = "" if r["ref"] == NO_SEQ else r["ref"]
        deltas = {len("" if a == NO_SEQ else a) - len(dbref) for a in alts}
        if (norm_chrom(r["chrom"]) == norm_chrom(lchrom)
                and lpos.isdigit()
                and int(lpos) + 1 == int(r["pos_grch38_1based"])
                and (len(lalt) - len(lref)) in deltas):
            equiv += 1
            continue
        differs += 1
        print(f"  DISAGREES {parts[0]}: carrier_coordinates says "
              f"{lchrom}:{lpos} {lref}>{lalt}, dbSNP says "
              f"{r['chrom']}:{r['pos_grch38_1based']} {r['ref']}>{r['alts']}")
    print(f"carrier_coordinates.tsv conversion check: {exact} exact, "
          f"{equiv} equivalent left-aligned indel, {differs} disagree "
          f"({exact + equiv} of {exact + equiv + differs} consistent)")

    # ── Chromosome cross-check against the local coordinate tables ──────────
    local = {}
    for name in ("carrier_coordinates.tsv", "key_variant_positions.tsv"):
        for rsid, cp in _read_local(ROOT / "data" / name).items():
            local.setdefault(rsid, (name, *cp))
    clashes = [(rsid, src, chrom, by_id[rsid]["chrom"])
               for rsid, (src, chrom, _pos) in sorted(local.items())
               if rsid in by_id and by_id[rsid]["chrom"]
               and norm_chrom(chrom) != norm_chrom(by_id[rsid]["chrom"])]
    print(f"chromosome cross-check: {len(local)} local rows, "
          f"{len(clashes)} chromosome mismatch(es)")
    for rsid, src, want, got in clashes:
        print(f"  CHROM MISMATCH {rsid}: {src} says {want}, dbSNP says {got}")

    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
