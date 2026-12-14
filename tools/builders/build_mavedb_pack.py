# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the optional MaveDB assay-score pack (`reference/mavedb/`) from MaveDB's public API. `python setup.py --mavedb` runs it.

Layer: outside the product (a setup-time builder, and the only part of the pack that uses the network). What it keeps, and why, is in
`core/mave_scores.py`, which the report pages read; nothing here runs when a report is written.

THE STEPS.
  1. Scope: the genes the program reports on (`scope_genes`): the gene-detection panel (data/gene_detection/genes.json), the ACMG SF list and the other
     gene maps of the ClinVar screen (risk/acmg_sf.py, risk/clinical_variants.py), and the pharmacogenetic genes (pgx/ and the CPIC allele definitions).
     Not the whole database.
  2. MANE Select accessions for those genes, from the MANE v1.5 summary: the installed MANE evidence pack's copy when there is one, else the same pinned
     NCBI file (core/evidence_packs.PACKS["mane"]), refused unless its SHA-256 is the pinned one. Only the scoped genes' accessions are kept.
  3. Discovery: POST /score-sets/search with the scoped gene symbols as target names, and the target names MaveDB lists (GET /target-genes/names) that
     contain one of them as a word ("BRCA1 RING domain"), published sets only, 100 to a page. A name is only a lead: what a kept row belongs to is decided
     by MaveDB's own mapping onto a MANE Select accession (step 5), so "RASA4 Zinc finger, Btk motif domain" keeps nothing for BTK.
  4. For each set: refused unless its license is CC0 or CC BY 4.0 (and not private, superseded, under a data-usage policy of its own, or a drug-selection
     arm: title, short description or method text naming a drug, or one of two sets named outright); then its own record is read again, GET /score-sets/{urn}, immediately before its scores, and checked the same way (the license can change after
     publication; the scores table itself carries no license line).
  4b. A set whose targets name no gene a page shows a protein change for (`protein_display`: the genes of the gene-detection and urologic conditions) is probed
     with a one-row request, and is not downloaded unless it is nucleotide-level (shown by exact allele, for any scoped gene).
  5. GET /score-sets/{urn}/variants/data with the `scores` and `mavedb` namespaces (MaveDB's post-mapped HGVS), gzip-encoded; the row count must equal the
     record's `numVariants`. `core.mave_scores.distill_rows` keeps what can be matched exactly.
  6. The table and the record are written to a staging folder and moved into place, the record last. On any failure nothing is installed and an installed
     copy is kept.

LIMITS. The whole install may download at most `MAX_DOWNLOAD_BYTES` (150 MB). Estimated from MaveDB's records of 2026-12-13 and a sample of eight score
tables: of the 129 sets that passed the license and mapping checks (767,000 scores), 9 name a drug-selection arm and are left out, and 50 protein-level sets
of genes no page shows a protein change for (a one-row request each says which level a set is) are not downloaded, leaving 70 sets (45 protein-level, 25
nucleotide-level) of about 435,000 scores: about 23 MB of score tables gzip-encoded (about 52 bytes a score) or about 67 MB if sent uncompressed, plus about
10 MB of records, search pages and the MANE file: about 33 MB in all. A request answered with a bot challenge (HTTP 403 with `cf-mitigated: challenge`) stops
the install: the installer never tries to get past one. No personal data is sent: the requests carry gene symbols and score-set URNs only.
"""
from __future__ import annotations

import gzip
import io
import json
import re
import shutil
import time
import urllib.error
import urllib.parse
import urllib.request
import zlib
from collections.abc import Callable
from pathlib import Path

from core import mave_scores as MV

ROOT = Path(__file__).resolve().parents[2]
#: the most the whole install may download, every request counted (score tables, records, the search, the MANE file)
MAX_DOWNLOAD_BYTES = 150 * 1024 * 1024
SEARCH_PAGE = 100                 # the API refuses a page of more than 100 score sets
TIMEOUT = 120
ATTEMPTS = 3
SCORE_NAMESPACES = (("namespaces", "scores"), ("namespaces", "mavedb"), ("drop_unused_hgvs_columns", "true"))


class BotChallenge(RuntimeError):
    """The server answered with a bot challenge; the install stops and nothing tries to get past it."""


class DownloadCapReached(RuntimeError):
    """The install would download more than `MAX_DOWNLOAD_BYTES`."""


def _gunzip(raw: bytes, limit: int) -> bytes:
    d = zlib.decompressobj(16 + zlib.MAX_WBITS)
    out = d.decompress(raw, limit + 1)
    if len(out) > limit or d.unconsumed_tail:
        raise ValueError("the response expands past the size limit")
    return out


class Client:
    """GET and POST against the MaveDB API (and the one NCBI file): gzip accepted, every byte counted against `cap`, a bot challenge stops the install,
    a failed request is tried `ATTEMPTS` times."""

    def __init__(self, cap: int = MAX_DOWNLOAD_BYTES, opener: Callable = urllib.request.urlopen, sleep: Callable = time.sleep):
        self.cap, self.bytes, self._open, self._sleep = cap, 0, opener, sleep

    def fetch(self, url: str, data: bytes | None = None) -> bytes:
        headers = {"Accept-Encoding": "gzip", "Accept": "application/json, text/csv;q=0.9, */*;q=0.5"}
        if data is not None:
            headers["Content-Type"] = "application/json"
        for attempt in range(1, ATTEMPTS + 1):
            req = urllib.request.Request(url, data=data, headers=headers, method="POST" if data is not None else "GET")
            try:
                with self._open(req, timeout=TIMEOUT) as r:
                    raw = r.read(self.cap - self.bytes + 1)
                    self.bytes += len(raw)
                    if self.bytes > self.cap:
                        raise DownloadCapReached(f"the install would download more than {self.cap / 1e6:.0f} MB")
                    if (r.headers.get("Content-Encoding") or "").lower() == "gzip":
                        return _gunzip(raw, MV.MAX_EXPANDED_BYTES)
                    return raw
            except urllib.error.HTTPError as e:
                hdrs = e.headers if e.headers is not None else {}
                if e.code == 403 and "challenge" in str(hdrs.get("cf-mitigated") or "").lower():
                    raise BotChallenge(url) from e
                if e.code in (429, 500, 502, 503, 504) and attempt < ATTEMPTS:
                    self._sleep(2 * attempt)
                    continue
                raise
            except (urllib.error.URLError, TimeoutError, ConnectionError):
                if attempt < ATTEMPTS:
                    self._sleep(2 * attempt)
                    continue
                raise
        raise OSError(f"no answer from {url}")

    def get_json(self, path: str, params: tuple = ()) -> object:
        return json.loads(self.fetch(_url(path, params)))

    def post_json(self, path: str, body: dict) -> object:
        return json.loads(self.fetch(_url(path), json.dumps(body).encode("utf-8")))

    def get_text(self, path: str, params: tuple = ()) -> str:
        return self.fetch(_url(path, params)).decode("utf-8")


def _url(path: str, params: tuple = ()) -> str:
    base = path if path.startswith("https://") else MV.API + path
    return base + ("?" + urllib.parse.urlencode(list(params)) if params else "")


def _urn_path(urn: str) -> str:
    if not re.fullmatch(r"urn:mavedb:\d{8}-[0-9a-z]+-\d+", urn):
        raise ValueError(f"not a score-set URN: {urn!r}")
    return urllib.parse.quote(urn, safe=":")


# ── 1. the genes the program reports on ──────────────────────────────────────────────────────────────────────────────────────────────────

def scope_genes() -> dict[str, list[str]]:
    """The genes the program reports on, by where it reports them. The pack is scoped to these, not to the whole database. `protein_display` is the genes of
    the gene-detection and urologic conditions: the only genes a protein-level score can be shown for (the one page that names a protein change)."""
    from pgx.core import GENES as PGX_CORE
    from pgx.drug_phenotypes import GENES as PGX_PHENOTYPES
    from pgx.extra_genes import GENES as PGX_EXTRA
    from risk import acmg_sf
    from risk import clinical_variants as CV
    panel = json.loads((ROOT / "data" / "gene_detection" / "genes.json").read_text(encoding="utf-8"))["genes"]
    cpic = json.loads((ROOT / "data" / "cpic_cc0" / "allele_definitions.json").read_text(encoding="utf-8"))["genes"]
    conditions = json.loads((ROOT / "data" / "gene_detection" / "conditions.json").read_text(encoding="utf-8"))["conditions"]
    return {
        "protein_display": sorted({g for c in conditions.values() for g in c.get("genes", ())}),
        "gene_detection": sorted(panel),
        "acmg_sf": sorted(acmg_sf.genes()),
        "clinvar_screen_maps": sorted(set(CV._XLINKED_GENES) | set(CV._RECESSIVE_CARRIER_GENES) | set(CV._CURATED_DOMINANT)),
        "pgx": sorted({g.split("*")[0] for g in PGX_CORE} | set(PGX_EXTRA) | set(PGX_PHENOTYPES) | set(cpic)),
    }


# ── 2. MANE Select accessions ────────────────────────────────────────────────────────────────────────────────────────────────────────────

MANE_COLUMNS = ("symbol", "RefSeq_nuc", "RefSeq_prot", "Ensembl_nuc", "Ensembl_prot", "MANE_status")


def parse_mane(data: bytes, genes) -> dict[str, dict]:
    """{GENE: {refseq_nuc, refseq_prot, ensembl_nuc, ensembl_prot}} of the MANE Select transcripts of `genes`, from the MANE summary (gzip bytes)."""
    text = _gunzip(data, MV.MAX_EXPANDED_BYTES).decode("utf-8")
    lines = text.replace("\r\n", "\n").split("\n")
    head = next((ln for ln in lines if ln.lstrip("#").startswith("NCBI_GeneID")), None)
    if head is None:
        raise ValueError("the MANE summary has no header line")
    cols = head.lstrip("#").split("\t")
    if [c for c in MANE_COLUMNS if c not in cols]:
        raise ValueError("the MANE summary lacks a column it needs")
    idx = {c: cols.index(c) for c in MANE_COLUMNS}
    wanted = {g.upper() for g in genes}
    out: dict[str, dict] = {}
    for ln in lines:
        if not ln or ln.startswith("#"):
            continue
        r = ln.split("\t")
        if len(r) < len(cols) or r[idx["MANE_status"]] != "MANE Select" or r[idx["symbol"]].upper() not in wanted:
            continue
        out[r[idx["symbol"]].upper()] = {"refseq_nuc": r[idx["RefSeq_nuc"]], "refseq_prot": r[idx["RefSeq_prot"]],
                                         "ensembl_nuc": r[idx["Ensembl_nuc"]], "ensembl_prot": r[idx["Ensembl_prot"]]}
    return out


def mane_select(genes, client: Client, log) -> tuple[dict, str]:
    """(the MANE Select accessions of `genes`, where they were read). The installed MANE evidence pack's file is read when it is installed; otherwise the
    same pinned file is downloaded and refused unless its SHA-256 is the pinned one."""
    import hashlib

    from core import evidence_packs as EP
    spec = EP.PACKS["mane"]
    if EP.record("mane") is not None:
        data = (EP.pack_dir("mane") / spec.stored).read_bytes()
        where = f"the installed MANE evidence pack ({spec.version})"
    else:
        log(f"    MANE Select accessions: downloading {spec.filename} ({spec.size:,} bytes, NCBI) ...")
        data = client.fetch(spec.url)
        got = hashlib.sha256(data).hexdigest()
        if got != spec.sha256:
            raise ValueError(f"{spec.filename} does not match its pin (SHA-256 {spec.sha256[:12]}..., got {got[:12]}...); the MANE release may have moved on")
        where = f"{spec.filename} from NCBI, SHA-256 checked against the pin ({spec.version})"
    return parse_mane(data, genes), where


# ── 3. discovery ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def target_names(names, genes) -> list[str]:
    """The scoped symbols, then every target name MaveDB lists that contains one of them as a word (a domain or a fragment of the gene, a lead only)."""
    wanted = {g.upper() for g in genes}
    extra = sorted(n for n in names if isinstance(n, str) and n.upper() not in wanted and set(re.split(r"[^A-Za-z0-9-]+", n.upper())) & wanted)
    return sorted(wanted) + extra


def discover(client: Client, genes, log) -> list[dict]:
    """Every published score set whose target is one of the scoped genes or names one, as MaveDB's search lists it (licenses included)."""
    targets = target_names(client.get_json("/target-genes/names"), genes)
    found: dict[str, dict] = {}
    offset = 0
    while True:
        page = client.post_json("/score-sets/search", {"targets": targets, "published": True, "offset": offset, "limit": SEARCH_PAGE})
        sets = page.get("scoreSets") or []
        for s in sets:
            found[s["urn"]] = s
        offset += SEARCH_PAGE
        if not sets or offset >= int(page.get("numScoreSets") or 0):
            break
    log(f"    {len(found)} published score sets name a scoped gene ({len(targets)} target names searched)")
    return [found[u] for u in sorted(found)]


# ── 4-6. fetch, check, distill, write ────────────────────────────────────────────────────────────────────────────────────────────────────

def build(dest: Path | None = None, *, client: Client | None = None, genes: dict[str, list[str]] | None = None, log: Callable = print,
          today: str | None = None) -> tuple[bool, str]:
    """Install the pack into `dest` (`reference/mavedb/` by default). Returns (installed, message). On any failure nothing is installed and any installed
    copy is kept."""
    dest = Path(dest) if dest is not None else MV.pack_dir()
    client = client or Client()
    today = today or time.strftime("%Y-%m-%d")
    stage = dest / ".incoming"
    shutil.rmtree(stage, ignore_errors=True)
    try:
        stage.mkdir(parents=True)
        scope = genes or scope_genes()
        all_genes = sorted({g.upper() for gs in scope.values() for g in gs})
        display = {g.upper() for g in scope.get("protein_display", ())}          # a protein-level score shows only for these genes; none given means none
        mane, mane_where = mane_select(all_genes, client, log)
        candidates = discover(client, all_genes, log)
        skipped: dict[str, list[str]] = {}
        license_of_skipped: dict[str, str] = {}
        refused_tables: dict[str, str] = {}
        no_rows: list[str] = []
        sets: dict[str, dict] = {}
        rows: list[tuple] = []
        totals: dict[str, int] = {}
        for short in candidates:
            urn = short["urn"]
            why = MV.set_refusal(short)
            if not why:
                full = client.get_json(f"/score-sets/{_urn_path(urn)}")          # the set's own record, read again right before its scores
                why = MV.set_refusal(full)
                if why == "license":
                    why = "license_changed"
                elif not why and full.get("mappingState") == "failed":
                    why = "mapping_failed"          # MaveDB could not map the set onto a reference sequence, so no row of it could be kept; its scores are not fetched
            # no page shows a protein change for this set's gene: only a nucleotide-level set (shown by exact allele) has a display path, and one row says which it is
            if not why and not MV.target_symbols(full) & display and not MV.is_nucleotide_table(
                    client.get_text(f"/score-sets/{_urn_path(urn)}/variants/data", (*SCORE_NAMESPACES, ("start", "0"), ("limit", "1")))):
                why = "no_display_path"
            if why:
                skipped.setdefault(why, []).append(urn)
                if why.startswith("license"):
                    license_of_skipped[urn] = str(((full if why == "license_changed" else short).get("license") or {}).get("shortName"))
                continue
            text = client.get_text(f"/score-sets/{_urn_path(urn)}/variants/data", SCORE_NAMESPACES)
            try:
                kept, stats = MV.distill_rows(urn, text, mane, expected_rows=full.get("numVariants"), protein_genes=display)
            except ValueError as e:
                refused_tables[urn] = str(e)
                continue
            for k, v in stats.items():
                totals[k] = totals.get(k, 0) + v
            if not kept:
                no_rows.append(urn)
                continue
            kind = "nucleotide" if any(r[1] == "g" for r in kept) else "protein"
            sets[urn] = MV.set_entry(full, retrieved=today, kind=kind, kept=len(kept), stats=stats)
            rows.extend(kept)
            log(f"    {urn} ({sets[urn]['license']['short']}): {len(kept):,} of {stats['rows']:,} scores kept")
        if not rows:
            return False, "no score set in scope kept a score that can be matched exactly; nothing was installed and any installed copy is kept"
        n_skipped_license = len(skipped.get("license", [])) + len(skipped.get("license_changed", []))
        fields = {
            "retrieved": today, "version": f"MaveDB API, score sets read {today}",
            "attribution": "MaveDB, https://www.mavedb.org, and the submitters of each score set (each set's license and publication are listed under `sets`)",
            "terms": "per score set: CC0 1.0 or CC BY 4.0 only (each set's license as read on the day of the install is under `sets`)",
            "source": {"api": MV.API, "endpoints": ["GET /target-genes/names", "POST /score-sets/search", "GET /score-sets/{urn}",
                                                    "GET /score-sets/{urn}/variants/data?namespaces=scores&namespaces=mavedb&drop_unused_hgvs_columns=true"],
                       "bytes_downloaded": client.bytes},
            "scope": {"rule": "the gene-detection panel, the ACMG SF list and the ClinVar screen's other gene maps, and the pharmacogenetic genes; "
                              "protein-level scores only for the genes of the gene-detection and urologic conditions (`protein_display`), the only genes a page shows a protein change for",
                      "genes": scope, "n_genes": len(all_genes)},
            "mane": {"release": mane_where, "genes": {g: mane[g] for g in sorted(mane)}, "not_in_mane": sorted(set(all_genes) - set(mane))},
            "sets": sets,
            "counts": {"found": len(candidates), "kept": len(sets), "skipped": {k: sorted(v) for k, v in sorted(skipped.items())},
                       "skipped_by_license": n_skipped_license, "license_of_skipped": dict(sorted(license_of_skipped.items())),
                       "no_score_kept": sorted(no_rows), "table_refused": dict(sorted(refused_tables.items())), "rows": dict(sorted(totals.items()))},
        }
        MV.write_pack(stage, rows, fields)
        dest.mkdir(parents=True, exist_ok=True)
        (dest / MV.RECORD_NAME).unlink(missing_ok=True)          # an old record never describes the new table, even for a moment
        (stage / MV.TABLE_NAME).replace(dest / MV.TABLE_NAME)
        (stage / MV.RECORD_NAME).replace(dest / MV.RECORD_NAME)
        MV.clear_cache()
        return True, (f"installed {len(rows):,} scores from {len(sets)} score sets ({len(candidates)} found for {len(all_genes)} genes; "
                      f"{n_skipped_license} skipped for their license, {sum(len(v) for k, v in skipped.items() if not k.startswith('license'))} for another reason, "
                      f"{len(no_rows)} kept no score that can be matched exactly; {client.bytes / 1e6:.1f} MB downloaded)")
    except BotChallenge as e:
        return False, (f"MaveDB answered {e} with a bot challenge (HTTP 403, cf-mitigated: challenge); the installer does not try to get past one. "
                       "Nothing was installed and any installed copy is kept.")
    except DownloadCapReached as e:
        return False, f"{e}; nothing was installed and any installed copy is kept"
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError, urllib.error.URLError, EOFError, gzip.BadGzipFile, io.UnsupportedOperation) as e:
        return False, f"the MaveDB pack could not be built ({type(e).__name__}: {e}); nothing was installed and any installed copy is kept"
    finally:
        shutil.rmtree(stage, ignore_errors=True)


def main(argv=None) -> int:
    """`python -m tools.builders.build_mavedb_pack [--out DIR]`: the same install `python setup.py --mavedb` runs, into `DIR` (default reference/mavedb)."""
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=None, help="the pack folder (default: reference/mavedb under the setup home)")
    args = ap.parse_args(argv)
    ok, msg = build(Path(args.out) if args.out else None)
    print(msg)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
