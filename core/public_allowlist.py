# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The only way a run may leave PERSONAL_LOCAL: a public-data allowlist.

Release gate, 2026-09-26: "Cloud eligibility should require something
equivalent to PUBLIC_DATA_CONFIRMED = true. Anything else: DENY CLOUD
ACCESS. Do not depend solely on filenames or operator memory." And, same
day: "Require source provenance and reject unknown/private-looking paths
even if someone manually adds a hash."

A run may use a cloud model only when EVERY file it reads passes every one
of these, checked in this order:

  1. the path (as given and as resolved) does not look like a personal
     location -- refused before the file is opened, whatever its hash;
  2. the resolved file lies inside a DECLARED public-data root: a directory
     named in the allowlist's `public_roots` that carries a
     `.genomelens_public_root` marker naming the sources it holds. A file
     anywhere else is refused before it is opened, so a personal file is
     never even hashed by this check;
  3. its SHA-256 is listed, in exactly one entry, with
       public_data_confirmed: true   (the JSON boolean, nothing else)
       source: one of APPROVED_SOURCES, and one the root declares
       source_url: https, on that source's own host and path
       basis: how the public status was established
       size_bytes: when recorded, equal to the file's size.

Free-text health context (medications, drugs) cannot be hashed, and a file
argument this module does not know about cannot be checked, so either one
denies. Anything missing, unknown, ambiguous or unlisted DENIES, and the
process stays PERSONAL_LOCAL, where `core.privacy_mode.enforce_inference_
allowed` refuses a cloud model at the transport.

Allowlist format (JSON):

    {"public_roots": ["/abs/dir/holding/public/files"],
     "entries": [{"sha256": "...", "sample_id": "hu024168",
                  "source": "PGP-HMS",
                  "source_url": "https://my.pgp-hms.org/user_file/download/3891",
                  "basis": "listed on https://my.pgp-hms.org/public_genetic_data",
                  "size_bytes": 678393856,
                  "public_data_confirmed": true}]}

The allowlist is written by a provenance step that verified each file
against its public source; the batch runner only reads it.
"""
from __future__ import annotations

import hashlib
import json
import os
import pathlib
import re
from urllib.parse import urlparse

#: Each approved public source and the URL prefixes its files are served
#: from. A source_url elsewhere is refused: a hash says the bytes are the
#: listed file, the URL says where the public copy lives.
SOURCE_URL_PREFIXES: dict[str, tuple[str, ...]] = {
    "PGP-HMS": ("https://my.pgp-hms.org/",),
    "1000G": ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/",
              "https://ftp-trace.ncbi.nih.gov/1000genomes/",
              "https://ftp.ncbi.nlm.nih.gov/1000genomes/"),
    "GIAB": ("https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/",
             "https://ftp.ncbi.nlm.nih.gov/ReferenceSamples/giab/"),
    "PLATINUM": ("https://platinum-genomes.s3.eu-central-1.amazonaws.com/",
                 "https://s3.eu-central-1.amazonaws.com/platinum-genomes/"),
    "SYNTHETIC": ("synthetic://",),
}
APPROVED_SOURCES = frozenset(SOURCE_URL_PREFIXES)

ROOT_MARKER = ".genomelens_public_root"

#: Path fragments that suggest a personal location or a consumer DNA / lab
#: export. Refused regardless of the hash (defense in depth; never the only
#: control -- the declared-root rule is the positive one).
PRIVATE_PATH_MARKERS = re.compile(
    r"(?i)(^|/)(desktop|downloads|documents|icloud|mobile documents)(/|$)"
    r"|personal|my[_ -]?(genome|dna|labs?|bloodwork|wgs)|bloodwork"
    r"|23andme|ancestry(dna)?|health[_ -]?records|sequencing[_.-]?com"
    r"|tellme|nebula|dante[_ -]?labs|lab[_ -]?results|mychart|labcorp"
    r"|quest[_ -]?diagnostics")

#: File-valued CLI arguments this gate knows how to check. Any other
#: argument whose value names an existing file denies (a new input nobody
#: taught the gate about is exactly the one it must not wave through).
FILE_ARGS = ("dna_file", "bam", "reference", "callable_regions", "compare",
             "compare_genome", "bloodwork")
#: Personal health context given as text. It cannot be hashed, so a cloud
#: run refuses it rather than trusting that it is scenario data.
#: `ancestry` (self-reported, read by the allergy section to say whether evidence was gathered in the person's ancestry group) is personal context too
FREE_TEXT_HEALTH_ARGS = ("medications", "current_drugs", "planned_drugs", "ancestry", "already_known")
#: Typed body measurements (they dose the vitamin D supplement card). Numbers, but the same kind of personal context: they cannot be
#: verified as a public sample's, so a cloud run refuses them too.
NUMERIC_HEALTH_ARGS = ("weight_kg", "height_cm")
_NOT_INPUTS = frozenset({"output"})

_SHA = re.compile(r"^[0-9a-f]{64}$")


def sha256_of(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _int(v):
    try:
        return int(v)
    except (TypeError, ValueError):
        return None


def _looks_personal(path: str) -> bool:
    return bool(PRIVATE_PATH_MARKERS.search(str(path)))


def url_matches_source(source: str, url: str) -> bool:
    """True only for a URL under one of the source's own prefixes, compared
    parsed (scheme, exact host, no userinfo, path prefix) so that
    `https://my.pgp-hms.org.evil.example/` or `https://x@evil/` cannot pass."""
    prefixes = SOURCE_URL_PREFIXES.get(source) or ()
    if not isinstance(url, str) or not url:
        return False
    if source == "SYNTHETIC":
        return url.startswith("synthetic://") and len(url) > len("synthetic://")
    try:
        u = urlparse(url)
        port = u.port
    except ValueError:
        return False
    if u.scheme != "https" or u.username or u.password or not u.hostname:
        return False
    for pre in prefixes:
        p = urlparse(pre)
        if u.hostname == p.hostname and port in (None, 443) \
                and u.path.startswith(p.path):
            return True
    return False


def load_doc(path: str | None) -> dict:
    if not path or not os.path.isfile(path):
        return {}
    try:
        doc = json.loads(pathlib.Path(path).read_text())
    except (OSError, ValueError):
        return {}
    return doc if isinstance(doc, dict) else {}


def _entries(doc: dict) -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = {}
    for e in doc.get("entries") or ():
        if isinstance(e, dict) and e.get("sha256"):
            out.setdefault(str(e["sha256"]).lower(), []).append(e)
    return out


def load(path: str | None) -> dict:
    """sha256 -> entry. `check` uses `_entries`, which also refuses a hash
    listed twice with different provenance."""
    return {k: v[0] for k, v in _entries(load_doc(path)).items()}


def _roots(doc: dict) -> tuple[list[tuple[str, frozenset]], list[str]]:
    """Declared public roots that are valid, and why the others are not."""
    ok, bad = [], []
    home = os.path.realpath(os.path.expanduser("~"))
    for r in doc.get("public_roots") or ():
        if not isinstance(r, str) or not r:
            bad.append(f"{r!r}: not a path")
            continue
        rp = os.path.realpath(r)
        if _looks_personal(r) or _looks_personal(rp):
            bad.append(f"{os.path.basename(rp)}: a personal-looking location "
                       "cannot be a public-data root")
            continue
        if rp in ("/", home) or len(pathlib.Path(rp).parts) < 3:
            bad.append(f"{rp}: too broad to be a public-data root")
            continue
        try:
            m = json.loads(pathlib.Path(rp, ROOT_MARKER).read_text())
            srcs = frozenset(s for s in (m.get("sources") or ())
                             if s in APPROVED_SOURCES)
        except (OSError, ValueError, AttributeError):
            bad.append(f"{os.path.basename(rp)}: no {ROOT_MARKER} marker")
            continue
        if not srcs:
            bad.append(f"{os.path.basename(rp)}: marker names no approved source")
            continue
        ok.append((rp, srcs))
    return ok, bad


def _root_of(real: str, roots) -> tuple[str, frozenset] | None:
    for rp, srcs in roots:
        try:
            if os.path.commonpath([real, rp]) == rp:
                return rp, srcs
        except ValueError:
            continue
    return None


def check(inputs: list[str], allowlist_path: str | None) -> tuple[bool, str]:
    """(allowed, reason). Allowed only if every input passes every rule."""
    if not allowlist_path:
        return False, "no public-data allowlist given"
    doc = load_doc(allowlist_path)
    table = _entries(doc)
    if not table:
        return False, "public-data allowlist missing, unreadable or empty"
    roots, bad_roots = _roots(doc)
    if not roots:
        return False, ("no valid public-data root declared"
                       + (f" ({'; '.join(bad_roots)})" if bad_roots else ""))
    if not inputs:
        return False, "no input to check"
    for p in inputs:
        name = os.path.basename(str(p))
        if not p or not os.path.exists(p):
            return False, f"input not found: {name}"
        real = os.path.realpath(p)
        # 1. personal-looking location: refused before the file is opened
        if _looks_personal(p) or _looks_personal(real):
            return False, (f"{name} sits in a location that looks personal; "
                           "refused whatever its hash")
        if not os.path.isfile(real):
            return False, f"{name} is not a regular file"
        # 2. positive rule: inside a declared public-data root
        hit = _root_of(real, roots)
        if hit is None:
            return False, (f"{name} is not inside a declared public-data "
                           "root; refused before it was opened")
        root, root_sources = hit
        # 3. provenance of these exact bytes. When every entry records its
        # size, a file of no listed size is refused without being read.
        sizes = [e.get("size_bytes") for v in table.values() for e in v]
        if sizes and None not in sizes and \
                os.path.getsize(real) not in {_int(s) for s in sizes}:
            return False, f"{name} is not on the public-data allowlist"
        rows = table.get(sha256_of(real))
        if not rows:
            return False, f"{name} is not on the public-data allowlist"
        if len({json.dumps(r, sort_keys=True) for r in rows}) > 1:
            return False, (f"{name}: its hash is listed more than once with "
                           "different provenance")
        e = rows[0]
        if not _SHA.match(str(e.get("sha256", "")).lower()):
            return False, f"{name}: malformed sha256 in its entry"
        if e.get("public_data_confirmed") is not True:
            return False, f"{name}: public_data_confirmed is not true"
        src = e.get("source")
        if src not in APPROVED_SOURCES:
            return False, (f"{name}: source {src!r} is not an approved public "
                           "source")
        if src not in root_sources:
            return False, (f"{name}: source {src} is not one the public-data "
                           f"root {os.path.basename(root)} declares")
        if not e.get("source_url"):
            return False, f"{name}: no source URL recorded"
        if not url_matches_source(src, e.get("source_url")):
            return False, (f"{name}: source URL is not on {src}'s own host "
                           "and path")
        if not str(e.get("basis") or "").strip():
            return False, f"{name}: no basis recorded for its public status"
        if not str(e.get("sample_id") or "").strip():
            return False, f"{name}: no sample_id recorded"
        if e.get("size_bytes") is not None and \
                _int(e["size_bytes"]) != os.path.getsize(real):
            return False, f"{name}: size differs from the verified public copy"
    return True, "every input is on the public-data allowlist"


def inputs_from_args(args) -> tuple[list[str], list[str]]:
    """(file inputs to check, reasons to deny outright) for a parsed CLI.

    Every known file argument is collected; free-text health context and
    any unrecognized argument that names an existing file deny."""
    v = dict(args) if isinstance(args, dict) else vars(args)
    files = [v[k] for k in FILE_ARGS if v.get(k)]
    deny = [f"--{k.replace('_', '-')} is free-text health context, which "
            "cannot be verified as public" for k in FREE_TEXT_HEALTH_ARGS
            if v.get(k)]
    deny += [f"--{k.replace('_', '-')} is personal health context, which "
             "cannot be verified as public" for k in NUMERIC_HEALTH_ARGS
             if v.get(k) is not None]
    for k, val in v.items():
        if k in FILE_ARGS or k in _NOT_INPUTS or not isinstance(val, str):
            continue
        if val and os.path.isfile(val):
            deny.append(f"--{k.replace('_', '-')} names a file this gate "
                        "cannot check")
    return files, deny


def activate(inputs: list[str], allowlist_path: str | None, log=print,
             deny: list[str] | None = None):
    """Switch the process to PUBLIC_BENCHMARK only if nothing denies and
    `check` passes; else leave it in PERSONAL_LOCAL. Returns the mode."""
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    if deny:
        log(f"  Cloud inference NOT permitted: {deny[0]}. Staying local-only.")
        return active_mode()
    ok, why = check(inputs, allowlist_path)
    if ok:
        mode = set_active_mode(ExecutionMode.PUBLIC_BENCHMARK)
        log(f"  Public data confirmed ({why}): cloud inference permitted.")
        return mode
    log(f"  Cloud inference NOT permitted: {why}. Staying local-only.")
    return active_mode()
