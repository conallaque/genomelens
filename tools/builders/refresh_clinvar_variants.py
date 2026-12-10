#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Refresh data/clinvar_named_variants.tsv from ClinVar.

WHY THIS EXISTS. data/dbsnp_alleles.tsv answers "what letters exist at this
position"; it cannot answer "which of those letters is the variant we named".
At a multiallelic site those are different questions, and the gap between them
is where this repository's worst defect lives. rs28940579 (MEFV 16:3243310)
has REF A and ALTs C, G and T, and all three are real, registered, clinically
described substitutions of the same codon:

    A>G  = c.2177T>C = p.Val726Ala = VID 2540      Pathogenic/Likely pathogenic
    A>C  = c.2177T>G = p.Val726Gly = VID 2011491   Uncertain significance
    A>T  = c.2177T>A = p.Val726Asp = VID 2637664   Uncertain significance

The registry labeled its row "V726A" and stored allele 'C'. Both values are
individually defensible -- 'C' is a genuine ALT at a genuine position in the
right codon of the right gene -- so every internal audit passed. The screen
was for p.Val726Gly, a variant of uncertain significance, reported under the
name of a pathogenic one. A strand check cannot see this; the allele is on the
correct strand. An allele-membership check cannot see it either; the allele is
in dbSNP's ALT set. Only a table that carries the clinical meaning of EACH ALT
separately can, which is what this builds.

    python tools/refresh_clinvar_variants.py
    python tools/refresh_clinvar_variants.py --cache .cache/clinvar   # re-runnable offline

ONE ROW PER (rsID, ALT), never one per rsID. The sibling ALTs are the entire
point: collapsing a site to its "best" record reintroduces the bug, because
the row that gets kept is the pathogenic one and the letter the repository
actually screens for is one of the others.

WHERE REF/ALT COME FROM -- read before touching this file. NOT from
`variation_loc`'s `ref`/`alt`: esummary returns those as empty strings for
every record seen, SNV and indel alike, so a pipeline built on them yields a
table of blanks that looks like a network problem. The genomic alleles come
from `variation_set[i].canonical_spdi` (`ACC:0-BASED-POS:REF:ALT`), and
`pos_grch38_1based` is always `spdi_pos + 1`, the same convention
data/dbsnp_alleles.tsv is built on. That is what makes ALT matching between
the two tables EXACT rather than fuzzy, even for indels: rs113993960's
`NC_000007.14:117559590:TCTT:T` lands on dbSNP's `117559591 TCTT>T` on the
nose. `variation_loc.start` is used only as an independent check, and it does
disagree -- rs80357906 (a duplication) reports start 43057062 against SPDI's
43057063, because ClinVar anchors duplications differently. A disagreement is
recorded in `note`; the emitted position never comes from `variation_loc`.

WHY EVERY RECORD IS RE-VALIDATED AGAINST ITS dbSNP XREF. `esearch term=rsNNNN`
is free-text search, not a keyed lookup: it can return a co-located variant,
or a record that merely cites the rsID. Every candidate must carry
`variation_xrefs` with `db_source == "dbSNP"` and a matching `db_id` or it is
discarded and counted. Trusting the search term here would attach a real
classification from the right gene to the wrong allele -- the failure this
file exists to prevent, arrived at from the other direction.

WHY HAPLOTYPE RECORDS ARE REFUSED. A record whose `variation_set` holds more
than one allele is classified as a COMBINATION. VCV000634837 is CFTR
`c.[1521_1523delCTT;3080T>C]`: its Pathogenic call describes the pair, not
F508del alone. Borrowing it for the single ALT would be right by luck here
(VCV000007105 classifies F508del alone as Pathogenic too) and wrong in
general, so the test is structural -- `len(variation_set) == 1` -- and an ALT
whose only record is a haplotype gets empty clinical fields and a note naming
the VID. `obj_type` is deliberately not used for this: it is a free-form label
('Haplotype', 'Duplication', 'Deletion', 'single nucleotide variant'), and an
allowlist of it would go stale silently.

CLASSIFICATION IS GERMLINE ONLY. `germline_classification.description`, never
`oncogenicity_classification` or `clinical_impact_classification`. When the
germline block is empty the field stays empty and the note says which other
blocks were populated. Substituting a somatic classification into a carrier
table is the same class of error as the allele mix-up above: a plausible value
in the right-looking column, describing a different thing.

MOLECULAR CONSEQUENCE AND STRAND ARE DERIVED, NOT COPIED. ClinVar's own
`molecular_consequence_list` is multi-valued across transcripts -- rs28940579
is `['missense variant', '3 prime UTR variant']` -- so it cannot fill a single
column; it is used as a cross-check and a disagreement goes in `note`. Strand
is inferred by comparing the HGVS c. substitution against the genomic REF>ALT:
plus if they agree, minus if the genomic pair is the complement of the coding
pair. BOTH ref and alt must agree, which removes the ambiguity that checking
the ALT alone would leave at A<>T and C<>G sites. When neither reading holds,
or when the HGVS c. carries no bases to compare (`c.5266dup`, bare `c.123del`),
the field is left EMPTY with the reason in `note`. It is never forced: a
guessed strand is indistinguishable from a known one once written down.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.refresh_clinvar_variants` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.refresh_clinvar_variants"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "refresh_clinvar_variants", _sys.modules[__name__])
import argparse, csv, json, re, sys, time, urllib.error, urllib.parse, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ALLELES = ROOT / "data" / "dbsnp_alleles.tsv"
OUT = ROOT / "data" / "clinvar_named_variants.tsv"
ESEARCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
           "?db=clinvar&retmode=json&retmax=200&term=")
ESUMMARY = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            "?db=clinvar&retmode=json&id=")
ESUMMARY_SNP = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
                "?db=snp&retmode=json&id=")
BATCH = 50                                  # esummary ids per call
SLEEP = 0.4                                 # NCBI asks for <=3 req/sec
RETRIES = 3

COLUMNS = ["rsid", "chrom", "pos_grch38_1based", "ref", "alt",
           "clinvar_variation_id", "gene", "gene_strand", "transcript",
           "hgvs_c", "hgvs_p", "molecular_consequence",
           "clinical_classification", "clinical_name", "n_alts_at_site",
           "note"]
NO_SEQ = "-"                                # empty SPDI ref (ins) or alt (del)
RSID = re.compile(r"rs\d+\Z")               # anchored: a header row is not a variant

# Disease-category keywords for scope criterion (c). EXACTLY the seven the
# task specifies -- "Diabetes", "Iron Metabolism", "Inflammation" and the rest
# are deliberately out, so widening the scope is a visible edit here rather
# than a silent drift in what "clinically meaningful" means.
DISEASE_KEYWORDS = ("Hereditary", "Cancer", "Cardiovascular", "Drug Metabolism",
                    "Blood Clotting", "Neurological", "Immune")

# Criterion (d): named high-risk rows, in scope regardless of the other tests.
HIGH_RISK = ("rs1800546", "rs63750449", "rs80357906", "rs80338686",
             "rs121912747", "rs28940579", "rs61752717")

ACC_CHROM = {f"NC_{n:06d}": str(n) for n in range(1, 23)} | {
    "NC_000023": "X", "NC_000024": "Y", "NC_012920": "MT"}

COMPLEMENT = str.maketrans("ACGTacgt", "TGCATGCA")

AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Sec": "U", "Pyl": "O", "Asx": "B", "Glx": "Z",
    "Xaa": "X", "Ter": "X"}                 # Ter -> X: legacy nonsense is R1443X

# ── Title parsing ───────────────────────────────────────────────────────────
# NM_000243.3(MEFV):c.2177T>C (p.Val726Ala). Every part is optional in the
# wild: NR_ transcripts carry `n.`, some titles are bare `NC_...:g.`, some
# carry no protein change, and a compound haplotype is `c.[a;b]`. An
# unparseable title must yield empty fields and a note, never an exception.
TITLE = re.compile(
    r"^(?P<transcript>[A-Za-z]{2}_[\d.]+)?"
    r"(?:\((?P<gene>[^)]+)\))?"
    r"(?::(?P<kind>[cgnmpr])\.(?P<hgvs>[^ ]+))?"
    r"(?:\s+\((?P<prot>p\.[^)]+)\))?")
HGVS_SNV = re.compile(r"([ACGT])>([ACGT])\Z")
HGVS_DEL_BASES = re.compile(r"del([ACGT]+)\Z")
HGVS_INTRON = re.compile(r"\A[*-]?\d+([+-])(\d+)")
PROT_SUB = re.compile(r"\Ap\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|\*|=)\Z")
# `delins` MUST precede `del`, or p.Ala1345_Ala1346delinsPhe reads as a plain
# deletion and gets shortened to "A1345del" -- a name for a different variant.
PROT_EVENT = re.compile(r"\Ap\.([A-Z][a-z]{2})(\d+)(?P<range>_[A-Za-z]{3}\d+)?"
                        r"(delins|del|dup|ins|fs|ext)")

# Hard self-check. The rs28940579 site is the worked example the whole table
# exists to encode, so a mismatch is a non-zero exit rather than a warning.
# CAVEAT: `classification` is the one field here that can legitimately change
# -- ClinVar reclassifies. A failure on classification alone means re-verify
# the expectation against ClinVar, not that the pipeline broke. A failure on
# the VID, the ALT, the HGVS or the strand means the pipeline broke.
VERIFY = {
    ("rs28940579", "G"): ("2540", "c.2177T>C", "p.Val726Ala", "V726A", "-",
                          "missense", "Pathogenic/Likely pathogenic"),
    ("rs28940579", "C"): ("2011491", "c.2177T>G", "p.Val726Gly", "V726G", "-",
                          "missense", "Uncertain significance"),
    ("rs28940579", "T"): ("2637664", "c.2177T>A", "p.Val726Asp", "V726D", "-",
                          "missense", "Uncertain significance"),
}


def norm_chrom(value: str) -> str:
    """Compare chromosomes across files that spell them differently."""
    v = str(value or "").strip()
    if v.lower().startswith("chr"):
        v = v[3:]
    v = v.upper()
    return {"23": "X", "24": "Y", "M": "MT", "25": "MT", "26": "MT"}.get(v, v)


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


# ── Scope ───────────────────────────────────────────────────────────────────
def in_scope_rsids() -> dict[str, set[str]]:
    """rsID -> the scope criteria that pulled it in, for the summary breakdown.

    Deliberately NARROWER than refresh_dbsnp_alleles.claimed_rsids(): that one
    takes every rsID the repository asserts an allele for, including wellness
    and trait SNPs where picking the wrong sibling ALT costs a paragraph of
    lifestyle advice. Here a wrong ALT costs a carrier result, so the scope is
    the clinically meaningful subset and the ClinVar traffic goes with it.
    """
    sys.path.insert(0, str(ROOT))
    out: dict[str, set[str]] = {}

    def add(rsid, criterion):
        if RSID.fullmatch(str(rsid or "")):
            out.setdefault(rsid, set()).add(criterion)

    from risk.carrier import CARRIER_VARIANTS
    for e in CARRIER_VARIANTS:
        add(e.get("rsid"), "a")             # screened carrier panel

    for parts in _tsv_rows(ROOT / "data" / "carrier_coordinates.tsv"):
        if parts and RSID.fullmatch(parts[0].strip()):
            add(parts[0].strip(), "b")      # has a callable coordinate

    db = json.loads((ROOT / "data" / "snp_database.json").read_text())
    for rsid, rec in db.items():
        if not isinstance(rec, dict) or rec.get("significance") != "high":
            continue
        if any(k in str(rec.get("category") or "") for k in DISEASE_KEYWORDS):
            add(rsid, "c")                  # high significance, disease category

    for rsid in HIGH_RISK:
        add(rsid, "d")
    return out


def _tsv_rows(path: Path) -> list[list[str]]:
    """Rows of a repo TSV, `#` comments and blank lines dropped."""
    if not path.exists():
        return []
    return list(csv.reader(
        (ln for ln in path.read_text().splitlines()
         if ln.strip() and not ln.startswith("#")), delimiter="\t"))


def dbsnp_alleles() -> dict[str, dict]:
    """rsID -> row of data/dbsnp_alleles.tsv. The ALT enumeration to fill in."""
    if not ALLELES.exists():
        sys.exit(f"missing {ALLELES.relative_to(ROOT)}; "
                 "run tools/refresh_dbsnp_alleles.py first")
    with ALLELES.open() as fh:
        return {r["rsid"]: r for r in csv.DictReader(fh, delimiter="\t")}


# ── Network ─────────────────────────────────────────────────────────────────
def _get(url: str, what: str) -> dict | None:
    """One eutils call, retried on transient failure. None if it never came."""
    for attempt in range(RETRIES):
        try:
            with urllib.request.urlopen(url, timeout=60) as fh:
                return json.load(fh)
        except (urllib.error.URLError, urllib.error.HTTPError, OSError,
                ValueError) as exc:
            if attempt == RETRIES - 1:
                print(f"  {what} failed: {exc}", file=sys.stderr)
                return None
            time.sleep(2 ** (attempt + 1))
    return None


def esearch(rsid: str, cache: Path | None) -> tuple[list[str] | None, str]:
    """ClinVar uids for one rsID, plus a reason when there are none.

    None (not []) means the call never succeeded, which must not be recorded
    as "ClinVar has no record": an unreachable rsID and an absent one need
    opposite follow-up, and only one of them is a repository defect.
    """
    hit = _cache_read(cache, f"esearch_{rsid}")
    payload = hit if hit is not None else _get(
        ESEARCH + urllib.parse.quote(rsid), f"esearch {rsid}")
    if payload is None:
        return None, "esearch unreachable after retries"
    if hit is None:
        _cache_write(cache, f"esearch_{rsid}", payload)
    res = payload.get("esearchresult") or {}
    if res.get("ERROR"):
        return None, f"esearch error: {res['ERROR']}"
    uids = [u for u in (res.get("idlist") or []) if str(u).isdigit()]
    if not uids:
        return [], "no ClinVar record matches this rsID"
    return uids, ""


def diagnose_absent(rsid: str, cache: Path | None) -> tuple[str, str]:
    """(successor rsID, reason) when ClinVar's esearch returns nothing.

    "No ClinVar record" has two very different causes and the audit must tell
    them apart. rs121912747 is the case that forced this: dbSNP merged it into
    rs121912745 in build 136 (2012), ClinVar indexes the successor, and so a
    lookup by the retired rsID returns zero hits for a site that in fact holds
    THREE pathogenic-range siblings (SLC4A1 p.Arg589Cys / Gly / Ser). Reported
    as a plain absence, that site looks safe and is not.

    A merge is authoritative -- dbSNP names the successor -- so it is followed,
    and every row so obtained says so in `note`. Genuine absence is separated
    from it by asking whether dbSNP itself records any ClinVar significance for
    the rsID: significance present but ClinVar empty is an index discrepancy
    worth a human look, not a quiet blank.
    """
    hit = _cache_read(cache, f"snp_{rsid}")
    payload = hit if hit is not None else _get(
        ESUMMARY_SNP + rsid[2:], f"dbSNP esummary {rsid}")
    if payload is None:
        return "", "no ClinVar record; dbSNP cross-check unreachable"
    if hit is None:
        _cache_write(cache, f"snp_{rsid}", payload)
    recs = _harvest(payload.get("result") or {})
    rec = next(iter(recs.values()), {})
    if not rec or rec.get("error"):
        return "", "no ClinVar record; dbSNP has no docsum for this rsID either"
    snp_id = str(rec.get("snp_id") or "")
    sig = str(rec.get("clinical_significance") or "").strip()
    if snp_id and snp_id != rsid[2:]:
        return (f"rs{snp_id}",
                f"{rsid} was MERGED into rs{snp_id}; ClinVar indexes the "
                f"successor, so a lookup by {rsid} alone returns nothing")
    if sig:
        return "", ("no ClinVar record under this rsID, yet dbSNP reports "
                    f"ClinVar significance {sig!r} for it -- index "
                    "discrepancy, needs a human look")
    return "", ("no ClinVar record; dbSNP reports no ClinVar clinical "
                "significance for this rsID either (consistent absence)")


def esummary(uids: list[str], cache: Path | None) -> dict[str, dict]:
    """uid -> docsum, batched. A dead batch is retried one uid at a time.

    Dropping the whole batch on the first exception -- which the model script
    does -- turns one network blip into 50 variants indistinguishable from 50
    that ClinVar has no record of, and which of those it was is the useful
    half of the answer.
    """
    got: dict[str, dict] = {}
    for i in range(0, len(uids), BATCH):
        chunk = uids[i:i + BATCH]
        payload = _fetch_summaries(chunk, cache)
        if payload is None:
            print(f"  esummary batch at {i} unreachable; retrying individually",
                  file=sys.stderr)
            for uid in chunk:
                single = _fetch_summaries([uid], cache)
                if single:
                    got.update(_harvest(single))
                time.sleep(SLEEP)
        else:
            got.update(_harvest(payload))
        time.sleep(SLEEP)
    return got


def _fetch_summaries(uids: list[str], cache: Path | None) -> dict | None:
    key = "esummary_" + "_".join(uids)
    hit = _cache_read(cache, key)
    if hit is not None:
        return hit.get("result")
    payload = _get(ESUMMARY + ",".join(uids), f"esummary {len(uids)} uid(s)")
    if payload is None:
        return None
    _cache_write(cache, key, payload)
    return payload.get("result")


def _harvest(result: dict) -> dict[str, dict]:
    return {k: v for k, v in result.items()
            if k != "uids" and isinstance(v, dict)}


def _cache_read(cache: Path | None, key: str) -> dict | None:
    """Raw eutils JSON, so a re-run costs nothing and works offline.

    Keyed on the request, not on today's date: refreshing intentionally means
    deleting the cache directory, so an unattended re-run can never silently
    reclassify a variant.
    """
    if cache is None:
        return None
    path = cache / f"{key[:120]}.json"
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text())
    except ValueError:
        return None                         # truncated write; refetch


def _cache_write(cache: Path | None, key: str, payload: dict) -> None:
    if cache is None:
        return
    cache.mkdir(parents=True, exist_ok=True)
    (cache / f"{key[:120]}.json").write_text(json.dumps(payload))


# ── Parsing and derivation ──────────────────────────────────────────────────
def parse_title(title: str) -> dict[str, str]:
    """`NM_000243.3(MEFV):c.2177T>C (p.Val726Ala)` -> its parts.

    `hgvs_c` holds ONLY transcript-oriented HGVS (`c.` or `n.`). A genome-
    oriented `g.`/`m.` term goes to `hgvs_g` instead and is kept out of the
    strand test: `NC_000016.10:g.3243310A>G` agrees with the genomic A>G by
    construction, so feeding it to gene_strand() would report '+' for every
    such record, including minus-strand genes.
    """
    m = TITLE.match(str(title or "").strip())
    blank = {"transcript": "", "gene": "", "hgvs_c": "", "hgvs_g": "",
             "hgvs_p": ""}
    if not m:
        return blank
    kind, hgvs = m.group("kind") or "", m.group("hgvs") or ""
    prot = m.group("prot") or ""
    # `p.` as the primary term (a protein-only title) is not a coding change.
    if kind == "p" and not prot:
        prot, hgvs, kind = f"p.{hgvs}", "", ""
    term = f"{kind}.{hgvs}" if kind and hgvs else ""
    return blank | {"transcript": m.group("transcript") or "",
                    "gene": (m.group("gene") or "").strip(),
                    "hgvs_c": term if kind in ("c", "n") else "",
                    "hgvs_g": term if kind not in ("c", "n", "") else "",
                    "hgvs_p": prot}


def legacy_name(hgvs_p: str) -> str:
    """p.Val726Ala -> V726A, p.Gln1756fs -> Q1756fs, p.Arg1443Ter -> R1443X.

    The repository's display names are in this legacy shorthand, so this is
    the column a label-vs-allele audit can actually join on.
    """
    p = str(hgvs_p or "").strip().rstrip(")")
    m = PROT_SUB.match(p)
    if m:
        first, num, second = m.groups()
        if second == "=":                   # synonymous: p.Val726= -> V726=
            return f"{AA3.get(first, first)}{num}="
        if second == "*":
            second = "Ter"
        return f"{AA3.get(first, first)}{num}{AA3.get(second, second)}"
    m = PROT_EVENT.match(p)
    if m:
        if m.group("range"):
            # A multi-residue event has no single-position legacy spelling.
            # "A1345delins" would read as a one-codon change; leave it empty
            # and let hgvs_p carry the truth.
            return ""
        first, num, event = m.group(1), m.group(2), m.group(4)
        return f"{AA3.get(first, first)}{num}{event}"
    return ""


def consequence(hgvs_c: str, hgvs_p: str, ref: str, alt: str) -> tuple[str, str]:
    """Molecular consequence plus a note when it had to be left open.

    Derived here rather than copied from ClinVar's `molecular_consequence_list`,
    which reports every transcript's view at once and so cannot fill one cell.
    Splice is called ONLY from a +/-1 or +/-2 intronic offset; a wider offset
    is `intronic`, because "splice" carries a pathogenicity prior that a
    variant 30 bases into an intron has not earned.
    """
    p = str(hgvs_p or "").strip().rstrip(")")
    body = str(hgvs_c or "").split(".", 1)[-1] if hgvs_c else ""
    intron = HGVS_INTRON.match(body)
    if intron and int(intron.group(2)) in (1, 2):
        return "splice", ""
    if p:
        if "fs" in p:
            return "frameshift", ""
        if p.endswith(("Ter", "*")):
            return "nonsense", ""
        if p.endswith("=") or "p.=" in p:
            return "synonymous", ""
        if any(k in p for k in ("delins", "del", "dup", "ins")):
            return "inframe indel", ""      # a p. change without fs is in-frame
        if PROT_SUB.match(p):
            return "missense", ""
        if p in ("p.?", "p.(?)"):
            return "", "HGVS p. is p.? (consequence not asserted by ClinVar)"
        return "", f"unrecognized HGVS p. form {p!r}"
    if intron:
        return "intronic", ""
    if body.startswith("*"):
        return "3 prime UTR", ""
    if body.startswith("-"):
        return "5 prime UTR", ""
    r = "" if ref in ("", NO_SEQ) else ref
    a = "" if alt in ("", NO_SEQ) else alt
    delta = len(a) - len(r)
    if delta and delta % 3 == 0:
        return "inframe indel", "no HGVS p. in title; inferred from length change"
    if delta:
        return "frameshift", "no HGVS p. in title; inferred from length change"
    return "", "no HGVS p. in title and no length change to infer from"


def gene_strand(hgvs_c: str, ref: str, alt: str) -> tuple[str, str]:
    """'+' / '-' / '' by comparing the coding change against the genomic one.

    Both REF and ALT must agree under one reading. Testing the ALT alone would
    leave A<>T and C<>G substitutions ambiguous, which is precisely the class
    of site where a strand mistake is invisible.
    """
    body = str(hgvs_c or "").split(".", 1)[-1] if hgvs_c else ""
    g_ref = "" if ref in ("", NO_SEQ) else ref
    g_alt = "" if alt in ("", NO_SEQ) else alt

    snv = HGVS_SNV.search(body)
    if snv and len(g_ref) == 1 and len(g_alt) == 1:
        c_ref, c_alt = snv.groups()
        if (c_ref, c_alt) == (g_ref, g_alt):
            return "+", ""
        if (c_ref.translate(COMPLEMENT), c_alt.translate(COMPLEMENT)) == (g_ref, g_alt):
            return "-", ""
        return "", (f"coding {c_ref}>{c_alt} is neither the genomic "
                    f"{g_ref}>{g_alt} nor its complement")
    if snv:
        return "", (f"coding change {snv.group(0)} is a substitution but the "
                    f"genomic allele is {g_ref or NO_SEQ}>{g_alt or NO_SEQ}")

    # A deletion that spells its bases can still be oriented.
    dele = HGVS_DEL_BASES.search(body)
    if dele and g_ref.startswith(g_alt) and len(g_ref) > len(g_alt):
        c_del, g_del = dele.group(1), g_ref[len(g_alt):]
        if c_del == g_del:
            return "+", ""
        if revcomp(c_del) == g_del:
            return "-", ""
        return "", (f"coding deletes {c_del} but the genomic allele deletes "
                    f"{g_del}, neither equal nor reverse-complement")
    if not body:
        return "", "no HGVS c. in the ClinVar title to compare against"
    return "", (f"HGVS c. {hgvs_c!r} carries no ref/alt bases to orient "
                "(dup, or del without bases)")


# ── Record -> allele ────────────────────────────────────────────────────────
def spdi(text: str) -> tuple[str, int, str, str] | None:
    """`ACC:0-BASED-POS:REF:ALT` -> (acc, 1-based pos, ref, alt)."""
    parts = str(text or "").split(":")
    if len(parts) != 4 or not parts[1].isdigit():
        return None
    acc, pos, ref, alt = parts
    return acc, int(pos) + 1, ref or NO_SEQ, alt or NO_SEQ


def alleles_from_record(rsid: str, uid: str, rec: dict,
                        accept: set[str]) -> tuple[list[dict], str]:
    """One esummary docsum -> at most one allele, or a reason for refusing it.

    `accept` is the set of bare dbSNP ids whose records may be attached to
    `rsid` -- normally just its own, plus the successor when a merge was
    followed.
    """
    vsets = rec.get("variation_set") or []
    if not vsets:
        # CYP2C19*3/*17 and friends: a Diplotype or star-allele record, whose
        # "drug response" call describes a genotype pair, not one ALT.
        return [], (f"VID {uid}: no variation_set in the docsum "
                    f"(obj_type={rec.get('obj_type') or '?'!s}, "
                    f"title={rec.get('title') or '?'!s}); not a single allele")

    # dbSNP xref check, before anything is believed. esearch is free text.
    xrefs = {str(x.get("db_id")) for vs in vsets
             for x in (vs.get("variation_xrefs") or [])
             if str(x.get("db_source") or "").lower() == "dbsnp"}
    if not xrefs & accept:
        return [], (f"VID {uid}: no dbSNP xref for {rsid} "
                    f"(record cites {sorted(xrefs) or 'no rsID'}); "
                    "returned by free-text esearch, discarded")

    if len(vsets) > 1:
        names = "; ".join(str(v.get("variation_name") or "?") for v in vsets)
        return [], (f"VID {uid}: haplotype/compound record of {len(vsets)} "
                    f"alleles ({names}) -- its classification describes the "
                    "combination, not this ALT alone")

    vs = vsets[0]
    title = rec.get("title") or vs.get("variation_name") or ""
    parsed = parse_title(title)
    notes: list[str] = []

    loc = [pl for pl in (vs.get("variation_loc") or [])
           if str(pl.get("assembly_name") or "") == "GRCh38"]
    current = [pl for pl in loc if str(pl.get("status") or "") == "current"]
    use = (current or loc or [{}])[0]
    if len(current or loc) > 1:
        notes.append(f"{len(current or loc)} GRCh38 variation_loc entries; "
                     f"used chr {use.get('chr')}")

    parts = spdi(vs.get("canonical_spdi"))
    if parts is None:
        return [], (f"VID {uid}: no parseable canonical_spdi "
                    f"({vs.get('canonical_spdi')!r}); cannot place an ALT")
    acc, pos, ref, alt = parts
    chrom = ACC_CHROM.get(acc.split(".")[0], "")
    if not chrom:
        return [], (f"VID {uid}: canonical_spdi accession {acc} is not a "
                    "primary GRCh38 chromosome")
    if alt == ref:
        # ClinVar carries records for the REFERENCE allele too (rs6025 has
        # VID 226007, NC_000001.11:169549810:C:C, p.Arg534=). It is not an ALT
        # and must not become a row: admitted once, it appears in this table as
        # a sibling of the real ALTs and its benign-looking call sits next to
        # them in the hazard list, which is worse than omitting it.
        return [], (f"VID {uid}: ClinVar reference-allele record "
                    f"({acc}:{pos - 1}:{ref}:{alt}, "
                    f"{parse_title(rec.get('title') or '')['hgvs_p'] or 'no p.'}"
                    "); describes the wild type, not an ALT")
    if use.get("chr") and norm_chrom(use["chr"]) != norm_chrom(chrom):
        notes.append(f"variation_loc chr={use['chr']} but SPDI {acc} "
                     f"maps to {chrom}")
    start = str(use.get("start") or "")
    if start.isdigit() and int(start) != pos:
        # Expected for duplications -- ClinVar anchors them one base earlier,
        # which is why the emitted position always comes from SPDI.
        notes.append(f"variation_loc start {start} != spdi+1 {pos} "
                     f"(variant_type={vs.get('variant_type') or '?'})")

    germline = rec.get("germline_classification") or {}
    classification = str(germline.get("description") or "").strip()
    if not classification:
        other = [k for k in ("oncogenicity_classification",
                             "clinical_impact_classification")
                 if str((rec.get(k) or {}).get("description") or "").strip()]
        notes.append("germline_classification is empty"
                     + (f"; {'/'.join(other)} populated but NOT substituted"
                        if other else ""))

    cons, cons_note = consequence(parsed["hgvs_c"], parsed["hgvs_p"], ref, alt)
    if cons_note:
        notes.append(cons_note)
    theirs = [str(c) for c in (rec.get("molecular_consequence_list") or [])]
    if cons and theirs and not any(cons.split()[0] in c for c in theirs):
        notes.append(f"derived consequence {cons!r} not among ClinVar's "
                     f"{theirs} (per-transcript; advisory)")

    strand, strand_note = gene_strand(parsed["hgvs_c"], ref, alt)
    if strand_note:
        notes.append("gene_strand undetermined: " + strand_note)
    if parsed["hgvs_g"]:
        notes.append(f"title carries genome-oriented {parsed['hgvs_g']} rather "
                     "than a c./n. term; not usable for strand inference")

    gene = parsed["gene"] or ",".join(
        str(g.get("symbol") or "") for g in (rec.get("genes") or [])
        if g.get("symbol"))
    name = legacy_name(parsed["hgvs_p"])
    if not name and parsed["hgvs_p"]:
        notes.append(f"no legacy short name derivable from {parsed['hgvs_p']!r}")
    if not title:
        notes.append(f"VID {uid}: docsum carries no title to parse")

    return [{"chrom": chrom, "pos_grch38_1based": pos, "ref": ref, "alt": alt,
             "clinvar_variation_id": uid, "gene": gene, "gene_strand": strand,
             "transcript": parsed["transcript"], "hgvs_c": parsed["hgvs_c"],
             "hgvs_p": parsed["hgvs_p"], "molecular_consequence": cons,
             "clinical_classification": classification, "clinical_name": name,
             "note": "; ".join(notes)}], ""


# ── Assembly ────────────────────────────────────────────────────────────────
def build(scope: dict[str, set[str]], known: dict[str, dict],
          cache: Path | None) -> tuple[list[dict], dict]:
    """One row per (rsID, ALT), plus the diagnostics the summary is built from."""
    diag: dict = {"unresolved": {}, "refused": {}, "extra": [], "collisions": [],
                  "coord_disagree": [], "no_search": {}, "merged": {}}
    rows: list[dict] = []

    print(f"esearch: {len(scope)} rsIDs")
    hits: dict[str, list[str]] = {}
    accept: dict[str, set[str]] = {}
    for n, rsid in enumerate(sorted(scope), 1):
        accept[rsid] = {rsid[2:]}
        uids, why = esearch(rsid, cache)
        if uids is None:
            diag["no_search"][rsid] = why
        elif not uids:
            successor, why = diagnose_absent(rsid, cache)
            if successor:                   # follow the merge, and say so
                accept[rsid].add(successor[2:])
                diag["merged"][rsid] = (successor, why)
                more, why2 = esearch(successor, cache)
                if more:
                    hits[rsid] = more
                else:
                    diag["unresolved"][rsid] = (
                        f"{why}; and {successor} has no ClinVar record either"
                        if why2 else why)
                time.sleep(SLEEP)
            else:
                diag["unresolved"][rsid] = why
        else:
            hits[rsid] = uids
        if n % 25 == 0:
            print(f"  {n}/{len(scope)}")
        time.sleep(SLEEP)

    every = sorted({u for uids in hits.values() for u in uids}, key=int)
    print(f"esummary: {len(every)} distinct ClinVar uids")
    records = esummary(every, cache)
    missing = [u for u in every if u not in records]
    if missing:
        print(f"  {len(missing)} uid(s) returned no docsum: "
              f"{', '.join(missing[:10])}", file=sys.stderr)

    for rsid in sorted(scope):
        row = known.get(rsid) or {}
        site_chrom, site_pos = row.get("chrom", ""), row.get("pos_grch38_1based", "")
        site_ref = row.get("ref", "")
        site_alts = [a for a in str(row.get("alts") or "").split(",") if a]
        n_alts = row.get("n_alts", "") or len(site_alts)

        by_alt: dict[str, list[dict]] = {}
        refused: list[str] = []
        for uid in hits.get(rsid, []):
            rec = records.get(uid)
            if rec is None:
                refused.append(f"VID {uid}: no docsum returned by esummary")
                continue
            if rec.get("error"):
                refused.append(f"VID {uid}: esummary error {rec['error']!r}")
                continue
            got, why = alleles_from_record(rsid, uid, rec, accept[rsid])
            if why:
                refused.append(why)
            for allele in got:
                if rsid in diag["merged"]:
                    successor, _ = diag["merged"][rsid]
                    allele["note"] = "; ".join(x for x in (
                        f"record found under {successor}, into which {rsid} "
                        "was merged in dbSNP; classification is the "
                        "successor's", allele["note"]) if x)
                same_site = (norm_chrom(allele["chrom"]) == norm_chrom(site_chrom)
                             and str(allele["pos_grch38_1based"]) == str(site_pos)
                             and allele["ref"] == site_ref)
                if same_site and allele["alt"] in site_alts:
                    by_alt.setdefault(allele["alt"], []).append(allele)
                else:
                    allele["_why"] = (
                        "matches no ALT in data/dbsnp_alleles.tsv "
                        f"({site_chrom}:{site_pos} {site_ref}>"
                        f"{','.join(site_alts) or '-'}); coordinates and "
                        "clinical fields below are ClinVar's own")
                    diag["extra"].append((rsid, allele))
                    if not same_site:
                        diag["coord_disagree"].append((rsid, allele, dict(row)))
        if refused:
            diag["refused"][rsid] = refused

        for alt in site_alts:
            found = sorted(by_alt.get(alt, []), key=lambda a: (
                not a["clinical_classification"], int(a["clinvar_variation_id"])))
            base = {"rsid": rsid, "chrom": site_chrom,
                    "pos_grch38_1based": site_pos, "ref": site_ref, "alt": alt,
                    "n_alts_at_site": n_alts}
            if not found:
                why = "; ".join(refused) if refused else \
                    "no ClinVar record for this ALT at this position"
                rows.append(dict.fromkeys(COLUMNS, "") | base | {
                    "note": "no ClinVar record for this ALT. " + why})
                continue
            chosen, *rest = found
            notes = [chosen["note"]] if chosen["note"] else []
            if rest:
                others = ", ".join(
                    f"VID {o['clinvar_variation_id']}"
                    f"={o['clinical_classification'] or 'unclassified'}"
                    for o in rest)
                notes.append(f"{len(found)} ClinVar records for this ALT; "
                             f"also {others}")
                diag["collisions"].append((rsid, alt, found))
            rows.append(dict.fromkeys(COLUMNS, "") | base | {
                k: v for k, v in chosen.items()
                if k in COLUMNS and k not in base} | {"note": "; ".join(notes)})

    # ClinVar alleles that matched no dbSNP ALT: emitted last, never dropped.
    for rsid, allele in diag["extra"]:
        rows.append(dict.fromkeys(COLUMNS, "") | {
            k: v for k, v in allele.items() if k in COLUMNS} | {
            "rsid": rsid,
            "n_alts_at_site": (known.get(rsid) or {}).get("n_alts", ""),
            "note": "; ".join(x for x in (allele["_why"], allele["note"]) if x)})
    return rows, diag


def self_check(rows: list[dict]) -> list[str]:
    """Reproduce the rs28940579 worked example, or refuse to be trusted."""
    got = {(r["rsid"], r["alt"]): r for r in rows}
    bad = []
    for key, want in VERIFY.items():
        r = got.get(key)
        if r is None:
            bad.append(f"{key}: no row emitted")
            continue
        have = (r["clinvar_variation_id"], r["hgvs_c"], r["hgvs_p"],
                r["clinical_name"], r["gene_strand"],
                r["molecular_consequence"], r["clinical_classification"])
        if have != want:
            fields = ("variation_id", "hgvs_c", "hgvs_p", "clinical_name",
                      "gene_strand", "consequence", "classification")
            bad += [f"{key} {f}: expected {w!r}, got {h!r}"
                    for f, w, h in zip(fields, want, have, strict=True)
                    if w != h]
    return bad


def record_release() -> None:
    """Say which release of ClinVar the table just written reflects: NCBI's own build and last-update time for the ClinVar database, read now (`tools/builders/table_release.py`; it writes
    `data/identifier_table_releases.json` and the matching block of `data/PROVENANCE.md`). The table itself is not touched."""
    sys.path.insert(0, str(ROOT))
    from tools.builders import table_release
    release, basis = table_release.ncbi_release("clinvar")
    table_release.record("data/clinvar_named_variants.tsv", release, basis, builder="tools/builders/refresh_clinvar_variants.py")
    print(f"release of the source: {release}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--cache", type=Path, default=None, metavar="DIR",
                    help="store raw eutils JSON here; a re-run then needs no "
                         "network. Delete the directory to force a refresh.")
    args = ap.parse_args()

    scope = in_scope_rsids()
    known = dbsnp_alleles()
    breakdown = {c: sum(1 for v in scope.values() if c in v) for c in "abcd"}
    print(f"scope: {len(scope)} rsIDs "
          f"(a={breakdown['a']} carrier.py, b={breakdown['b']} coords, "
          f"c={breakdown['c']} snp_database high+disease, "
          f"d={breakdown['d']} named high-risk)")
    absent = sorted(r for r in scope if r not in known)
    if absent:
        print(f"  WARNING {len(absent)} in-scope rsID(s) absent from "
              f"{ALLELES.relative_to(ROOT)}: {', '.join(absent[:10])}")

    rows, diag = build(scope, known, args.cache)

    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    record_release()

    classified = [r for r in rows if r["clinvar_variation_id"]]
    resolved = sorted({r["rsid"] for r in classified})
    print(f"wrote {OUT.relative_to(ROOT)}: {len(rows)} rows "
          f"({len(classified)} with a ClinVar record)")
    print(f"  rsIDs resolved   {len(resolved)} of {len(scope)}")
    print(f"  unresolved       {len(diag['unresolved'])}")
    print(f"  esearch failures {len(diag['no_search'])}")
    print(f"  refused records  {sum(len(v) for v in diag['refused'].values())}")
    print(f"  ClinVar-only ALTs {len(diag['extra'])}")
    print(f"  coordinate disagreements {len(diag['coord_disagree'])}")

    # Only rows whose ALT is genuinely in dbSNP's set at the site can be
    # siblings of each other. Rows appended from ClinVar that matched no dbSNP
    # ALT are excluded structurally rather than by trusting that none exist.
    multi = {}
    for r in classified:
        alts = str((known.get(r["rsid"]) or {}).get("alts") or "").split(",")
        if r["clinical_classification"] and r["alt"] in alts:
            multi.setdefault(r["rsid"], []).append(r)
    hazards = {k: v for k, v in multi.items() if len(v) > 1}
    print(f"  SIBLING-ALT HAZARDS {len(hazards)} multiallelic site(s) with "
          "more than one classified ALT")
    for rsid, group in sorted(hazards.items()):
        print(f"    {rsid}: " + " | ".join(
            f"{g['alt']}={g['clinical_name'] or g['hgvs_p'] or '?'} "
            f"[{g['clinical_classification']}]" for g in group))

    nostrand = [r for r in classified if not r["gene_strand"]]
    print(f"  gene_strand undetermined {len(nostrand)} row(s)")

    bad = self_check(rows)
    print("rs28940579 worked-example self-check: "
          + ("PASS" if not bad else "FAIL"))
    for b in bad:
        print(f"  {b}", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
