# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Repository-wide audit of stored allele definitions against GRCh38.

THE DEFECT CLASS THIS CLOSES. Genotypes reaching this codebase come from a VCF
and are therefore in GRCh38 plus-reference orientation. Several stored
"risk"/"pathogenic" alleles were instead written in transcript orientation,
which is the complement for a minus-strand gene. Dosage is then computed by
counting that letter inside a two-character genotype, so the error does not
fail loudly:

  * complement stored, and the true ALT never appears  -> a real carrier reads
    as a screened negative (MEFV V726A on the public genome: a clean
    heterozygous A>G call reported as negative, because the panel searched
    for 'C');
  * at a MULTIALLELIC site the complement is often a REGISTERED sibling ALT,
    so the row silently screens for a DIFFERENT variant with a different
    ClinVar record and a different classification (MEFV 'C' = V726Gly, an
    uncertain-significance variant, under a row labeled V726Ala);
  * worst, when the stored allele equals the GRCh38 REFERENCE base, a
    homozygous-reference genotype counts TWO copies and reports as AFFECTED.
    That manufactures a disease claim out of an unremarkable genome.

`ALLELE_EQUALS_REF` is therefore ranked above everything else here. It is the
only finding that can invent a positive rather than hide one.

Ground truth is dbSNP, cached to data/dbsnp_alleles.tsv by
tools/refresh_dbsnp_alleles.py so this audit runs offline in the test suite.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DBSNP_TABLE = ROOT / "data" / "dbsnp_alleles.tsv"

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

# Values that are deliberately not a base. They are checked for *legitimacy*
# (below) rather than compared against the assembly.
SENTINELS = {"INS", "DEL", "I", "D", "INDEL", "UNRESOLVED", "", "-", "NONE"}

# Severity order. Lower sorts first.
SEVERITY = {
    "ALLELE_EQUALS_REF": 0,        # can manufacture a false affected call
    "SIBLING_ALT": 1,              # screens for a different variant entirely
    "WRONG_ORIENTATION": 2,        # complement stored; real carriers missed
    "NOT_A_REGISTERED_ALLELE": 3,  # matches nothing dbSNP knows
    "SOURCE_DISAGREEMENT": 4,      # two tables, two answers
    "MULTIALLELIC_UNVERIFIED": 5,  # needs per-ALT protein confirmation
    "UNRESOLVED_IN_DBSNP": 6,      # no ground truth available
    # NOT a contradiction -- an explicit statement that this audit's method
    # (base identity) cannot adjudicate this row. Sorted last so it never
    # displaces a real conflict, and deliberately NOT critical: an unverified
    # indel is a gap to close, not an allele known to be wrong.
    "INDEL_REPRESENTATION_NOT_COMPARED": 7,
}


@dataclass(frozen=True)
class Truth:
    """One rsID as dbSNP reports it, in GRCh38 plus orientation."""
    rsid: str
    chrom: str
    pos: int
    ref: str
    alts: tuple[str, ...]

    @property
    def multiallelic(self) -> bool:
        return len(self.alts) > 1


@dataclass
class Finding:
    kind: str
    rsid: str
    source: str
    field: str
    stored: str
    detail: str
    suggested: str = ""

    @property
    def severity(self) -> int:
        return SEVERITY.get(self.kind, 99)

    def __str__(self) -> str:
        s = f"[{self.kind}] {self.rsid} {self.source}.{self.field}={self.stored!r}: {self.detail}"
        if self.suggested:
            s += f" -> expected {self.suggested!r}"
        return s


class TruthUnavailable(RuntimeError):
    """The ground-truth cache is missing or unusable.

    Raised rather than returning an empty dict. An empty dict makes `audit()`
    emit only UNRESOLVED_IN_DBSNP and `critical()` return [], so a test
    asserting "no critical findings" PASSES on a checkout where the cache was
    never built. A guard that silently reports all-clear when it cannot see is
    worse than no guard, and this module exists to catch exactly that class of
    quiet failure.
    """


def load_truth(path: Path | str | None = None,
               required: bool = True) -> dict[str, Truth]:
    """dbSNP ground truth in GRCh38 plus orientation.

    Raises :class:`TruthUnavailable` when the cache is missing, unless the
    caller explicitly opts out with ``required=False``.
    """
    p = Path(path) if path else DBSNP_TABLE
    if not p.exists():
        if required:
            raise TruthUnavailable(
                f"{p} does not exist; run tools/refresh_dbsnp_alleles.py. "
                f"Refusing to report an all-clear without ground truth.")
        return {}
    out: dict[str, Truth] = {}
    lines = p.read_text().splitlines()
    if not lines:
        if required:
            raise TruthUnavailable(f"{p} is empty")
        return {}
    header = [h.strip() for h in lines[0].split("\t")]
    idx = {h: i for i, h in enumerate(header)}
    need = ("rsid", "chrom", "pos_grch38_1based", "ref", "alts")
    if not all(n in idx for n in need):
        if required:
            raise TruthUnavailable(
                f"{p} is missing required columns {need}; header was {header}")
        return {}
    for line in lines[1:]:
        if not line.strip():
            continue
        c = line.split("\t")
        try:
            rsid = c[idx["rsid"]].strip()
            chrom = c[idx["chrom"]].strip()
            pos = c[idx["pos_grch38_1based"]].strip()
            ref = c[idx["ref"]].strip().upper()
            alts = tuple(a.strip().upper()
                         for a in c[idx["alts"]].split(",") if a.strip())
        except IndexError:
            continue
        if not (rsid and chrom and pos.isdigit() and ref):
            continue          # unresolved row; recorded, not usable as truth
        out[rsid] = Truth(rsid, chrom, int(pos), ref, alts)
    if required and not out:
        raise TruthUnavailable(
            f"{p} parsed but yielded no usable rows; refusing to report an "
            f"all-clear without ground truth")
    return out


# ── the stored definitions, gathered from every source ──────────────────────

@dataclass
class StoredAllele:
    rsid: str
    source: str
    field: str
    value: str
    label: str = ""
    extra: dict = field(default_factory=dict)


def collect_stored() -> list[StoredAllele]:
    """Every clinically meaningful allele this repository asserts.

    Deliberately does not deduplicate: two sources holding different values
    for one rsID is itself a finding, and merging them here would hide it.
    """
    import json
    import sys
    sys.path.insert(0, str(ROOT))
    out: list[StoredAllele] = []

    # data/snp_database.json — risk_allele feeds analyze.py's dosage count,
    # which is the path that can produce an affected claim.
    try:
        db = json.loads((ROOT / "data" / "snp_database.json").read_text())
        for rsid, rec in db.items():
            if not (isinstance(rec, dict) and str(rsid).startswith("rs")):
                continue
            lbl = f"{rec.get('gene','')} {rec.get('name','')}".strip()
            if rec.get("risk_allele"):
                out.append(StoredAllele(rsid, "snp_database", "risk_allele",
                                        str(rec["risk_allele"]).upper(), lbl))
            if rec.get("normal_allele"):
                out.append(StoredAllele(rsid, "snp_database", "normal_allele",
                                        str(rec["normal_allele"]).upper(), lbl))
    except (OSError, ValueError):
        pass

    # risk/carrier.py — pathogenic_allele feeds carrier/affected verdicts.
    try:
        from core.carrier_variants import CARRIER_VARIANTS
        for e in CARRIER_VARIANTS:
            rsid = str(e.get("rsid", ""))
            if not rsid.startswith("rs"):
                continue
            out.append(StoredAllele(
                rsid, "carrier", "pathogenic_allele",
                str(e.get("pathogenic_allele", "")).upper(),
                f"{e.get('gene','')} {e.get('variant','')}".strip(),
                {"gene_strand": e.get("gene_strand", "")}))
    except ImportError:
        pass

    # core/snp_registry.py — derived is the registry's plus-strand invariant.
    try:
        from core.snp_registry import SNPS
        for rsid, rec in SNPS.items():
            d = getattr(rec, "derived", None)
            if d:
                out.append(StoredAllele(rsid, "registry", "derived",
                                        str(d).upper(),
                                        getattr(rec, "gene", "") or ""))
    except ImportError:
        pass

    # data/carrier_coordinates.tsv — already REF-verified, so it doubles as a
    # cross-check on the others.
    try:
        for line in (ROOT / "data" / "carrier_coordinates.tsv").read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            c = line.split("\t")
            if len(c) >= 5 and c[2].isdigit():
                out.append(StoredAllele(c[0], "carrier_coordinates", "alt",
                                        c[4].strip().upper(),
                                        c[6] if len(c) > 6 else "",
                                        {"ref": c[3].strip().upper(),
                                         "chrom": c[1], "pos": int(c[2])}))
    except (OSError, ValueError):
        pass
    return out


# ── the audit ────────────────────────────────────────────────────────────────

def audit(stored: list[StoredAllele] | None = None,
          truth: dict[str, Truth] | None = None) -> list[Finding]:
    """Compare every stored allele against dbSNP, most severe finding first."""
    stored = collect_stored() if stored is None else stored
    truth = load_truth() if truth is None else truth
    findings: list[Finding] = []

    for s in stored:
        # `normal_allele` is contractually the plus-strand REF, so it is
        # checked against REF rather than against the ALT set.
        expect_ref = (s.field == "normal_allele")
        t = truth.get(s.rsid)
        if t is None:
            findings.append(Finding("UNRESOLVED_IN_DBSNP", s.rsid, s.source,
                                    s.field, s.value,
                                    "no dbSNP ground truth cached for this rsID"))
            continue
        v = s.value.upper()
        if v in SENTINELS:
            continue                      # not a base; nothing to orient
        # ── indels are not bases, and their representation is not unique ──
        # This repository stores the left-aligned minimal VCF form; dbSNP's
        # SPDI gives a different but equivalent spelling of the same event --
        # BRCA1 185delAG is ACT>A here and CTCT>CT there, one two-base
        # deletion written two ways. Neither is wrong.
        #
        # Routing on `len(value) == 1` cannot see that. A left-aligned
        # deletion's ALT is a SINGLE CHARACTER -- the anchor base -- so it
        # enters the substitution path, gets compared against dbSNP's base
        # alleles, and a correct row is reported NOT_A_REGISTERED_ALLELE.
        # Meanwhile a multi-base indel allele (T>TG) falls through the branch
        # below and is silently skipped. So indel rows were being judged by
        # their spelling: some unchecked, some wrongly failed.
        #
        # Route on the ROW instead. Comparing indel representations properly
        # needs trim-and-left-align equivalence against the assembly, which
        # this audit does not do -- so say so with a finding rather than
        # continuing silently and letting a reader assume it was verified.
        stored_ref = str(s.extra.get("ref", "") or "").upper()
        if stored_ref and len(stored_ref) != len(v):
            findings.append(Finding(
                "INDEL_REPRESENTATION_NOT_COMPARED", s.rsid, s.source, s.field,
                v,
                f"{s.label}: stored {stored_ref}>{v} is an indel; dbSNP has "
                f"{t.ref}>{'/'.join(t.alts)}. Equivalent indels can be spelled "
                f"differently, and this audit compares base identity, not "
                f"normalized indel equivalence -- so this row is NOT verified "
                f"either way"))
            continue

        if len(v) != 1 or v not in COMPLEMENT:
            # A multi-base value at a site dbSNP calls a substitution.
            if len(t.ref) == 1 and all(len(a) == 1 for a in t.alts):
                findings.append(Finding(
                    "NOT_A_REGISTERED_ALLELE", s.rsid, s.source, s.field, v,
                    f"multi-base value at a substitution site "
                    f"(dbSNP {t.ref}>{'/'.join(t.alts)})"))
            continue

        if expect_ref:
            if v != t.ref:
                comp = COMPLEMENT[v]
                kind = ("WRONG_ORIENTATION" if comp == t.ref
                        else "NOT_A_REGISTERED_ALLELE")
                findings.append(Finding(
                    kind, s.rsid, s.source, s.field, v,
                    f"{s.label}: normal_allele must be the plus-strand REF; "
                    f"dbSNP REF is {t.ref}"
                    + (" (stored value is its complement)"
                       if comp == t.ref else ""),
                    t.ref))
            continue

        # ── the ALT-side checks, most dangerous first ──
        if v == t.ref:
            findings.append(Finding(
                "ALLELE_EQUALS_REF", s.rsid, s.source, s.field, v,
                f"{s.label}: stored allele IS the GRCh38 reference base, so a "
                f"homozygous-reference genotype counts two copies and reports "
                f"as affected"
                + (f"; dbSNP ALTs are {'/'.join(t.alts)}" if t.alts else ""),
                "/".join(t.alts)))
            continue
        if v in t.alts:
            if t.multiallelic:
                findings.append(Finding(
                    "MULTIALLELIC_UNVERIFIED", s.rsid, s.source, s.field, v,
                    f"{s.label}: site has {len(t.alts)} registered ALTs "
                    f"({'/'.join(t.alts)}); each is a different substitution "
                    f"with its own clinical meaning, so this row needs "
                    f"per-ALT protein confirmation"))
            continue
        comp = COMPLEMENT[v]
        if comp in t.alts:
            kind = "SIBLING_ALT" if t.multiallelic else "WRONG_ORIENTATION"
            detail = (f"{s.label}: stored value is not a registered ALT, but "
                      f"its complement {comp} is")
            if t.multiallelic:
                detail += (f"; and this site is multiallelic "
                           f"({'/'.join(t.alts)}), so a transcript-oriented "
                           f"letter can land on a real sibling variant")
            findings.append(Finding(kind, s.rsid, s.source, s.field, v,
                                    detail, comp))
            continue
        findings.append(Finding(
            "NOT_A_REGISTERED_ALLELE", s.rsid, s.source, s.field, v,
            f"{s.label}: neither {v} nor its complement {comp} is a registered "
            f"ALT (dbSNP {t.ref}>{'/'.join(t.alts) or '?'})"))

    findings.extend(_source_disagreements(stored))
    findings.sort(key=lambda f: (f.severity, f.rsid, f.source))
    return findings


def _source_disagreements(stored: list[StoredAllele]) -> list[Finding]:
    """Two tables asserting different pathogenic alleles for one rsID.

    The CFTR defect survived two correction passes because a third table still
    disagreed, so disagreement is treated as a finding in its own right rather
    than something to resolve by picking a winner.
    """
    by_rsid: dict[str, dict[str, str]] = {}
    for s in stored:
        if s.field in ("risk_allele", "pathogenic_allele", "alt", "derived"):
            v = s.value.upper()
            if v and v not in SENTINELS and len(v) == 1:
                by_rsid.setdefault(s.rsid, {})[s.source] = v
    out = []
    for rsid, m in by_rsid.items():
        if len(set(m.values())) > 1:
            out.append(Finding(
                "SOURCE_DISAGREEMENT", rsid, "+".join(sorted(m)), "alt",
                "/".join(f"{k}={v}" for k, v in sorted(m.items())),
                "sources disagree on the pathogenic/effect allele"))
    return out


def critical(findings: list[Finding]) -> list[Finding]:
    """Findings that can manufacture a positive rather than hide one."""
    return [f for f in findings
            if f.kind in ("ALLELE_EQUALS_REF", "SIBLING_ALT")]


def summarize(findings: list[Finding]) -> dict[str, int]:
    out: dict[str, int] = {}
    for f in findings:
        out[f.kind] = out.get(f.kind, 0) + 1
    return out
