# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Couple carrier screen from two whole-genome VCFs. PUBLIC OR SYNTHETIC ONLY.

    python -m tools.couple_screen A.vcf.gz B.vcf.gz --build grch38 \
        [--child C.vcf.gz] [--callable-a A.bed --callable-b B.bed --callable-child C.bed] \
        [--trust-build] [--out DIR]

THE BUILD. `--build` names the build of every file (grch37/hg19/b37 or grch38/hg38) and picks the ClinVar table the variants are looked up in. Each file's own build is read from its header
and checked against it: a file on the other build, two files on different builds, or a header that does not say (unless --trust-build) is REFUSED with the reason, exit 2, nothing printed or
written, because a lookup in the wrong build's table matches nothing and reads as a clean 'no carriers' (ledger E-945). A run that fell back to the committed sample subset of ClinVar says
so in its limitations and on stderr.

For each partner: every ClinVar pathogenic / likely-pathogenic variant (>= 1
review star, exact allele) in a gene on the recessive / X-linked carrier panel
(data/econ/carrier_frequency_gnomad4.json) or the repository's recessive list.

  * a gene where BOTH partners carry a P/LP variant: the chance the child
    inherits a P/LP allele from each (a transmission fact: 1 in 4 for two
    heterozygotes, 1 in 2 if one partner is homozygous). It is an AFFECTED-
    child probability only when variant-level mechanism records (--mechanisms)
    show that every allele involved causes the SAME recessive disease; a
    shared gene alone never is (project, release pass 3, 2026-09-28: a VWF
    type 2B allele beside a type 2N allele, a benign biochemical genotype or
    a pseudogene-confounded call is not a 25% affected-child risk). Two
    heterozygous variants in one partner with unknown phase are
    PHASE_UNRESOLVED, and no probability is given;
  * a gene only one partner carries: the other partner screened negative
    here, so the residual risk is P(carrier | negative) / 4 with
    P(carrier | negative) = p (1 - d) / (1 - p d), p the gnomAD v4
    heterozygote frequency and d the genome's detection sensitivity for that
    gene's variants (unknown for this callset: shown at 90% and 99%);
  * X-linked genes: a carrier mother passes the variant to half her sons;
    reported only when chrX was sequenced.

WHAT THIS IS NOT. A clean screen is not "risk free": new mutations, genes and
variant classes not screened (large deletions, repeat expansions, SMN1 copy
number), variants of uncertain significance and regions outside the callset
all remain. No value is placed on a pregnancy outcome.

With --child, each prediction is checked against the child's genotype
(Mendelian consistency), which is what makes a public trio a validation.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.couple_screen` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.couple_screen"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "couple_screen", _sys.modules[__name__])

import argparse
import gzip
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from core.genome_input import detect_build_from_vcf_header  # noqa: E402
from core.position_resolver import norm_build  # noqa: E402
from risk.clinical_variants import (_RECESSIVE_CARRIER_GENES,  # noqa: E402
                                    load_clinvar_table, norm_key,
                                    subset_in_use, zygosity_for_alt)

DETECTION = (0.90, 0.99)

#: shared-gene statuses
RECESSIVE_SUPPORTED = "RECESSIVE_RISK_SUPPORTED"
MECHANISMS_DIFFER = "MECHANISMS_DIFFER"
MECHANISM_NOT_ESTABLISHED = "MECHANISM_NOT_ESTABLISHED"
PHASE_UNRESOLVED = "PHASE_UNRESOLVED"
_AR = ("AR", "autosomal recessive")


class ScreenRefused(ValueError):
    """The screen was not run, and says why: running it would have returned an answer that reads as clean and is not one (ledger E-945)."""


def canonical_build(build: str) -> str:
    """'grch37' or 'grch38' for any of the usual spellings (hg19, b37, GRCh37 ...); anything else is refused, not guessed."""
    b = norm_build(build)
    if b not in ("grch37", "grch38"):
        raise ScreenRefused(f"--build must name GRCh37 (hg19, b37) or GRCh38 (hg38), not {build!r}")
    return b


def check_builds(build: str, files: dict[str, str | None], trust_build: bool = False) -> dict[str, str]:
    """Each callset's OWN build, read from its header (the ##contig lengths, then the ##reference line), against `build`, the build whose ClinVar table the screen reads.

    The screen looks every variant up in the table of the build it is told, and never used to look at the file: a GRCh37 pair run with --build grch38 was matched against the
    wrong coordinates and printed '0 pathogenic variants, no shared gene' with exit 0 (E-945). A file whose build differs from `build` is refused, naming the file; two files on
    different builds cannot be screened together; a header that does not say its build is refused unless `trust_build` (the caller vouches). Returns {label: the build read}."""
    seen: dict[str, str] = {}
    for label, path in files.items():
        if not path:
            continue
        own = detect_build_from_vcf_header(str(path))
        name = pathlib.Path(str(path)).name
        if own == "unknown":
            if not trust_build:
                raise ScreenRefused(f"{label} ({name}): its header does not say its build (no ##contig lengths of a known assembly and no ##reference line), so the screen cannot tell whether "
                                    f"it is {build}; pass --trust-build only if you know it is")
            seen[label] = f"unverified ({build} trusted)"
            continue
        seen[label] = own
    known = {v for v in seen.values() if v in ("grch37", "grch38")}
    if len(known) > 1:
        raise ScreenRefused("the files are on different builds (" + ", ".join(f"{k}: {v}" for k, v in seen.items()) + "): a couple is screened as two files of ONE build, since each variant is looked up at "
                            "that build's coordinates")
    for label, own in seen.items():
        if own in ("grch37", "grch38") and own != build:
            raise ScreenRefused(f"{label} ({pathlib.Path(str(files[label])).name}) is on {own} by its own header, but the screen was asked to read it as {build}: its variants would be looked up "
                                f"in the {build} ClinVar table at the wrong coordinates and the result would read as a clean 'no carriers' (E-945). Use --build {own}")
    return seen


def variant_key(v: dict) -> str:
    """The dossier's key: chr12:6034812 C>T."""
    return f"chr{str(v['chrom']).replace('chr', '')}:{int(v['pos'])} {v['ref']}>{v['alt']}"


def load_mechanisms(path) -> dict:
    """variant key -> its mechanism records, from the variant dossier (a list of
    entries with `variant_grch38` and `mechanisms`) or a {key: [records]} map.
    A record: disease, inheritance, applies_to_this_variant, optional penetrance."""
    if not path:
        return {}
    d = json.loads(pathlib.Path(path).read_text())
    if isinstance(d, dict):
        return {k: list(v) for k, v in d.items()}
    return {e["variant_grch38"]: list(e.get("mechanisms") or ()) for e in d
            if e.get("variant_grch38")}


def _transmits(vs: list[dict]):
    """P(a gamete carries at least one of the partner's P/LP alleles), or None
    when two heterozygous alleles have unknown phase."""
    if any(v["zygosity"] == "homozygous" for v in vs):
        return 1.0
    hets = {variant_key(v) for v in vs}
    if len(hets) == 1:
        return 0.5
    phases = {v.get("phase") for v in vs}
    if phases == {"trans"}:
        return 1.0
    if phases == {"cis"}:
        return 0.5
    return None


def _recessive_diseases(vs: list[dict], mech: dict):
    """The AR diseases every allele of this partner causes (per its own
    records), or None when an allele has no record."""
    out = None
    for v in vs:
        recs = [r for r in mech.get(variant_key(v)) or ()
                if r.get("applies_to_this_variant") in (True, "true")]
        if not recs:
            return None
        ar = {str(r.get("disease")) for r in recs
              if str(r.get("inheritance") or "").strip() in _AR}
        out = ar if out is None else out & ar
    return out


def shared_gene_result(gene: str, va: list[dict], vb: list[dict], mech: dict | None = None) -> dict:
    """A gene both partners carry: transmission, then mechanism, then risk."""
    mech = mech or {}
    ta, tb = _transmits(va), _transmits(vb)
    out = {"gene": gene, "partner_a": va, "partner_b": vb,
           "biallelic_genotype_probability": None, "affected_probability": None,
           "status": None, "disease": None, "reason": ""}
    if ta is None or tb is None:
        out.update(status=PHASE_UNRESOLVED,
                   reason="a partner carries two heterozygous P/LP variants in this "
                          "gene with unknown phase; no probability is given")
        return out
    out["biallelic_genotype_probability"] = ta * tb
    da, db = _recessive_diseases(va, mech), _recessive_diseases(vb, mech)
    if da is None or db is None:
        out.update(status=MECHANISM_NOT_ESTABLISHED,
                   reason="no variant-level mechanism record for every allele; the "
                          "chance of inheriting both alleles is a transmission fact, "
                          "not an affected-child probability")
        return out
    both = sorted(da & db)
    if not both:
        out.update(status=MECHANISMS_DIFFER,
                   reason="the partners' alleles do not cause the same recessive "
                          "disease (for example a dominant-type allele beside a "
                          "recessive one), so no recessive risk is calculated")
        return out
    pens = [r.get("penetrance") for v in va + vb for r in mech.get(variant_key(v)) or ()
            if str(r.get("disease")) == both[0] and r.get("penetrance") is not None]
    out.update(status=RECESSIVE_SUPPORTED, disease=both[0],
               affected_probability=(ta * tb * min(float(x) for x in pens)) if pens else None,
               reason=("both partners' alleles cause " + both[0]
                       + ("" if pens else "; penetrance not stated, so the affected "
                          "probability is not given beyond the genotype probability")))
    return out


def _carrier_panel() -> dict:
    d = json.loads((ROOT / "data" / "econ" / "carrier_frequency_gnomad4.json").read_text())
    return d["genes"]


def _bed(path):
    if not path:
        return None
    iv = {}
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            c = line.split("\t")
            if len(c) >= 3 and not line.startswith(("#", "track")):
                iv.setdefault(c[0].replace("chr", ""), []).append((int(c[1]), int(c[2])))
    for k in iv:
        iv[k].sort()
    return iv


def _in_bed(iv, chrom, pos):
    if iv is None:
        return None
    import bisect
    lst = iv.get(str(chrom).replace("chr", ""), [])
    i = bisect.bisect_right(lst, (pos - 1, 10**12)) - 1
    return i >= 0 and lst[i][0] <= pos - 1 < lst[i][1]


def plp_variants(vcf: str, table: dict, genes: set[str]) -> tuple[list[dict], set]:
    out, chroms = [], set()
    op = gzip.open if vcf.endswith(".gz") else open
    with op(vcf, "rt", errors="ignore") as f:
        for line in f:
            if line[0] == "#":
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 10:
                continue
            chroms.add(c[0].replace("chr", ""))
            for ai, alt in enumerate(c[4].split(","), start=1):
                rec = table.get(norm_key(c[0], int(c[1]), c[3], alt))
                if rec is None or rec["gene"] not in genes:
                    continue
                zyg = zygosity_for_alt(c[9], ai)
                if zyg:
                    out.append({"gene": rec["gene"], "chrom": c[0], "pos": int(c[1]),
                                "ref": c[3], "alt": alt, "zygosity": zyg,
                                "significance": rec["sig"], "stars": int(rec["stars"]),
                                "condition": rec["condition"].replace("_", " ")[:100]})
    return out, chroms


def child_genotype(vcf: str, variants: list[dict]) -> dict:
    want = {norm_key(v["chrom"], v["pos"], v["ref"], v["alt"]): v for v in variants}
    got = {}
    op = gzip.open if vcf.endswith(".gz") else open
    with op(vcf, "rt", errors="ignore") as f:
        for line in f:
            if line[0] == "#":
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 10:
                continue
            for ai, alt in enumerate(c[4].split(","), start=1):
                k = norm_key(c[0], int(c[1]), c[3], alt)
                if k in want:
                    got[k] = zygosity_for_alt(c[9], ai)
    return got


def screen(a: str, b: str, *, build: str, child: str | None = None,
           beds=(None, None, None), mechanisms: dict | None = None, trust_build: bool = False) -> dict:
    build = canonical_build(build)
    build_check = check_builds(build, {"partner A": a, "partner B": b, "child": child}, trust_build)     # E-945: refuse before any variant is read
    panel = _carrier_panel()
    genes = ({g for g, v in panel.items() if v.get("inheritance_panel") in ("AR", "XL")}
             | set(_RECESSIVE_CARRIER_GENES))
    full = load_clinvar_table(build)
    sample_only = subset_in_use()                           # the committed sample subset answers when no real table is installed: say so, never imply a full screen
    if full is None:
        raise ScreenRefused(f"no ClinVar table for {build} is installed (python setup.py --clinvar): the screen would read every variant as not pathogenic and print a clean result")
    table = {k: v for k, v in full.items()
             if not int(v.get("is_vus") or 0) and int(v.get("stars") or 0) >= 1}
    va, ca = plp_variants(a, table, genes)
    vb, cb = plp_variants(b, table, genes)
    ba, bb, bc = (_bed(x) for x in beds)
    x_seq = "X" in ca and "X" in cb
    by_a, by_b = {}, {}
    for v in va:
        by_a.setdefault(v["gene"], []).append(v)
    for v in vb:
        by_b.setdefault(v["gene"], []).append(v)
    shared, single = [], []
    for g in sorted(set(by_a) | set(by_b)):
        inh = (panel.get(g) or {}).get("inheritance_panel") or "AR"
        if inh == "XL":
            continue                        # handled below only with chrX data
        if g in by_a and g in by_b:
            shared.append({"inheritance_panel": inh,
                           **shared_gene_result(g, by_a[g], by_b[g], mechanisms)})
        else:
            carrier = by_a.get(g) or by_b.get(g)
            other = "partner_b" if g in by_a else "partner_a"
            p = float((panel.get(g) or {}).get("het_freq_all") or 0.0)
            other_bed = bb if g in by_a else ba
            covered = [_in_bed(other_bed, x["chrom"], x["pos"]) for x in carrier]
            res = ({f"detection_{int(d*100)}": (p * (1 - d) / (1 - p * d)) / 4.0
                    for d in DETECTION} if p else None)
            single.append({"gene": g, "inheritance": "AR",
                "carrier": "partner_a" if g in by_a else "partner_b",
                "variants": carrier, "partner_frequency_gnomad4": p or None,
                "other_partner_covered_at_variant": covered,
                "residual_risk_per_pregnancy": res})
    x_linked = []
    if x_seq:
        for g in sorted(set(by_a) | set(by_b)):
            if (panel.get(g) or {}).get("inheritance_panel") == "XL":
                x_linked.append({"gene": g, "partner_a": by_a.get(g), "partner_b": by_b.get(g)})
    out = {"build": build, "build_check": build_check,
           "clinvar_table": {"build": build, "records": len(full), "sample_subset_only": sample_only},
           "n_plp_partner_a": len(va), "n_plp_partner_b": len(vb),
           "shared_recessive": shared, "single_carrier": single,
           "x_linked": x_linked if x_seq else None,
           "x_chromosome_sequenced": x_seq,
           "limitations": [
               "not screened: large deletions and copy-number (SMN1), repeat "
               "expansions (FMR1), variants of uncertain significance, genes "
               "off the carrier panel, regions outside each callset",
               "new (de novo) mutations are not predictable from parents",
               "X-linked risk requires chrX in both callsets"
               + ("" if x_seq else " (absent here)")]}
    if sample_only:
        out["limitations"].insert(0, f"THIS RAN AGAINST THE COMMITTED SAMPLE SUBSET OF CLINVAR ({len(full)} records), NOT THE FULL {build} TABLE: a result of no carriers says nothing "
                                     "about a real genome (python setup.py --clinvar installs the table)")
    if child:
        allv = va + vb
        got = child_genotype(child, allv)
        bc_iv = bc
        checks = []
        for v in allv:
            k = norm_key(v["chrom"], v["pos"], v["ref"], v["alt"])
            z = got.get(k)
            cov = _in_bed(bc_iv, v["chrom"], v["pos"])
            checks.append({"gene": v["gene"], "variant": f"{v['chrom']}:{v['pos']} {v['ref']}>{v['alt']}",
                           "parent_zygosity": v["zygosity"],
                           "child": z or ("reference" if cov else "not called / outside callset")})
        out["child_check"] = checks
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("a"); ap.add_argument("b")
    ap.add_argument("--build", required=True, help="grch37 (hg19, b37) or grch38 (hg38): the build of EVERY file; each file's header is checked against it and a mismatch is refused (E-945)")
    ap.add_argument("--trust-build", action="store_true", help="go on when a file's header does not say its build (a file whose header names a different build is still refused)")
    ap.add_argument("--child")
    ap.add_argument("--callable-a"); ap.add_argument("--callable-b"); ap.add_argument("--callable-child")
    ap.add_argument("--mechanisms", help="variant-level mechanism records "
                    "(the variant dossier JSON); without them no shared gene "
                    "is given an affected-child probability")
    ap.add_argument("--out")
    x = ap.parse_args()
    try:
        r = screen(x.a, x.b, build=x.build, child=x.child,
                   beds=(x.callable_a, x.callable_b, x.callable_child),
                   mechanisms=load_mechanisms(x.mechanisms), trust_build=x.trust_build)
    except ScreenRefused as e:
        print(f"REFUSED: {e}", file=sys.stderr)
        return 2                                           # never a result that reads as clean: nothing is printed to stdout and nothing is written
    if r["clinvar_table"]["sample_subset_only"]:
        print(f"WARNING: {r['limitations'][0]}", file=sys.stderr)
    if x.out:
        pathlib.Path(x.out).mkdir(parents=True, exist_ok=True)
        (pathlib.Path(x.out) / "couple_screen.json").write_text(json.dumps(r, indent=1))
    print(json.dumps({k: v for k, v in r.items() if k not in ("single_carrier",)}, indent=1)[:6000])
    print("single-carrier genes:", [(s["gene"], s["carrier"]) for s in r["single_carrier"]])
    return 0


if __name__ == "__main__":
    sys.exit(main())
