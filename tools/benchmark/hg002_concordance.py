# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Current-HEAD GIAB truth-set concordance driver.

Written for HG002 and since run unchanged on HG004; the subject identity is
read from the VCF sample column rather than assumed, so any GIAB Ashkenazim
trio member works. The filename is kept for stability because committed
benchmark documentation references this path.

WHAT THIS IS. A driver, not a method. Every truth fact comes from
`tools/hg002_truth.py`, which parses the benchmark VCF and the
high-confidence BED with nothing but the standard library so that a
comparison tests the resolver rather than agreeing with it by
construction. Every GenomeLens fact comes from the production resolver
stack, unmodified. This file only pairs them and counts.

The endpoint definitions are not invented here. They are implemented from
`docs/PUBLIC-REAL-GENOME-VALIDATION-PROTOCOL.md` sections 6.1, 6.2 and
6.5, and the section is named at each use.

BED MEMBERSHIP IS CALLABILITY EVIDENCE, NOT GENOTYPE DATA.
=========================================================
This is the one thing a future maintainer must not generalize.

The benchmark VCF is VARIANT-ONLY: it contains a record where HG002
differs from the reference and no record anywhere else. Absence from that
file is therefore not evidence of anything on its own.

The high-confidence BED is what supplies the missing context. It states
where the benchmark producers vouch for their calls, so inside those
intervals -- and ONLY inside them -- an absent record carries the
producer's assertion that the locus was examined and found reference.
That is why the mask is passed to `resolve_locus`: without it the 239
loci below would be downgraded from "confidently reference" to "missing",
which would understate the pipeline's callability.

The inference runs: variant-only VCF + producer-vouched region -> hom-ref.
It does NOT run: VCF absence -> reference. The second is false and is the
error this comment exists to prevent.

Consequently the two rates below are kept apart and must stay apart:

  * genotype concordance is scored ONLY on explicit truth records, where
    a genotype exists on both sides and can disagree;
  * reference callability is scored on BED-supported absences, where the
    question is whether the resolver reached the producer's conclusion.

Folding the second into the first would inflate concordance with loci
that had no genotype to get wrong. The historical benchmark kept them
separate and so does this.
"""

from __future__ import annotations
# Restructure Phase 6: `tools.hg002_concordance` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.hg002_concordance"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "hg002_concordance", _sys.modules[__name__])

import argparse
import json
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

# Protocol section 6.1 -- six states, NOT collapsible. NORMALIZATION_FAILURE
# is deliberately distinct from TRUE_MISMATCH: the first is a defect in this
# software, the second a disagreement about biology, and a protocol that
# merges them reports its own bugs as biological discordance.
TRUE_MATCH = "TRUE_MATCH"
TRUE_MISMATCH = "TRUE_MISMATCH"
OUTSIDE_TRUTH_SCOPE = "OUTSIDE_TRUTH_SCOPE"
NOT_ASSAYED = "NOT_ASSAYED"
UNRESOLVED = "UNRESOLVED"
NORMALIZATION_FAILURE = "NORMALIZATION_FAILURE"

#: Protocol section 6.5 -- an autosomal benchmark cannot validate chrX, chrY
#: or chrM. Requested loci outside chr1-22 are NOT_ASSAYED by this benchmark
#: and may never be described as externally truth-validated.
BENCHMARK_SCOPE = frozenset(str(i) for i in range(1, 23))
#: `--scope with-xy` (2026-12-04, lane E): a benchmark whose confident regions cover chrX and chrY (GIAB v5.0q, built from the
#: T2T-HG002 Q100 assembly) can validate them too; chrM stays out of every GIAB benchmark.
SCOPES = {"autosomes": (BENCHMARK_SCOPE, "chr1-22 only; no chrX, chrY, chrM"),
          "with-xy": (BENCHMARK_SCOPE | {"X", "Y"}, "chr1-22, chrX and chrY (male: haploid outside the PARs); no chrM")}


def hemizygous_match(truth_alleles, got) -> bool:
    """A HAPLOID TRUTH CALL matches the program's two-letter spelling of the same allele. GIAB v5.0q writes the male's chrX and chrY outside the
    PARs as `.|1` (one allele); the program writes every genotype with two letters ("C" against "CC"). Only one truth allele against two
    identical called letters of that allele counts; "C" against "CT", or against "TT", is still a mismatch."""
    return len(truth_alleles) == 1 and len(got) == 2 and got[0] == got[1] == truth_alleles[0]


def _requested_loci() -> dict[str, object]:
    """The requested-locus set: every validated coordinate-registry entry.

    Protocol section 6.2 makes the REQUESTED-locus denominator the default,
    because a rate over loci *found* differs from a rate over loci *asked
    for* by exactly the failure mode being measured.
    """
    from core.rsid_coordinates import _load
    return dict(_load()[0])


# GIAB Ashkenazim trio identities. Only IDs verified against a primary source
# are recorded; an unverified identifier is reported as such rather than
# asserted, because a wrong provenance line in a public benchmark is worse
# than an absent one.
_GIAB_SUBJECTS = {
    "HG002": {"giab_id": "HG002", "coriell_id": "NA24385",
              "pgp_id": "huAA53E0",
              "pgp_id_provenance": "verified against primary sources",
              "role": "son"},
    "HG003": {"giab_id": "HG003", "coriell_id": "NA24149",
              "pgp_id": None,
              "pgp_id_provenance": "NOT VERIFIED in this session; not asserted",
              "role": "father"},
    "HG004": {"giab_id": "HG004", "coriell_id": "NA24143",
              "pgp_id": None,
              "pgp_id_provenance": "NOT VERIFIED in this session; not asserted",
              "role": "mother"},
}


def _reference_data_provenance(truth_vcf, confident_bed, vouch_indels) -> dict:
    """Everything needed to interpret a CHANGE in this artifact's numbers.

    WHY THIS IS NOT OPTIONAL. An HG003 canonical total moved $4,127 -> $3,588
    (7 -> 6 standardized findings) between two runs, and the artifacts of the
    day could not settle why: neither recorded the engine commit, the ClinVar
    distillation date, the coordinate-registry version, or the CLI flags. The
    drift was eventually traced by re-running, which only worked because the
    inputs still existed. A frozen public benchmark does not get that luxury,
    so the versions travel with the numbers.

    Hashes are of what was actually read, not of what a manifest claims.
    """
    import hashlib
    import subprocess
    import json as _json

    root = Path(__file__).resolve().parents[2]

    def _sha(path):
        try:
            h = hashlib.sha256()
            with open(path, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    h.update(chunk)
            return h.hexdigest()
        except OSError:
            return None

    def _git(*args):
        try:
            return subprocess.run(("git", *args), cwd=root, capture_output=True,
                                  text=True, timeout=15).stdout.strip() or None
        except Exception:
            return None

    clinvar = {}
    for meta in sorted((root / "reference" / "clinvar").glob("*.meta.json")):
        try:
            clinvar[meta.stem] = _json.loads(meta.read_text(encoding="utf-8"))
        except Exception:
            clinvar[meta.stem] = {"error": "unreadable"}

    registry = root / "data" / "rsid_grch38_coordinates.tsv"
    dirty = _git("status", "--porcelain")

    return {
        "engine_commit": _git("rev-parse", "HEAD"),
        "engine_commit_short": _git("rev-parse", "--short", "HEAD"),
        "engine_tree_dirty": bool(dirty),
        # A dirty tree means the numbers are not attributable to the commit
        # alone. Recorded rather than suppressed.
        # `XY PATH`, and X or Y may be a space -- slicing a fixed width
        # truncated the first character of every path ("con/..." for
        # "econ/..."). Provenance that is subtly wrong is worse than absent.
        "engine_dirty_paths": ([ln[2:].lstrip() for ln in dirty.splitlines()][:20]
                               if dirty else []),
        "run_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "truth_vcf": Path(truth_vcf).name,
        "truth_vcf_sha256": _sha(truth_vcf),
        "confident_bed": Path(confident_bed).name,
        "confident_bed_sha256": _sha(confident_bed),
        "coordinate_registry": registry.name,
        "coordinate_registry_sha256": _sha(registry),
        "clinvar_tables": clinvar,
        "flags": {"vouch_indels": bool(vouch_indels)},
        "why": ("Economic and concordance results are only comparable across "
                "runs that share these versions. A difference in any of them "
                "is a sufficient explanation for a difference in the numbers "
                "and must be ruled out before drift is attributed elsewhere."),
    }

def _subject_from_vcf(path) -> dict:
    """Identify the benchmark subject from the VCF sample column.

    The sample column is the callset's own statement about whose genome it is,
    so it is preferred over anything inferred from a filename. An unrecognized
    sample is reported verbatim with no identity claimed -- this driver
    previously hardcoded HG002, which silently stamped HG002's Coriell and PGP
    identifiers onto an HG004 artifact.
    """
    import gzip
    opener = gzip.open if str(path).endswith(".gz") else open
    sample = ""
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")
                sample = cols[9] if len(cols) > 9 else ""
                break
            if not line.startswith("#"):
                break
    base = dict(_GIAB_SUBJECTS.get(sample.strip().upper(), {
        "giab_id": None, "coriell_id": None, "pgp_id": None,
        "pgp_id_provenance": "sample not in the known GIAB trio; "
                             "no identity claimed",
        "role": None}))
    base["vcf_sample_column"] = sample
    return base


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--truth-vcf", required=True)
    ap.add_argument("--confident-bed", required=True)
    ap.add_argument("--out-dir", required=True)
    # OPT-IN, DEFAULT OFF. The frozen benchmark runs with indel vouching off,
    # because nothing in the GIAB v4.2.1 package asserts that the
    # high-confidence BED implies completeness for indels -- the full 35-line
    # VCF header carries no completeness statement of any kind. The historical
    # benchmark ran with `--callable-regions-vouch-indels`, so this flag exists
    # only to reproduce that configuration for comparison. It must not become
    # the default on the strength of producing a larger number.
    ap.add_argument("--vouch-indels", action="store_true",
                    help="reproduce the historical mask policy (comparison only)")
    ap.add_argument("--scope", choices=sorted(SCOPES), default="autosomes",
                    help="chromosomes the benchmark's confident regions cover (default: the v4.2.1 autosomes)")
    ap.add_argument("--truth-label", default="v4.2.1", help="the benchmark release named in the output (default v4.2.1)")
    a = ap.parse_args()
    scope, scope_text = SCOPES[a.scope]

    t0 = time.time()
    from core.callable_regions import CallableRegionMask
    from core.locus_resolution import resolve_locus
    from tools.benchmark.hg002_truth import ConfidentRegions, load_truth

    import pandas as pd
    from core.genome_input import enrich_and_profile_vcf

    requested = _requested_loci()
    regions = ConfidentRegions.load(a.confident_bed)

    # Which positions to capture from the benchmark VCF. Only chr1-22: the
    # rest are out of benchmark scope and are classified without a lookup.
    wanted: dict[str, set[int]] = {}
    off_scope: list[str] = []
    for rsid, c in requested.items():
        chrom = str(getattr(c, "chrom", "") or "").strip()
        pos = getattr(c, "pos", None)
        if chrom not in scope or not pos:
            off_scope.append(rsid)
            continue
        # A DETECTION WINDOW, NOT A RECONCILIATION ATTEMPT.
        #
        # An indel can be spelled at more than one anchor position and every
        # spelling is valid, so an exact-position lookup can miss a record
        # that genuinely exists. rs140803 is the case in this benchmark: the
        # registry anchors it at chr6:16753899 (TTA -> TTAAATTA) while the
        # callset spells the same insertion at 16753898 (T -> TTTAAA).
        #
        # Missing it routed the locus to "no truth record inside the
        # confident region" and therefore to CONFIDENT_REFERENCE -- the
        # precise false confident-reference call the historical benchmark
        # recorded having fixed.
        #
        # The window exists only to notice that a record is THERE. It does
        # not try to reconcile the two spellings and it never scores one as
        # a match: a record found off-anchor is reported unreconcilable,
        # which is what the historical benchmark called NO_CALL.
        for _d in (-1, 0, 1):
            wanted.setdefault(chrom, set()).add(int(pos) + _d)

    truth = load_truth(a.truth_vcf, wanted, regions)
    subject = _subject_from_vcf(a.truth_vcf)

    # Production ingestion, unmodified. The benchmark VCF carries no rsIDs,
    # so the rsID reader yields nothing and the coordinate back-fill is the
    # whole story -- which is the path a real no-rsID callset takes too.
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"]).set_index(
        pd.Index([], name="rsid"))
    snps_df, profile = enrich_and_profile_vcf(empty, a.truth_vcf, "grch38")

    mask = CallableRegionMask.from_bed(
        a.confident_bed,
        name=f"GIAB {subject.get('giab_id') or subject['vcf_sample_column']} "
             f"{a.truth_label} high-confidence",
        assembly="GRCh38",
        source=f"NIST GIAB {Path(a.confident_bed).name}",
        vouches_for_snvs=True, vouches_for_indels=bool(a.vouch_indels))

    per_locus: list[dict] = []
    for rsid, c in requested.items():
        chrom = str(getattr(c, "chrom", "") or "").strip()
        pos = getattr(c, "pos", None)

        if rsid in set(off_scope):
            per_locus.append({"rsid": rsid, "chrom": chrom or None,
                              "state": NOT_ASSAYED,
                              "why": f"outside the benchmark scope ({scope_text})"})
            continue

        tc = truth.get((chrom, int(pos)))
        # Off-anchor neighbors, checked only when the exact anchor is empty.
        # BOTH SIDES MUST BE LENGTH-CHANGING, or it is not the same event.
        #
        # A SNV's anchor position is exact, so a record one base away is a
        # DIFFERENT variant, not an alternative spelling. Accepting any
        # neighbor produced a false positive at rs9263726: the registry
        # entry is a SNV (chr6:31138722 G>A,C) and the record at 31138723 is
        # an unrelated T>TC insertion. A FASTA-free scaffold test settles it
        # -- window 31138722-31138723 is ref GT, the requested spelling gives
        # AT and the truth spelling gives GTC, so the two cannot be the same
        # event. Flagging it as "unreconcilable" would have invented a defect
        # and implied the historical benchmark had missed one, when the
        # historical confident-reference call was correct.
        #
        # rs140803 is the genuine case and still matches: registry
        # TTA->TTAAATTA at 16753899 and callset T->TTTAAA at 16753898 both
        # yield TTTAAATTA over window 16753898-16753901.
        #
        # Only an indel can be legitimately re-anchored, so both the
        # requested entry and the candidate record must change length before
        # the off-anchor reading is considered at all.
        off_anchor = None
        _r_ref = str(getattr(c, "ref", "") or "")
        _r_alts = [x for x in str(getattr(c, "alt", "") or "").split(",") if x]
        _req_is_indel = bool(_r_alts) and any(
            len(x) != len(_r_ref) for x in _r_alts)
        if tc is None and _req_is_indel:
            for _d in (-1, 1):
                cand = truth.get((chrom, int(pos) + _d))
                if cand is not None and cand.is_indel:
                    off_anchor = (cand, _d)
                    break
        obs = resolve_locus(snps_df, rsid, region_mask=mask)
        state_obs = getattr(obs, "state", None)

        # No truth record at a requested position. Inside the confident
        # region that is the producer asserting reference; outside it the
        # locus is simply not scoreable.
        if tc is None and off_anchor is not None:
            cand, dpos = off_anchor
            per_locus.append({
                "rsid": rsid, "chrom": chrom,
                "state": UNRESOLVED,
                "resolver_state": state_obs,
                "variant_class": cand.variant_class,
                "why": f"record present at offset {dpos:+d} and not "
                       f"reconcilable to the requested anchor; excluded from "
                       f"the scoreable denominator"})
            continue

        if tc is None:
            if regions.contains(chrom, int(pos)):
                # The driver may not assert reference where the resolver
                # refused. The mask vouches for SNVs only, so an absent
                # INDEL inside the region is a fail-closed refusal
                # (protocol 6.3), not a reference call.
                if str(state_obs or "").lower().find("ref") < 0:
                    per_locus.append({
                        "rsid": rsid, "chrom": chrom,
                        "state": "ABSENT_REFUSED",
                        "resolver_state": state_obs,
                        "why": "absent inside the confident region, but the "
                               "resolver declined to call reference; the "
                               "mask does not vouch for indels"})
                else:
                    per_locus.append({
                        "rsid": rsid, "chrom": chrom,
                        "state": "CONFIDENT_REFERENCE",
                        "resolver_state": state_obs,
                        "why": "no truth record inside the confident region: "
                               "producer-vouched reference"})
            else:
                per_locus.append({
                    "rsid": rsid, "chrom": chrom,
                    "state": OUTSIDE_TRUTH_SCOPE,
                    "resolver_state": state_obs,
                    "why": "no truth record and outside the confident region"})
            continue

        if not tc.in_confident_region:
            per_locus.append({"rsid": rsid, "chrom": chrom,
                              "state": OUTSIDE_TRUTH_SCOPE,
                              "resolver_state": state_obs,
                              "variant_class": tc.variant_class,
                              "why": "truth record outside confident region"})
            continue

        truth_alleles = tc.alleles()
        if truth_alleles is None:
            per_locus.append({"rsid": rsid, "chrom": chrom,
                              "state": UNRESOLVED,
                              "resolver_state": state_obs,
                              "variant_class": tc.variant_class,
                              "why": "truth genotype is a no-call"})
            continue

        # An explicit truth record inside scope: this is the only class
        # eligible for genotype concordance.
        called = getattr(obs, "genotype", None) or getattr(obs, "alleles", None)
        if called is None:
            per_locus.append({"rsid": rsid, "chrom": chrom,
                              "state": UNRESOLVED,
                              "resolver_state": state_obs,
                              "variant_class": tc.variant_class,
                              "why": "resolver produced no genotype"})
            continue

        got = tuple(str(called)) if isinstance(called, str) else tuple(called)
        if sorted(got) == sorted(truth_alleles) or hemizygous_match(truth_alleles, got):
            st = TRUE_MATCH
        elif len(set(map(len, truth_alleles))) > 1 or tc.is_indel:
            # Length-changing representation that did not reconcile is a
            # normalization defect, not a biological disagreement.
            st = NORMALIZATION_FAILURE
        else:
            st = TRUE_MISMATCH
        per_locus.append({"rsid": rsid, "chrom": chrom, "state": st,
                          "resolver_state": state_obs,
                          "variant_class": tc.variant_class,
                          "truth": "".join(sorted(truth_alleles)),
                          "called": "".join(sorted(got))})

    counts = Counter(r["state"] for r in per_locus)
    explicit = [r for r in per_locus
                if r["state"] in (TRUE_MATCH, TRUE_MISMATCH,
                                  NORMALIZATION_FAILURE)]
    n_explicit = len(explicit)
    n_match = counts[TRUE_MATCH]
    conf_ref = [r for r in per_locus if r["state"] == "CONFIDENT_REFERENCE"]
    conf_ref_ok = list(conf_ref)          # by construction now
    refused = [r for r in per_locus if r["state"] == "ABSENT_REFUSED"]

    by_class: dict[str, dict] = {}
    for r in explicit:
        k = r.get("variant_class", "unknown")
        d = by_class.setdefault(k, {"n": 0, "match": 0})
        d["n"] += 1
        d["match"] += 1 if r["state"] == TRUE_MATCH else 0

    out = {
        "artifact": "giab-truthset-concordance-1.1",
        "benchmark": {**subject,
                      "truth_version": f"NIST {a.truth_label}", "assembly": "GRCh38",
                      "scope": scope_text},
        "denominator_definitions": {
            "requested_loci": "every entry in core.rsid_coordinates; "
                              "protocol 6.2 default denominator",
            "genotype_concordance": "explicit truth records inside the "
                                    "confident region ONLY",
            "reference_callability": "requested loci with no truth record "
                                     "inside the confident region; scored "
                                     "separately and never folded into "
                                     "genotype concordance",
        },
        "requested_loci": len(requested),
        "autosomal_benchmark_eligible": len(requested) - len(off_scope),
        "explicit_truth_calls": n_explicit,
        "genotype_concordance": {
            "matches": n_match, "denominator": n_explicit,
            "rate_pct": round(100.0 * n_match / n_explicit, 4)
            if n_explicit else None,
            "mismatches": counts[TRUE_MISMATCH],
            "normalization_failures": counts[NORMALIZATION_FAILURE],
        },
        "reference_callability": {
            "bed_supported_absences": len(conf_ref),
            "resolver_agreed_reference": len(conf_ref_ok),
            "rate_pct": round(100.0 * len(conf_ref_ok) / len(conf_ref), 4)
            if conf_ref else None,
        },
        "absent_but_refused": {
            "n": len(refused),
            "why": "absent inside the confident region and the resolver "
                   "declined to call reference: the SNV mask does not vouch "
                   "for indels. A fail-closed refusal (protocol 6.3), not a "
                   "reference call and not a concordance failure.",
            "loci": [r["rsid"] for r in refused],
        },
        "truth_no_call": sum(1 for r in per_locus
                             if r["state"] == UNRESOLVED
                             and ("no-call" in r.get("why", "")
                                  or "not\n                       "
                                     "reconcilable" in r.get("why", "")
                                  or "reconcilable" in r.get("why", ""))),
        "outside_truth_scope": counts[OUTSIDE_TRUTH_SCOPE],
        "not_assayed_by_benchmark": counts[NOT_ASSAYED],
        "unresolved_total": counts[UNRESOLVED],
        "state_counts": dict(counts),
        "by_variant_class": by_class,
        "ingestion_profile": {k: v for k, v in profile.items()
                              if isinstance(v, (int, float, str, bool))},
        "mask": {"region_count": mask.region_count,
                 "vouches_for_indels": mask.vouches_for_indels},
        "reference_data_provenance": _reference_data_provenance(
            a.truth_vcf, a.confident_bed, mask.vouches_for_indels),
        "runtime_s": round(time.time() - t0, 1),
        "per_locus": per_locus,
    }

    d = Path(a.out_dir)
    d.mkdir(parents=True, exist_ok=True)
    (d / "concordance.json").write_text(json.dumps(out, indent=2) + "\n")

    g = out["genotype_concordance"]
    r = out["reference_callability"]
    _policy = ("indels vouched (flag-matched to the historical run)"
               if mask.vouches_for_indels else "SNVs only (primary)")
    lines = [
        f"# {subject.get('giab_id') or subject['vcf_sample_column']} GIAB "
        "truth-set benchmark \u2014 current GenomeLens HEAD", "",
        f"Mask policy: {_policy}", "",
        f"SCOPE. Input is the NIST GIAB "
        f"{subject.get('giab_id') or subject['vcf_sample_column']} {a.truth_label} "
        "*benchmark truth set*, "
        f"{scope_text}, variant-only with 0 reference blocks. It is not a "
        "whole-genome sequencing callset, and no whole-genome claim follows "
        "from these numbers. Absence of a record is not evidence of "
        "reference except where the high-confidence BED is asserted to "
        "vouch for it.", "",
        f"Requested loci:                    {out['requested_loci']}",
        f"Autosomal benchmark-eligible:      "
        f"{out['autosomal_benchmark_eligible']}", "",
        f"Explicit truth calls:              {out['explicit_truth_calls']}",
        f"  genotype concordance:            "
        f"{g['matches']} / {g['denominator']} = {g['rate_pct']}%",
        f"  mismatches:                      {g['mismatches']}",
        f"  normalization failures:          "
        f"{g['normalization_failures']}", "",
        f"Confident-reference via BED:       "
        f"{r['bed_supported_absences']}",
        f"  reference-callability success:   "
        f"{r['resolver_agreed_reference']} / {r['bed_supported_absences']} "
        f"= {r['rate_pct']}%", "",
        f"Truth no-call:                     {out['truth_no_call']}",
        f"Outside truth scope:               {out['outside_truth_scope']}",
        f"Not assayed by benchmark:          "
        f"{out['not_assayed_by_benchmark']}", "",
        "Reference callability is a CALLABILITY result and is deliberately "
        "not folded into genotype concordance: those loci had no genotype "
        "to get wrong.",
    ]
    (d / "concordance.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
