# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One rsID denotes one variant, and the panel loops per row.

THE DEFECT THIS PINS. `rs80357906` was registered twice -- once as
"185delAG (AJ founder)" and once as "5382insC (Slavic founder)". They are
different variants. `_dose_and_reason` keys on rsID and `analyze_carriers`
emits one record per ENTRY, so a single dosage produced two carrier records:
a person carrying one BRCA1 founder allele was reported as carrying two, each
with the risk-reducing-salpingo-oophorectomy implication attached.

The identity was never ambiguous. This file's own comment adjudicated it
(rs80357906 is NM_007300.4:c.5329dup, legacy "5382insC") and
`data/carrier_coordinates.tsv` agrees -- 17:43057062 T>TG is a single-base
insertion and cannot be a 2-bp deletion. The wrong label simply outlived the
adjudication that settled it.

`audit_against_registry` did not catch it: both rows agreed with the registry
on gene and on allele, because they shared an rsID. Agreement on every field
that is checked is exactly how a duplicate survives.
"""
from __future__ import annotations

from collections import Counter

from risk.carrier import CARRIER_VARIANTS


def test_no_rsid_denotes_two_variants():
    dupes = {r: n for r, n in
             Counter(e["rsid"] for e in CARRIER_VARIANTS).items() if n > 1}
    assert not dupes, (
        f"one rsID cannot be two panel entries; the panel emits one carrier "
        f"record per entry, so each duplicate double-reports a carrier: "
        f"{ {r: [e['variant'] for e in CARRIER_VARIANTS if e['rsid'] == r] for r in dupes} }")


def test_the_panel_is_not_empty():
    """Anti-vacuity: the assertion above passes trivially on an empty panel."""
    assert len(CARRIER_VARIANTS) > 40


def test_one_genotype_yields_at_most_one_record_per_rsid():
    """Structural, not a spot check. Whatever the panel contains, a single
    dosage may not fan out into several carrier findings."""
    seen = Counter(e["rsid"] for e in CARRIER_VARIANTS)
    assert max(seen.values()) == 1


def test_a_disease_name_variation_is_not_a_second_finding():
    """The HFE case: two rows differing only in the disease string.

    Also the double-count vector queued in CARRIER_COI_CANDIDATES, where
    "Hereditary Breast/Ovarian Cancer" and the same name plus "Syndrome" map
    to one economic anchor.
    """
    by_key = Counter((e["rsid"], e["gene"], e.get("pathogenic_allele"))
                     for e in CARRIER_VARIANTS)
    collisions = {k: n for k, n in by_key.items() if n > 1}
    assert not collisions, (
        f"entries identical in rsID, gene and pathogenic allele differ only "
        f"in prose and would double-report: {collisions}")


# ── one identity -> one finding -> one routing identity ─────────────────
def test_the_two_brca1_founder_alleles_have_distinct_verified_identities():
    """185delAG and 5382insC are different variants 66,965 bp apart.

    They were once both registered against rs80357906, so one dosage emitted
    two carrier records. Each now carries its own rsID and its own
    REF-verified GRCh38 coordinate.
    """
    from core.genome_input import _carrier_position_map
    by_rsid = {e["rsid"]: e for e in CARRIER_VARIANTS}
    assert "rs80357914" in by_rsid, "185delAG must be screened"
    assert "rs80357906" in by_rsid, "5382insC must be screened"
    assert "185delAG" in by_rsid["rs80357914"]["variant"]
    assert "5382insC" in by_rsid["rs80357906"]["variant"]

    # the map is keyed by (chrom, pos), so distinct coordinates are distinct keys
    coords = _carrier_position_map()
    assert ("17", 43124027) in coords, "185delAG needs an assessable coordinate"
    assert ("17", 43057062) in coords, "5382insC needs an assessable coordinate"


def test_the_185delag_coordinate_matches_the_identity_contract():
    """Pinned against the repository's own independently-written contract.

    `test_variant_identity_contract.py` declared 17:43124027 ACT>A for
    rs80357914 before the panel carried it. dbSNP SPDI
    (NC_000017.11:43124027:CTCT:CT) and left-alignment against
    reference/genome/GRCh38.fa both give the same answer. Three sources, one
    coordinate -- which is the standard this panel should hold everything to.
    """
    rows = [ln.split("\t") for ln in
            open("data/carrier_coordinates.tsv").read().splitlines()
            if ln.startswith("rs80357914")]
    assert len(rows) == 1, "exactly one coordinate row for 185delAG"
    _, chrom, pos, ref, alt, kind, *_ = rows[0]
    assert (chrom, pos, ref, alt) == ("17", "43124027", "ACT", "A"), rows[0]
    assert kind == "del", "185delAG is a 2-base deletion, not an insertion"


def test_two_distinct_variants_route_to_one_economic_anchor():
    """THE RATCHET. Two biological findings may each emit a carrier record;
    they may NOT each book a separate economic benefit for one disease.

    Both founder alleles share one disease string, so the routing table maps
    them to a single anchor. A second string -- differing only by the word
    "Syndrome" -- is exactly what was removed alongside the duplicate row.
    """
    from risk.carrier import CARRIER_COI_CANDIDATES, CARRIER_COI_KEY
    brca = [e for e in CARRIER_VARIANTS if e["gene"] == "BRCA1"
            and "founder" in e["variant"]]
    assert len(brca) == 2, "fixture expects both founder alleles"
    diseases = {e["disease"] for e in brca}
    assert len(diseases) == 1, (
        f"distinct variants of one disease must share one disease string, or "
        f"they route to separate anchors and double-book: {diseases}")
    anchors = {CARRIER_COI_KEY.get(d) or CARRIER_COI_CANDIDATES.get(d)
               for d in diseases}
    assert len(anchors) == 1, f"one disease must have one anchor: {anchors}"


#: Anchor collisions in the *candidate* table -- proposed anchors that are not
#: yet routed. Each is two GENUINELY DIFFERENT diseases pointing at one anchor,
#: not two spellings of one disease (the defect this file exists to stop). They
#: are inert today because CARRIER_COI_KEY, not this table, does the routing --
#: but promoting either pair as-is would double-book: a carrier of both a BRCA1
#: and a BRCA2 founder allele would claim the BreastOvarian benefit twice.
#: Recorded in validation/open_blockers.md.
_KNOWN_CANDIDATE_COLLISIONS = {
    "BreastOvarian": {"Hereditary Breast/Ovarian Cancer",
                      "Hereditary Breast/Ovarian/Prostate Cancer"},
    "Parkinsons": {"Gaucher Disease Type 1 / Parkinson's Risk",
                   "Gaucher Disease Type 2/3 / Parkinson's"},
}


def _collisions(table):
    seen: dict[str, set[str]] = {}
    for disease, anchor in table.items():
        if anchor:
            seen.setdefault(anchor, set()).add(disease)
    return {a: d for a, d in seen.items() if len(d) > 1}


def test_the_live_routing_table_has_no_anchor_collisions():
    """HARD RATCHET, no allowlist. CARRIER_COI_KEY is what actually prices.

    Two disease strings sharing one anchor here means one genotype books one
    benefit twice. There is no acceptable number of these above zero, so this
    assertion takes no exceptions -- unlike the candidate table below, whose
    collisions are inert until promoted.
    """
    from risk.carrier import CARRIER_COI_KEY
    assert not _collisions(CARRIER_COI_KEY), (
        "live anchor collision: one genotype would be priced once per disease "
        "spelling")
    assert any(a for a in CARRIER_COI_KEY.values()), (
        "vacuous: nothing is anchored, so the check proves nothing")


def test_no_new_collision_enters_the_candidate_table():
    """Allowlist ratchet: the two known pairs may stay, a third may not.

    Explicit by design -- adding to the allowlist should be a visible decision
    in a diff, not silent drift.
    """
    from risk.carrier import CARRIER_COI_CANDIDATES
    found = _collisions(CARRIER_COI_CANDIDATES)
    unexpected = {a: d for a, d in found.items()
                  if _KNOWN_CANDIDATE_COLLISIONS.get(a) != d}
    assert not unexpected, f"new candidate anchor collision(s): {unexpected}"
    assert found, "vacuous: the allowlist describes nothing"


def test_every_screened_disease_can_be_routed():
    """`_coi_anchor` raises on an unregistered disease, so a panel row whose
    disease string is missing from CARRIER_COI_KEY is a latent crash, not a
    quiet no-anchor. The restored 185delAG row must not be that.
    """
    from risk.carrier import coi_key_for_disease
    for entry in CARRIER_VARIANTS:
        coi_key_for_disease(entry["disease"])  # raises KeyError if unregistered


def test_both_founder_alleles_together_yield_two_findings_but_one_anchor():
    """END TO END -- the whole chain, not just the table.

    The panel-level tests above prove one rsID yields one row and that the two
    variants share an anchor. This proves the third link the other two only
    imply: run a genome carrying BOTH founder alleles het through
    `analyze_carriers` and confirm it surfaces two distinct clinical findings
    while presenting exactly one economic routing identity.

    Before the fix, both alleles were registered under rs80357906, so a single
    dosage emitted two carrier records for one biological event -- two
    findings from one variant. The failure mode now runs the other way: two
    real variants must not become two *prices*.
    """
    import pandas as pd
    from risk.carrier import analyze_carriers, coi_key_for_disease

    # Both are indels, so `alt_dosage` from the coordinate back-fill is the
    # only evidence that can produce a dose -- a bare genotype string returns
    # "indel_not_assessable" by design, which is the guard that stops an
    # unmeasured indel being reported as screened negative.
    both = pd.DataFrame(
        {"genotype": ["INS", "DEL"], "alt_dosage": [1, 1]},
        index=["rs80357906", "rs80357914"])
    res = analyze_carriers(both)

    # `tested` re-lists the same records, so scan only the outcome buckets.
    found = [r for bucket in ("affected", "carriers")
             for r in res[bucket]
             if r.get("rsid") in {"rs80357906", "rs80357914"}]
    assert len(found) == 2, (
        f"two real variants must surface as two findings: {found}")
    assert {r["rsid"] for r in found} == {"rs80357906", "rs80357914"}
    assert len({r["variant"] for r in found}) == 2, "distinct clinical events"

    # ...but exactly one economic identity, so the benefit cannot be booked
    # twice. Today that identity is None -- the anchor is unrouted -- which is
    # still one identity, and the assertion holds either way.
    anchors = {coi_key_for_disease(r["disease"]) for r in found}
    assert len(anchors) == 1, f"two findings must not book separately: {anchors}"
