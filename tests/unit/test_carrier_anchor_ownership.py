# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An anchored carrier disease must be carrier-OWNED, or book nothing.

`CARRIER_COI_KEY` declares an economic anchor per carrier disease.
`carrier_clinical.CLINICAL_CONTEXTS` separately declares which pathway OWNS
each disease -- the mechanism that stops two sections pricing one genotype.

Measured 2026-09-22: four diseases are anchored and only ONE is carrier-owned.

    Hereditary Hemochromatosis (HH, type 1)   IronOverload   CARRIER      ok
    Celiac Disease Susceptibility             Celiac         GUT          !
    Broad Autoimmunity Susceptibility ...     Autoimmune     IMMUNOGENETICS !
    Hereditary Breast/Colon/Prostate/...      Pathogenic     NONE         !

No money moves today -- the carrier economics refuse all three for other
reasons, verified by running a synthetic carrier through
`analyze_health_economics` and finding zero booked value. So this is a
LATENT double-count, not a live one. The danger is precisely that: the
anchors look active, and any future change that lets anchored carrier rows
book would double-price three genotypes against the sections that own them,
with nothing in the diff to show it.
"""
import pandas as pd
import pytest

from risk.carrier import CARRIER_COI_KEY, CARRIER_VARIANTS
from risk.carrier_clinical import CLINICAL_CONTEXTS

_OWNER_BY_DISEASE = {str(getattr(c, "disease", "")): str(getattr(c, "owner", ""))
                     for c in CLINICAL_CONTEXTS.values()}

#: Anchored but owned elsewhere, as measured. Inert today. Listed explicitly
#: so a fourth one fails rather than joining quietly.
_KNOWN_NOT_CARRIER_OWNED = {
    "Celiac Disease Susceptibility",
    "Broad Autoimmunity Susceptibility (T1D, RA, lupus, Graves')",
    "Hereditary Breast/Colon/Prostate/Kidney Cancer Susceptibility",
}


def _carrier_econ_findings():
    rows = {}
    for e in CARRIER_VARIANTS:
        if not CARRIER_COI_KEY.get(e["disease"]):
            continue
        a = str(e["pathogenic_allele"])
        rows[e["rsid"]] = ({"genotype": a + "ACGT".replace(a.upper(), "")[0]}
                           if len(a) == 1
                           else {"genotype": a, "alt_dosage": 1})
    from econ.health_economics import analyze_health_economics
    from risk.carrier import analyze_carriers
    cr = analyze_carriers(pd.DataFrame.from_dict(rows, orient="index"))
    return analyze_health_economics({}, None, carrier_result=cr)[
        "findings_with_economics"]


def test_no_new_disease_is_anchored_without_carrier_ownership():
    """The allowlist is deliberately explicit: adding to it should be a
    visible decision, because each entry is a genotype two sections could
    price."""
    offenders = {}
    for disease, anchor in CARRIER_COI_KEY.items():
        if not anchor:
            continue
        owner = _OWNER_BY_DISEASE.get(disease, "<no clinical context>")
        if "CARRIER" in owner:
            continue
        if disease in _KNOWN_NOT_CARRIER_OWNED:
            continue
        offenders[disease] = f"{anchor} but owned by {owner}"
    assert not offenders, (
        f"anchored in the carrier table but owned elsewhere: {offenders}")


def test_the_known_mismatches_still_book_nothing():
    """THE ONE THAT MATTERS. The allowlist above is only tolerable while the
    mismatch is inert. The moment an anchored, non-carrier-owned disease
    books a dollar, it is being priced twice."""
    booked = [f for f in _carrier_econ_findings()
              if ((f.get("outcome_value") or 0) or (f.get("qaly_gain") or 0))
              and str(f.get("condition")) in _KNOWN_NOT_CARRIER_OWNED]
    assert not booked, (
        "a carrier disease owned by another pathway has started booking "
        "value, so one genotype is now priced by two sections: "
        + ", ".join(str(f.get("condition")) for f in booked))


def test_the_carrier_owned_disease_is_still_the_one_that_may_book():
    """Vacuity guard: if nothing anywhere may book, the test above passes
    for the wrong reason."""
    carrier_owned = [d for d, o in _OWNER_BY_DISEASE.items() if "CARRIER" in o]
    assert carrier_owned, "no disease is carrier-owned; ownership is vacuous"
    assert any(CARRIER_COI_KEY.get(d) for d in carrier_owned), (
        "the carrier-owned disease has no anchor, so the carrier economics "
        "cannot route anything at all")


@pytest.mark.parametrize("disease", sorted(_KNOWN_NOT_CARRIER_OWNED))
def test_each_allowlisted_mismatch_still_exists(disease):
    """If a mismatch is resolved, it must leave the allowlist -- a stale
    exemption hides the next real one."""
    assert CARRIER_COI_KEY.get(disease), (
        f"{disease!r} is allowlisted as an anchored mismatch but is no "
        f"longer anchored; remove it from the allowlist")
