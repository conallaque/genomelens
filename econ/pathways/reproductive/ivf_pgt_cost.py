# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The cost of acting on a carrier result by IVF with preimplantation testing, sourced (route 09, lane B, B11, 2026-11-24).

WHY THIS EXISTS. The reproductive arm books the benefit of averting an affected birth, and until now it booked nothing for averting one: preventing the birth is neither free nor passive. It takes IVF with
preimplantation genetic testing for monogenic disease (PGT-M), prenatal diagnosis with a decision after it, donor gametes, or forgoing conception. A net figure that charged the partner panel and
nothing else priced finding out and not acting (see `reproductive_value.AVERT_COST_UNSOURCED`, which names the gap this module closes). The arm refused to publish a net figure and reported a break-even
instead, because no price for acting was registered anywhere.

THE PRICE. Combs et al., F&S Reports 2023 (PMID 37719105, open access, read in full text), a US cost-effectiveness model of IVF with PGT-M against the lifetime care of an affected child, give "IVF + PGT-M cost to
live birth" as 29,609 USD in 2021 dollars (their Table 1). The figure is theirs, built from nine published sources: stimulation medications, monitoring, oocyte retrieval, fertilization, PGT analysis,
vitrification and embryo transfer, with the cost of a live birth taken as the chance of success times the cost of each successive attempt for up to three single euploid transfers (per-transfer and
cumulative live-birth rates from Pirtea 2021, patients 18 to 45, mean age 35.4 at first retrieval). Natural conception is costed at zero, so the whole figure is the incremental cost of acting. The paper
states that several sources quote 30,000 USD or more for an unaffected live birth.

WHAT KIND OF NUMBER IT IS, SO IT IS USED AS ONE.
  * It is the cost of ONE USE of the averting pathway, as the legacy arm needs it (`expected_avert_episodes x AVERT_COST_USD`).
  * It is an UPPER BOUND for the pathway mix, not its average. IVF with PGT-M is the most expensive of the routes that avert an affected birth; prenatal diagnosis, donor gametes and forgoing conception
    cost less and have no registered price here. Schofield 2023 (PMID 36789890) assumes 59% of at-risk couples take IVF with PGT and does not say how the rest divide. Charging every averting couple the IVF
    price therefore makes a net benefit a LOWER BOUND, which is the conservative direction and the one this engine states.
  * It is an average of published charges and prices, not a measured cost for one clinic, and it leaves out insurance coverage (the source says so) and any couple that needs more than three transfers (the
    source says its model understates those). PGT-M is taken as 100% effective, as the source takes it.
  * Its own deterministic range is plus or minus 20%, which the source applied to costs with no published range. That is a sensitivity range, not an estimate of the true spread, and it is carried under
    that name.
  * Plausibility, not a second source for the same quantity: Katz 2011 (PMID 21130988) found a median per-person cost of 24,373 USD for an IVF group and 61,377 USD per successful outcome among women being
    treated for infertility, whose success rates are lower than those of fertile carrier couples; the 29,609 USD figure sits between the two.

Figures quoted from other papers are written "N USD" in text, never with a dollar sign: the dollar sign is reserved for money this engine computed and placed in the payload (a test scrapes rendered HTML for
dollar figures and requires each to trace to a payload value).
"""
from __future__ import annotations

from econ.parameters import currency as _currency

SOURCE_PMID = "37719105"
SOURCE_DOI = "10.1016/j.xfre.2023.06.001"
SOURCE = "Combs et al. (2023) F&S Reports, Table 1 'IVF + PGT-M cost to live birth' — PMID:37719105 doi:10.1016/j.xfre.2023.06.001"
CORROBORATION = ("Katz et al. (2011) Fertil Steril — PMID:21130988 doi:10.1016/j.fertnstert.2010.11.026 (median per-person cost, IVF group, infertility patients)",)
JURISDICTION = "US"
CURRENCY_YEAR = 2021
#: As the source states it, in 2021 US dollars.
COST_TO_LIVE_BIRTH_2021_USD = 29_609.0
#: Restated to the engine's price year with its own index (decision D-038), like every dated cost.
COST_PER_USE_USD = round(_currency.inflate_usd(COST_TO_LIVE_BIRTH_2021_USD, CURRENCY_YEAR), 2)
#: The source's own deterministic sensitivity range for a cost with no published range.
SENSITIVITY_FRACTION = 0.20
COST_PER_USE_RANGE_USD = (round(COST_PER_USE_USD * (1.0 - SENSITIVITY_FRACTION), 2), round(COST_PER_USE_USD * (1.0 + SENSITIVITY_FRACTION), 2))
#: Share of at-risk couples who take IVF with PGT in the model the arm's averting share comes from (Schofield 2023, PMID 36789890). Carried for the record; the arm charges the IVF price on every
#: averting couple (see the module note), so this share is not used to scale the charge.
IVF_PGT_SHARE_OF_AT_RISK_COUPLES = 0.59
TIER = "derived_from_published"
BASIS = "published_upper_bound_every_averting_couple_takes_ivf_pgt_m"

NOTE = (
    "COST OF ONE USE OF THE AVERTING PATHWAY: IVF with preimplantation genetic testing (PGT-M) to one unaffected live birth, 29,609 USD in 2021 dollars "
    "(Combs 2023, PMID 37719105; an aggregate of nine published US sources: medications, monitoring, retrieval, fertilization, PGT analysis, vitrification, "
    "embryo transfer, up to three euploid transfers), restated to the price year. AN UPPER BOUND FOR THE PATHWAY MIX: IVF with PGT-M is the costliest route "
    "that averts an affected birth, and every averting couple is charged it, so the net benefit is a LOWER BOUND. WHAT STAYS UNSOURCED: how averting couples "
    "divide among IVF with PGT-M (59% of at-risk couples in Schofield 2023), prenatal diagnosis, donor gametes and forgoing conception, and the prices of "
    "the cheaper routes; insurance coverage is not modeled and a couple needing more than three transfers is not counted (both as the source states). "
    "Plus or minus 20% is the source's own sensitivity range, not an estimate of the true spread.")


#: One sentence for a page, with no money in it (a rendered dollar figure must trace to a payload value).
DISPLAY_NOTE = ("Every scenario charges each couple that averts an affected birth the published US price of IVF with embryo testing, the costliest of the routes "
                "that avert a birth, so each scenario is a lower bound on that side.")


def as_dict() -> dict:
    """The component as the payload carries it."""
    return {"cost_per_use": COST_PER_USE_USD, "as_published": COST_TO_LIVE_BIRTH_2021_USD, "currency_year": CURRENCY_YEAR, "jurisdiction": JURISDICTION,
            "range": {"low": COST_PER_USE_RANGE_USD[0], "high": COST_PER_USE_RANGE_USD[1], "basis": "the source's plus or minus 20% sensitivity range for a cost with no published range",
                      "tier": "assumption_range"},
            "tier": TIER, "basis": BASIS, "source": SOURCE, "corroboration": list(CORROBORATION), "note": NOTE}
