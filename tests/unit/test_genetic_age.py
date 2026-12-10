# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).


def test_the_telomere_panel_declares_that_it_is_not_independent():
    """The report showed 84th-percentile longevity above 84th-percentile
    telomere, reading as two findings that agree. It is one finding.

    Both telomere variants (rs2736100, rs9420907) are also longevity
    variants. Re-weighting them for a telomere-specific reading is fine;
    presenting the result beside the composite as separate evidence is not.
    """
    import pandas as pd
    from wellness.genetic_age import (LONGEVITY_VARIANTS, TELOMERE_VARIANTS,
                                      analyze_genetic_age)

    lon = {v[0] for v in LONGEVITY_VARIANTS}
    tel = {v[0] for v in TELOMERE_VARIANTS}
    assert tel <= lon, "panels have diverged; update the note below"

    r = analyze_genetic_age(pd.DataFrame(
        {"genotype": ["CC", "CC"]}, index=["rs2736100", "rs9420907"]))
    assert r["telomere_is_subset_of_longevity"] is True
    assert r["telomere_longevity_shared_variants"] == sorted(tel)
    assert "not independent corroboration" in r["component_note"]
