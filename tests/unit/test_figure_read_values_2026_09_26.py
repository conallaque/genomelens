# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A value read off a source's published figure (closure pass, 2026-09-28).

Spencer 2022's FH value at 45 was read from Figure 3, which plots the ICER by
age; its QALY gain was then back-calculated as the held $200 test cost over
that ICER. That is not an independently sourced health effect, and the
figure-reading record is not in this repository, so the engine no longer
values FH above the source's printed ages (20 and 35). The finding is kept;
its NMB at 45 is unquantified, with the reason.
"""
from econ import modeled_total as MT

WTP = 100_000.0


def test_no_value_is_back_calculated_from_a_figure_read_icer():
    row = {"kind": "coi", "gene": "LDLR", "label": "LDLR familial hypercholesterolemia",
           "coi_key": "CAD", "condition": "CAD", "econ_inert": False, "clinical_state": ""}
    out = MT.build(disease_rows=[row], fwe_rows=[], pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0,
                   alt_wtp=None, sex="male", age=45)
    assert not [x for x in out["decisions"] if x["decision"] == "carrier_fh"]
    (e,) = [x for x in out["excluded"] if "LDLR" in str(x.get("label"))
            and "Spencer 2022 prints" in str(x.get("reason"))]
    assert "back-calculated" in e["reason"]
    assert not any(cv.digitized_ages for cv in MT.CARRIER_VALUES if cv.key == "carrier_fh")
