# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A generic illustration's figures pass parity only with the visible badge."""
from tools import econ_parity as EP
from report import econ_anchor as EA


def _kinds(html):
    art = EP._Artifact("x.html", html, whole_scope=True)
    t = art.doc.text
    out = []
    for m in EP._MONEY.finditer(t):
        k = "ILLUSTRATIVE" if art.is_illustrative(m.start(), m.end()) else "UNMATCHED"
        out.append(k)
    return out


def test_a_badged_illustration_is_accepted():
    html = (f'<div{EA.ILLUSTRATIVE}><div>ILLUSTRATION: a generic cohort model, '
            'not this genome\'s value, in no total.</div><p>Standard care $29,387</p></div>')
    assert _kinds(html) == ["ILLUSTRATIVE"]


def test_an_unbadged_container_is_not_exempt():
    html = f'<div{EA.ILLUSTRATIVE}><p>Standard care $29,387</p></div>'
    assert _kinds(html) == ["UNMATCHED"]
