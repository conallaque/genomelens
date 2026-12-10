# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The PUBLIC demonstration report (report/public_export.py): the findings-first design rendered from an allowlist. Each private element
is ABSENT from the public HTML (not hidden), the figures are the private report's own, and nothing internal leaks."""
import json
import re

import pytest

from report.findings_first import render_findings_first
from report.public_export import PUBLIC_NOTICE, is_public, payload_from_json, public_sources


@pytest.fixture(scope="module")
def payload():
    from report.payload import build_report_payload, payload_to_json
    from tools.econ_reference_scenario import build
    b = build()
    p = build_report_payload(b["economics_result"], b["voi_result"], b["personal_econ"], {}, substitution_econ=b["substitution_econ"],
                             reproductive_econ=b["reproductive_econ"], reproductive_risk_costs=b["reproductive_risk_costs"],
                             metadata={"is_synthetic": True, "build_id": "GENOMELENS-BUILD: abc1234+dirty"})
    return p, json.loads(payload_to_json(p))


def _text(html):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_the_payload_rebuilds_from_its_json(payload):
    p, d = payload
    assert render_findings_first(payload_from_json(d)) == render_findings_first(p)


def test_private_elements_are_absent_from_the_public_report(payload):
    p, _ = payload
    priv, pub = render_findings_first(p), render_findings_first(p, public=True)
    assert "abc1234" in priv and "abc1234" not in pub                                  # build stamp
    assert "Assumptions log" in priv and "Assumptions log" not in pub                   # numbered assumptions
    assert "Evidence foundation" in priv and "Evidence foundation" not in pub           # registry counts, not merely hidden
    assert "registered parameters" not in pub and "display:none" not in pub
    assert "Methods &amp; provenance" not in pub and "economics-payload.json" not in pub
    assert 'class="pvt-id"' not in pub and "Inputs: " not in _text(pub)
    assert "complement of products" not in pub                                          # pooling mechanics
    assert not is_public()                                                              # the switch is reset after rendering


def test_the_public_report_carries_the_notice_and_the_same_figures(payload):
    p, _ = payload
    priv, pub = _text(render_findings_first(p)), _text(render_findings_first(p, public=True))
    assert PUBLIC_NOTICE in _text(render_findings_first(p, public=True).replace("&#x27;", "'"))
    money = lambda t: set(re.findall(r"-?\$[\d,]+(?:\.\d+)?", t))
    assert money(pub) <= money(priv) | {"$100,000"}, money(pub) - money(priv)          # no figure the private report does not print


def test_only_the_citable_part_of_a_source_is_public():
    s = "Pediatric registry row ped064 (modeled); De Graaff 2017 Markov model (PMID 29442300) re-run at 3% (econ/hfe_degraaff2017.py)"
    assert public_sources(s) == "PMID 29442300"
    assert public_sources("https://example.org/a; doi:10.1016/j.jaci.2009.03.036") == "https://example.org/a; doi:10.1016/j.jaci.2009.03.036"
    assert public_sources("an internal row") == ""


def test_a_public_donor_gets_no_lifestyle_directive_and_a_personal_input_keeps_it():
    """V1 public policy at the source: the evidence-qualified finding stays, the curated directive about a public donor does not."""
    from report.payload import FindingEconomics, withhold_public_donor_directives
    rows = [FindingEconomics(finding_id="w", display_name="Slow-Wave Sleep Depth", category="Wellness Genetics",
                             action_summary="Limit caffeine — adenosine builds up more. Protect 7-9 h sleep window.", evidence_confidence="low"),
            FindingEconomics(finding_id="c", display_name="CYP2C19 poor metabolizer", category="Pharmacogenomics",
                             action_summary="Avoid clopidogrel; use an alternative P2Y12 inhibitor")]

    class Pub:
        publishable = True

    class Personal:
        publishable = False
    pub = withhold_public_donor_directives(rows, Pub())
    assert pub[0].action_summary == "" and pub[0].display_name == "Slow-Wave Sleep Depth" and pub[0].evidence_confidence == "low"
    assert pub[1].action_summary.startswith("Avoid clopidogrel")                        # a clinical decision is not a lifestyle directive
    assert withhold_public_donor_directives(rows, Personal())[0].action_summary.startswith("Limit caffeine")


def test_the_public_cover_names_the_sample_not_the_input_file_and_the_title_has_no_file(payload):
    import dataclasses
    p, _ = payload
    p = dataclasses.replace(p, metadata=dataclasses.replace(p.metadata, input_label="HG003_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
                                                             is_synthetic=False))
    pub = render_findings_first(p, public=True)
    assert "benchmark.vcf" not in pub and "public benchmark genome HG003" in pub
    assert "<title>GenomeLens demonstration report &mdash; public benchmark genome</title>" in pub
    assert "operator" not in _text(pub) and "my.pgp-hms.org/profile" not in pub
    assert "Is whole-genome sequencing worth it?" not in pub and "Strategy frontier" not in pub     # v1 D14: internal package only
