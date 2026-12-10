# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).


def test_a_parenthesized_code_reference_is_not_a_readers_words_e12():
    """E-12: a reason printed "each with its own id (`pgx_pathways.SECONDARY_DECISIONS`)", a module and a constant. The page-writing boundary drops
    a parenthesized dotted code name and leaves the sentence whole."""
    from report.reader_text import reader_text
    out = reader_text("<p>two decisions, each with its own id (`pgx_pathways.SECONDARY_DECISIONS`). The value stays withheld.</p>")
    assert "SECONDARY_DECISIONS" not in out and "pgx_pathways" not in out and "its own id. The value stays withheld." in out
    assert "(`" not in reader_text("<p>a (`econ.parameters.params`) and (`a_b.C`) test</p>")


def test_the_routing_rule_names_no_code_identifier_e12():
    """E-12: the routing table's rule printed `intentionally_unpriced` and `quantifiable_conditionally` in backticks, the engine's route names."""
    from econ.qualification.finding_routing import summary
    rule = summary()["interpretation_rule"]
    assert "`" not in rule and "_" not in rule and "intentionally unpriced" in rule and "quantifiable conditionally" in rule


def test_a_verdict_is_cut_at_a_word_never_inside_one_e04(monkeypatch):
    """E-04: the ledger cut a reason at 300 characters wherever the 300th fell ("... the decision model measured no effe"). A cut now ends at a word
    boundary with an ellipsis and never leaves a parenthesis open."""
    from report.reader_text import cut_at_word
    text = "the decision model measured no effect of the genotype on the outcome " * 8
    for n in (40, 57, 120, 300):
        out = cut_at_word(text, n)
        assert out.endswith("…") and len(out) <= n + 1 and out[:-1].split()[-1] in text.split(), n
    assert cut_at_word("short", 300) == "short"
    assert "(" not in cut_at_word("a long reason that goes on and on (TOPIC, PMID 26072396 and more words", 40)


def test_the_ledger_cuts_a_long_reason_at_a_word_e04(monkeypatch):
    import re

    from econ.totals import projected_value as _pv  # noqa: F401
    from report.pages.economics.tables import build_qualified_economics_html
    from tools.econ_reference_scenario import build
    sc = build()
    q = sc["qualified"]
    r = next(r for r in q.results if r.value is None)
    long = ("Clinically actionable and not valued: this pathway's probability tree records no p_rx, p_adr, rrr or adr_cost, and a constant is not "
            "substituted for a missing parameter, so the row stays without a figure until each is sourced from a trial or a guideline. " * 3)
    orig = type(r).reason
    monkeypatch.setattr(type(r), "reason", property(lambda self: long if self is r else orig.fget(self)))
    html = build_qualified_economics_html(q)
    cuts = [m.group(1) for m in re.finditer(r"(Clinically actionable and not valued[^<]*…)", html)]
    assert cuts and all(c[:-1].split()[-1] in long.split() for c in cuts)
