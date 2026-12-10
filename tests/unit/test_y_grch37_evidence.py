# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The evidence for the GRCh37 Y lift (`docs/evidence/Y-GRCH37-LIFT.json`, D8d) is tied to the files it describes, and its page is its rendering.

The JSON holds what the committed tables say about themselves (recomputed here from the files) and run results on public genomes that cannot be re-run without those files; the second kind is checked for
the arithmetic it can be checked for: a summary against its rows, a floor verdict against the rule applied to its counts, a claim in words against the figure it names.
"""
from __future__ import annotations

import json

from core import y_phylogeny, y_reference
from tools.benchmark import validate_y_grch37 as V
from tools.benchmark import y_grch37_evidence as E

EVIDENCE = json.loads(E.JSON_PATH.read_text(encoding="utf-8"))


def test_the_recomputable_facts_are_what_the_committed_tables_give():
    assert EVIDENCE["lift"] == E.lift_facts()


def test_the_page_is_the_rendering_of_the_json():
    assert E.MD_PATH.read_text(encoding="utf-8") == E.render_markdown(EVIDENCE)


def test_the_lift_counts_add_up_and_match_the_rows_of_the_table():
    lf = EVIDENCE["lift"]
    c = lf["header_counts"]
    dropped = c["unmapped"] + c["other_contig_or_strand"] + c["ambiguous"] + c["collision"] + c["neither_allele"] + c["no_base"]
    assert c["lifted"] + dropped == c["positions"]
    assert lf["rows"] == c["lifted"] == len(y_phylogeny.grch37_lift())
    assert lf["round_trip"]["agree"] == lf["round_trip"]["markers"] == 10, "the seven T-lineage markers and three of the thirteen of D8e whose GRCh38 position is also a table position"


def test_the_sidecar_numbers_are_the_files():
    rb = EVIDENCE["lift"]["reference_bases"]
    assert rb["grch37_exceptions"] == len(y_reference.exceptions("grch37")) and rb["grch38_exceptions"] == len(y_reference.exceptions("grch38"))
    bc = EVIDENCE["lift"]["backbone_coordinates"]
    not_table = bc["rows"] - EVIDENCE["lift"]["round_trip"]["markers"]
    assert rb["grch37_positions"] == len(y_reference.positions("grch37")) == EVIDENCE["lift"]["rows"] + not_table, "the lift positions and the backbone coordinates that are not table positions"


def test_the_mens_summary_is_the_count_of_its_rows_and_the_claim_in_words_is_the_count():
    men = EVIDENCE["men"]
    assert men["summary"] == V.summarize(men["rows"]) and men["summary"]["men"] == len(men["rows"]) == 18
    with_reference = men["summary"]["grch37_with_reference_calls"]
    assert with_reference.get("diverge", 0) == 0, "the page says no man's GRCh37 call diverges from his GRCh38 call"


def test_each_genomes_floor_verdict_is_the_rule_applied_to_its_counts_and_the_result_says_the_same():
    for g in EVIDENCE["pgp"]["genomes"]:
        f = g["floor"]
        rule = f["frame_positions"] >= y_reference.MIN_POSITIONS and f["frame_megabases"] >= y_reference.MIN_MEGABASES
        assert f["cleared"] is rule, g["genome"]
        withheld = g["d8d"]["withheld"]
        assert (withheld is None) is rule, g["genome"]
        if withheld:
            assert withheld["positions"] == f["frame_positions"] and withheld["megabases"] == f["frame_megabases"]
            assert withheld["minimum_positions"] == y_reference.MIN_POSITIONS and withheld["minimum_megabases"] == y_reference.MIN_MEGABASES


def test_a_genome_below_the_floor_is_called_as_main_called_it_and_the_woman_is_not_given_a_lineage():
    """Withheld means the backbone only, which is what main reads on GRCh37: the same terminal clade. The woman's `partial` is the claim the page makes first."""
    for g in EVIDENCE["pgp"]["genomes"]:
        if g["d8d"]["withheld"] is not None:
            assert g["d8d"]["terminal"] == g["main"]["terminal"], g["genome"]
    women = [g for g in EVIDENCE["pgp"]["genomes"] if g["sex"]["call"] == "female"]
    assert len(women) == 1 and women[0]["woman"] is True and sum(1 for g in EVIDENCE["pgp"]["genomes"] if g["woman"]) == 1
    assert women[0]["d8d"]["status"] == "partial" and women[0]["d8d"]["terminal"] == "Unknown"
    assert women[0]["d8d_without_floor"]["status"] == "resolved", "the page's account of why the floor is applied here"


def test_the_backbone_coordinates_facts_are_the_file_and_the_table_agrees_where_it_names_a_lifted_position():
    from core import y_coordinates
    bc = EVIDENCE["lift"]["backbone_coordinates"]
    assert bc["rows"] == len(y_coordinates._by_marker()) == bc["ensembl_rows"] + bc["chain_rows"] and bc["chain_rows"] == 13
    assert sorted((n["marker"], n["table_marker"], n["clade"]) for n in bc["chain_rows_the_table_also_names"]) == [("M1530", "CTS874", "O"), ("M232", "M2188", "N"), ("M3242", "PF2849", "G")]


def test_the_men_whose_grch38_call_moved_are_rows_of_the_table_and_the_nodes_that_contradicted_were_real_backbone_nodes():
    from ancestry import y_haplogroup as Y
    d8e, rows = EVIDENCE["d8e"], {r["sample"]: r for r in EVIDENCE["men"]["rows"]}
    assert {c["sample"]: c["by"] for c in d8e["changed"]} == {"HG00403": "D8e", "HG00406": "D8e", "HG00409": "D8e", "HG01882": "E-258", "HG01885": "E-258", "HG01589": "E-258"}
    for c in d8e["changed"]:
        r = rows[c["sample"]]
        assert c["after"] == r["grch38_gvcf"]["terminal"] and c["grch37"] == r["grch37_with_reference_calls"]["terminal"] and c["before"] in ("K2", "CT", "IJ")
    nodes = {n["haplogroup"]: {m[0] for m in n["markers"]} | set(n.get("withheld_markers", [])) for n in Y._iter_nodes(Y.HAPLOGROUP_TREE)}
    for b in d8e["backbone_check"]:
        assert b["node"] in nodes and all(item.split(":")[0] in nodes[b["node"]] for item in b["evidence"]), b
    assert {b["node"] for b in d8e["backbone_check"]} == {"E", "J", "O"}, "the nodes whose markers read ancestral for men of their clade, before E-258 withheld six votes"
    withheld = {(n["haplogroup"], m) for n in Y._iter_nodes(Y.HAPLOGROUP_TREE) for m in n.get("withheld_markers", [])}
    for b in d8e["backbone_check"]:
        for item in b["evidence"]:
            name, state = item.split(":")
            if state.endswith("\u2013"):                               # a marker that read ancestral for a man of the node's clade is withheld now
                assert (b["node"], name) in withheld or name in {"M155"}, (b, name)
    # the three men that stopped above their GRCh37 call are no longer: no man's GRCh38 call is shallower than his GRCh37 call
    assert [r["sample"] for r in rows.values() if r["vs_grch38_grch37_with_reference_calls"] == "a_deeper"] == []
