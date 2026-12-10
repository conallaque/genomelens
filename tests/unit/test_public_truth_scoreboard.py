# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The scoreboard's counting rules on synthetic rows: a wrong phenotype is a stated phenotype that differs from CPIC's, never an Indeterminate one."""
from tools.benchmark import public_truth_scoreboard as SB


def row(gene, p_out, g_out, p_ph, g_ph, truth=("NM",), sample="S1"):
    def ok(state):
        return None if state in (None, "IND") else state in truth
    return {"sample": sample, "gene": gene, "pharmcat": {"outcome": p_out}, "genomelens": {"outcome": g_out},
            "phenotype": {"truth": list(truth), "pharmcat": p_ph, "genomelens": g_ph, "pharmcat_ok": ok(p_ph), "genomelens_ok": ok(g_ph)}}


def test_wrong_indeterminate_and_not_stated_are_counted_apart():
    t = SB.tally([row("TPMT", "match", "no_diplotype_stated", "NM", "IM"), row("CYP2B6", "differs", "alternatives_listed", "IND", None, sample="S2")])
    gl, pc = t["total"]["genomelens"], t["total"]["pharmcat"]
    assert gl["phenotype_wrong"] == 1 and gl["phenotype_not_stated"] == 1 and gl.get("phenotype_correct", 0) == 0
    assert pc["phenotype_correct"] == 1 and pc["phenotype_indeterminate"] == 1 and pc.get("phenotype_wrong", 0) == 0
    assert gl["exact"] == 0 and pc["exact"] == 1 and gl["no_call"] == 2 and pc["called"] == 2


def test_per_person_means_use_the_people_in_the_set():
    t = SB.tally([row("TPMT", "match", "match", "NM", "NM", sample="A"), row("CYP2B6", "match", "no_call", "NM", "NM", sample="A"), row("TPMT", "match", "match", "NM", "NM", sample="B")])
    assert t["samples"] == 2 and t["per_person"]["genomelens"]["genes_called"] == 1.0 and t["per_person"]["genomelens"]["no_calls"] == 0.5


def test_a_truth_the_tables_do_not_translate_is_not_scored_for_phenotype():
    r = row("CYP2B6", "match", "match", "NM", "NM")
    r["phenotype"]["truth"] = None
    assert "phenotype_scoreable" not in SB.tally([r])["total"]["pharmcat"]


def test_leakage_check_reports_a_test_sample_outside_the_exclusion_set(tmp_path):
    import hashlib
    ped = "fam id fa mo sex pop\nF A 0 0 1 X\nF B A C 1 X\nF C 0 0 2 X\nF D 0 0 1 X\n"
    seed = {"B"}
    excluded = seed | SB.first_degree_relatives({"A": ("0", "0"), "B": ("A", "C"), "C": ("0", "0"), "D": ("0", "0")}, seed)
    assert excluded == {"A", "B", "C"}
    table = tmp_path / "t.json"
    import json
    table.write_text(json.dumps({"provenance": {"excluded_ids_sha256": hashlib.sha256("\n".join(sorted(excluded)).encode()).hexdigest()}}))
    r = SB.leakage_check(table, ped, {"set": {"B", "D"}}, seed)
    assert r["hash_matches"] and r["test_samples_outside_the_exclusion_set"] == {"set": ["D"]}


def test_the_ugt1a1_rule_drops_star60_only_from_the_truth():
    assert SB.ugt1a1_adjusted_match("*60/*28", "*1/*80+*28")
    assert SB.ugt1a1_adjusted_match("(*28 + *60)/(*28 + *60)", "*80+*28/*80+*28")
    assert not SB.ugt1a1_adjusted_match("(*28)/(*28 + *60)", "*1/*80+*28")


def test_the_slco1b1_rule_ignores_unassayed_extra_alleles_but_not_assayed_ones():
    b = SB.SLCO_388
    defs = {"*14": {"sites": [{"position": b}, {"position": 463}]}, "*37": {"sites": [{"position": b}]}, "*20": {"sites": [{"position": b}, {"position": 999}]}}
    assayed = {b, 463}
    assert SB.slco1b1_adjusted_match("*1/*1", "*37/*37", defs, assayed)           # a consensus *1 does not assert 388 is absent
    assert SB.slco1b1_adjusted_match("*1B/*1B", "*20/*37", defs, assayed)         # 999 is not assayed
    assert not SB.slco1b1_adjusted_match("*1/*1", "*1/*14", defs, assayed)        # 463 is assayed


def test_rule_3_maps_the_retired_slco1b1_names():
    b = SB.SLCO_388
    defs = {"*15": {"sites": [{"position": b}, {"position": 521}]}, "*20": {"sites": [{"position": b}, {"position": 999}]}}
    assert SB.slco1b1_adjusted_match("*1/*17", "*1/*15", defs, {b, 521})
    assert SB.slco1b1_adjusted_match("*1/*21", "*1/*20", defs, {b, 521, 999})


def test_a_region_bed_that_misses_a_defining_site_fails_loudly(tmp_path):
    import pytest

    from tools.benchmark import public_truth_pgx as G
    sites = {"DPYD": [("1", 100), ("1", 5000)]}
    bed = tmp_path / "r.bed"
    bed.write_text("chr1\t50\t200\n")
    assert G.bed_gaps(bed, sites) == {"DPYD": [("1", 5000)]}
    with pytest.raises(SystemExit, match="leaves out defining sites"):
        G.assert_bed_covers(bed, sites)
    bed.write_text("chr1\t50\t200\nchr1\t4000\t5000\n")
    G.assert_bed_covers(bed, sites)                 # covered, including a site at the last base of an interval


def test_the_current_region_bed_covers_every_defining_site(tmp_path):
    from tools.benchmark import public_truth_pgx as G
    bed = tmp_path / "r.bed"
    bed.write_text("".join(f"{c}\t{s - 1}\t{e}\n" for c, s, e in G.regions()))
    G.assert_bed_covers(bed)


def test_e960_flags_truth_alleles_outside_cpic_and_ignores_retired_slco_names():
    from tools.benchmark import public_truth_fair as F
    assert F.outside_cpic("UGT1A1", "*60/*28") == ["*60"]
    assert F.outside_cpic("UGT1A1", "*1/*28") == []
    assert F.outside_cpic("SLCO1B1", "*1/*21") == []          # retired name mapped to *20 first
    assert F.outside_cpic("DPYD", "c.1905+1G>A het") == []     # variant-count genes are not affected
    rows = [{"sample": "S", "gene": "UGT1A1", "pharmcat": {"outcome": "match"}, "genomelens": {"outcome": "match"}, "phenotype": {"truth": None}, "not_comparable": ["*60"], "getrm": "*60/*28"}]
    from tools.benchmark import public_truth_scoreboard as B
    t = B.tally(rows, True)["total"]
    assert t["not_comparable"] == 1 and t["pharmcat"].get("exact", 0) == 0 and t["genomelens"].get("exact", 0) == 0
    assert B.tally(rows, False)["total"]["pharmcat"]["exact"] == 1


def test_pharmcat_runner_can_drop_absent_to_ref_for_the_sensitivity_arm(tmp_path, monkeypatch):
    """The variants-only sensitivity arm runs PharmCAT's preprocessor without --absent-to-ref; the default keeps it."""
    from tools.benchmark import public_truth_pharmcat as P
    seen = []

    class Done:
        stdout = None

    monkeypatch.setattr(P, "pharmcat_dir", lambda: tmp_path)
    monkeypatch.setattr(P, "java_bin", lambda: "java")
    monkeypatch.setattr(P.subprocess, "Popen", lambda *a, **k: type("Q", (), {"stdout": None, "wait": lambda self: 0})())
    monkeypatch.setattr(P.subprocess, "run", lambda cmd, **k: seen.append(list(cmd)) or Done())
    for flag in (True, False):
        seen.clear()
        P.run_sample("S1", tmp_path / f"c{flag}", None, absent_to_ref=flag)
        pre = [c for c in seen if any("pharmcat_vcf_preprocessor" in str(x) for x in c)]
        assert pre and (("--absent-to-ref" in pre[0]) is flag)


def test_leakage_run_skips_the_v1_manifest_when_it_is_absent_and_takes_sealed_ids_from_a_file(tmp_path):
    """The unseen v1 manifest is not in every checkout; the sealed v2 IDs live outside the repository and join the seed from a file."""
    import json
    assert not (SB.ROOT / "validation/public_truth/unseen_manifest.json").exists()
    ped = tmp_path / "ped.txt"
    ped.write_text("fam ind pat mat sex\\nf1 HG00001 0 0 1\\nf1 HG00002 0 0 2\\n".replace("\\n", "\n"))
    table = tmp_path / "t.json"
    table.write_text(json.dumps({"provenance": {"excluded_ids_sha256": "x"}}))
    sealed = tmp_path / "sealed.txt"
    sealed.write_text("HG00001 HG00002\n")
    without = SB.run_leakage(table, ped)
    with_ids = SB.run_leakage(table, ped, sealed)
    assert "unseen v1 manifest not in this checkout" in without["skipped"] and "no sealed seed list given" in without["skipped"]
    assert with_ids["skipped"] == ["unseen v1 manifest not in this checkout"]
    assert with_ids["rebuilt_hash"] != without["rebuilt_hash"] and "unseen_sealed_list" in with_ids["test_samples_outside_the_exclusion_set"]
    assert with_ids["test_samples_outside_the_exclusion_set"]["unseen_sealed_list"] == []
