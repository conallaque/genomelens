# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The authored urologic readings and what the engine does with them.

SYNTHETIC GENOTYPES -- NOT A REAL PERSON. Every variant below is a ClinVar record cut from the vendored per-gene snapshots; no genome is read.

A READING (data/urologic/readings/uro_<id>.json) is authored text plus the variant class that counts as the condition, tied to evidence rows. This file pins:

  * every reading passes the checker (tools/uro_readings.py): claims belong to the record and exist in the dossier's evidence.csv, every number in a sentence is
    in a cited row, plain-language rules, the deletion statement where deletions may cause the condition;
  * every production-eligible record of the evidence table has a reading, or is listed here with a written reason;
  * the registry (conditions.json) and the section manifest (section.json) are exactly what the readings produce, and the 21 original conditions are untouched;
  * the engine routes each inheritance pattern as the pre-registration says (one copy, two copies, two different variants, a hemizygous male) on real
    snapshot variants, and a pathogenic variant outside a reading's filter is listed but never headlined as the condition;
  * a filter that names a variant class counts only that class (checked from the annotation, not from the matcher).
"""
from __future__ import annotations

import hashlib
import json
import re

import pytest

from risk.gene_detection import analyze_gene_detection, detect, load_registry
from risk.gene_detection.detect import _req_matches
from tools import build_urologic_conditions as B
from tools import uro_readings as U

HDR = "##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
READINGS = sorted(U.READINGS_DIR.glob("uro_*.json"))
RECORDS = {U.record_id(r): r for r in U.production_records()}

#: digest of the 21 conditions that existed before the urologic section (canonical JSON): the urologic build must leave them byte for byte as they were
#: conditions added to the default section after the urologic stage (2026-11-28, maple syrup urine disease, E3 deficiency, and the two pulmonary arterial hypertension conditions): not among the 21 original ones, and the recessive ones read phase like the urologic family
LATER_MAIN_CONDITIONS = frozenset({"msud_bckdha", "msud_bckdhb", "msud_dbt", "dld_e3", "pah", "pah_eif2ak4"})
ORIGINAL_CONDITIONS_SHA256 = "214332055670d249bad6c8ced975acbc94eb9958e3317c5b7597a234d57078cd"  # re-pinned 2026-12-02 (RC7 D-A-201): min_exon_fraction 0.9 and explicit deletions_not_assessed on the original conditions; earlier re-pinned 2026-11-28 (R3): the HHT rule text gained the pulmonary arterial hypertension sentence and the GDF2 blind spot was reworded (Welch 2023); earlier re-pin 2026-10-23: American spelling (the project's rule)

#: production-eligible records that have no reading, with the reason. Empty is the goal: a record with no reading produces no section entry at all.
NO_READING: dict[str, str] = {}


def _read(path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


# ── the checker, applied to every file ───────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("path", READINGS, ids=lambda p: p.stem)
def test_every_reading_passes_the_checker(path):
    problems = U.check_reading(_read(path))
    assert not problems, problems


def test_every_production_record_has_a_reading_or_a_written_reason():
    have = {_read(p)["id"] for p in READINGS}
    missing = [rid for rid in RECORDS if rid not in have and rid not in NO_READING]
    assert not missing, f"production-eligible records without a reading: {missing}"
    assert all(rid in RECORDS for rid in NO_READING), "NO_READING names a record that is not production-eligible"
    assert all(reason.strip() for reason in NO_READING.values())


def test_a_sex_limited_dominant_reading_must_say_what_the_other_sex_is_told():
    obj = _read(U.READINGS_DIR / "uro_hoxb13.json")
    assert not U.check_reading(obj)
    only = json.loads(json.dumps(obj))
    del only["readings"]["female_one_copy"]
    assert any("other sex" in p for p in U.check_reading(only)), "a reading limited to one sex without a reading for the other must be refused"
    same = json.loads(json.dumps(obj))
    same["readings"]["female_one_copy"]["when"]["sex"] = "male"
    assert any("other sex" in p for p in U.check_reading(same))
    stray = json.loads(json.dumps(obj))
    del stray["readings"]["affected"]["when"]
    assert any("only when readings.affected.when.sex" in p for p in U.check_reading(stray)), "a further reading without a sex limit would contradict `affected`"
    bad = json.loads(json.dumps(obj))
    bad["readings"]["affected"]["when"]["sex"] = "unknown"
    assert any("must be male or female" in p for p in U.check_reading(bad))


def test_a_reading_file_is_named_after_its_id_and_ids_are_unique():
    ids = [_read(p)["id"] for p in READINGS]
    assert len(ids) == len(set(ids))
    for p in READINGS:
        assert p.name == f"{_read(p)['id']}.json"


# ── the generated registry ───────────────────────────────────────────────────────────────────────────────────────────────────
def test_registry_and_section_are_what_the_readings_produce():
    conds, section = B.build()
    existing = json.loads(B.CONDITIONS.read_text(encoding="utf-8"))
    assert B.CONDITIONS.read_text(encoding="utf-8") == json.dumps(B.merged(existing, conds), indent=1)
    assert B.SECTION.read_text(encoding="utf-8") == json.dumps(section, indent=1, sort_keys=True) + "\n"


def test_the_original_conditions_are_untouched():
    doc = json.loads(B.CONDITIONS.read_text(encoding="utf-8"))
    orig = {k: v for k, v in doc["conditions"].items() if not k.startswith("uro_") and k not in LATER_MAIN_CONDITIONS}
    assert len(orig) == 21
    canon = json.dumps(orig, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    assert hashlib.sha256(canon.encode()).hexdigest() == ORIGINAL_CONDITIONS_SHA256
    assert all(c.get("section") is None for c in orig.values())                       # they stay in the default section by omission


def test_every_urologic_condition_has_its_pinned_shape():
    reg = load_registry()
    uro = {cid: c for cid, c in reg["conditions"].items() if c.section == "urologic"}
    for cid, c in uro.items():
        rec = RECORDS[cid]
        assert c.rules_only and c.min_exon_fraction == B.MIN_EXON_FRACTION and c.kind == "mendelian"
        assert c.genes == (rec["gene"].split()[0],) and c.category == rec["category"] and c.validity == rec["validity"]
        assert c.deletions_not_assessed == B.deletions_not_assessed(rec)
        assert ("not assessed" in c.headline_none) == c.deletions_not_assessed
        # a sentence that names a number, a risk or a limit carries claim ids and PMIDs from the dossier
        assert c.blind_spots and all(b["claims"] and b["pmids"] is not None for b in c.blind_spots)
        for rule in c.genotype_rules:
            assert rule["claims"] and rule["state"] in ("affected", "risk", "carrier", "none") and rule["headline"].endswith(".")


def test_dosage_only_records_are_not_assessed_entries_and_never_conditions():
    section = json.loads(B.SECTION.read_text(encoding="utf-8"))
    reg = load_registry()
    dosage = [rid for rid, r in RECORDS.items() if U.inheritance_class(r["inheritance"]) == "DOSAGE" and rid in {_read(p)["id"] for p in READINGS}]
    assert sorted(e["id"] for e in section["not_assessed"]) == sorted(dosage)
    for rid in dosage:
        assert rid not in reg["conditions"]
        e = next(x for x in section["not_assessed"] if x["id"] == rid)
        assert e["blind_spots"] and e["description"]["claims"]


def test_the_research_only_list_is_exactly_the_records_the_gate_refused():
    section = json.loads(B.SECTION.read_text(encoding="utf-8"))
    refused = [r for r in U.table()["records"] if r["route"] != "production_eligible"]
    assert len(section["research_only"]) == len(refused)
    assert {(x["gene"], x["disease"]) for x in section["research_only"]} == {(r["gene"], r["disease"]) for r in refused}
    assert all(x["reasons"] for x in section["research_only"])


# ── the engine on real snapshot variants ─────────────────────────────────────────────────────────────────────────────────────
READ_CONDS = [p for p in READINGS if U.inheritance_class(RECORDS[_read(p)["id"]]["inheritance"]) != "DOSAGE"]


def _vcf(tmp_path, calls: list[tuple[dict, str]], blocks: list[str] | None = None):
    lines = []
    for a, gt in calls:
        chrom = a["chrom"] if a["chrom"].startswith("chr") else "chr" + a["chrom"]
        lines.append(f"{chrom}\t{a['pos']}\t.\t{a['ref']}\t{a['alt']}\t50\tPASS\t.\tGT:AD:DP:GQ\t{gt}:20,20:40:99\n")
    lines += blocks or []
    p = tmp_path / "s.vcf"
    p.write_text(HDR + "".join(sorted(lines, key=lambda ln: (ln.split("\t")[0], int(ln.split("\t")[1])))))
    return str(p)


def _gene_block(gene: str) -> str:
    m = detect.load_model(gene)
    lo, hi = m.span_g()
    return f"chr{m.chrom}\t{lo}\t.\tN\t<*>\t.\t.\tEND={hi};MinDP=30\tGT:DP:GQ\t0/0:30:60\n"


def _row(gene: str, a: dict) -> dict:
    return {"gene": gene, "hgvs_c": a["hgvs_c"], "zygosity_class": "heterozygous", "pathogenic": True, "consequence": a["consequence"],
            "consequences": list(a["consequences"]), "clinvar": {"conditions": a["conditions"]}}


def _split(cid: str):
    """(counted, left out): the gene's pathogenic two-star snapshot records the reading's filter does and does not count, by the engine's own matcher."""
    c = load_registry()["conditions"][cid]
    gene = c.genes[0]
    req = next(r for r in c.genotype_rules)["requires"][0]
    counted, left = [], []
    for a in U._plp_annotations(gene):
        probe = dict(req, zygosity="any", count=1)
        (counted if _req_matches(probe, _row(gene, a), None) else left).append(a)
    return gene, counted, left


def _run(tmp_path, cid, calls, sex="female"):
    gene = load_registry()["conditions"][cid].genes[0]
    res = analyze_gene_detection(_vcf(tmp_path, calls, [_gene_block(gene)]), "grch38", assay_scope="WGS", inferred_sex=sex,
                                 clinvar_table=None, mask=None, conditions=[cid])
    return res["conditions"][cid]


def _fresh(tmp_path, name):
    d = tmp_path / name
    d.mkdir()
    return d


@pytest.mark.parametrize("path", READ_CONDS, ids=lambda p: p.stem)
def test_a_filter_that_names_a_class_counts_only_that_class(path):
    obj = _read(path)
    vf = obj["variant_filter"]
    gene, counted, left = _split(obj["id"])
    kinds = lambda a: set(a["consequences"]) | {a["consequence"]}                                  # noqa: E731
    if vf["basis"] in ("lof_only", "missense_only"):
        want = set(vf["consequence_in"])
        assert all(kinds(a) & want for a in counted), [a["hgvs_c"] for a in counted if not kinds(a) & want]
        if not vf.get("trait_any"):                      # nothing of the named class is left out unless a trait gate says why
            assert not [a["hgvs_c"] for a in left if kinds(a) & want]
    elif vf["basis"] == "allowlist":
        assert {a["hgvs_c"] for a in counted} == set(vf["hgvs_c"])
        assert counted, "an allowlist that counts nothing"
    elif vf["basis"] == "any_plp":
        assert not left


@pytest.mark.parametrize("path", READ_CONDS, ids=lambda p: p.stem)
def test_the_engine_routes_one_copy_two_copies_and_two_variants(path, tmp_path):
    obj = _read(path)
    cid = obj["id"]
    rec = RECORDS[cid]
    inh = U.inheritance_class(rec["inheritance"])
    gene, counted, left = _split(cid)
    if not counted:
        pytest.skip(f"{cid}: no pathogenic two-star ClinVar record of this gene is counted by the filter, so the condition cannot fire from this snapshot")
    a = counted[0]
    if inh == "AD" and (obj["readings"]["affected"].get("when") or {}).get("sex"):
        # a dominant condition whose feature belongs to one sex (HOXB13: prostate cancer): a file of that sex gets the risk reading, a file of the other sex the
        # reading that says the studied risk is not its own, and a file whose sex could not be determined gets the engine's own message and no reading
        scope = obj["readings"]["affected"]["when"]["sex"]
        other = "female" if scope == "male" else "male"
        hit = _run(_fresh(tmp_path, "scoped"), cid, [(a, "0/1")], sex=scope)
        assert [f["id"] for f in hit["genotype_findings"]] == [f"{cid}_affected"], hit["genotype_findings"]
        assert hit["status"] == "genotype_detected" and hit["headline"] == obj["readings"]["affected"]["headline"]
        other_key = next(k for k, rd in obj["readings"].items() if k != "affected" and rd["when"].get("sex") == other)
        miss = _run(_fresh(tmp_path, "other"), cid, [(a, "0/1")], sex=other)
        assert [f["id"] for f in miss["genotype_findings"]] == [f"{cid}_{other_key}"], miss["genotype_findings"]
        assert miss["genotype_findings"][0]["counts_as_detected"] is False and miss["status"] == "carrier_detected"
        assert miss["headline"] == obj["readings"][other_key]["headline"]
        unknown = _run(_fresh(tmp_path, "unknown"), cid, [(a, "0/1")], sex=None)
        assert not unknown["genotype_findings"] and unknown["status"] == "limited_review"
        assert "sex of this file could not be determined" in unknown["headline"]
    elif inh == "AD":
        c = _run(_fresh(tmp_path, "het"), cid, [(a, "0/1")])
        assert [f["state"] for f in c["genotype_findings"]] == [obj["readings"]["affected"]["state"]], c["genotype_findings"]
        assert c["genotype_findings"][0]["text"] == obj["readings"]["affected"]["text"]
        assert c["status"] in ("genotype_detected", "carrier_detected", "reading_only") and c["headline"] == obj["readings"]["affected"]["headline"]
    elif inh == "AR":
        one = _run(_fresh(tmp_path, "one"), cid, [(a, "0/1")])
        assert [f["id"] for f in one["genotype_findings"]] == [f"{cid}_carrier"], one["genotype_findings"]
        assert one["genotype_findings"][0]["counts_as_detected"] is False
        assert one["headline"] == obj["readings"]["carrier"]["headline"] and one["status"] in ("carrier_detected", "reading_only")
        two = _run(_fresh(tmp_path, "hom"), cid, [(a, "1/1")])
        assert [f["id"] for f in two["genotype_findings"]] == [f"{cid}_homozygous"] and two["status"] == "genotype_detected"
        assert two["headline"] == obj["readings"]["affected"]["headline"]
        if len(counted) > 1:
            both = _run(_fresh(tmp_path, "two"), cid, [(counted[0], "0/1"), (counted[1], "0/1")])
            assert [f["id"] for f in both["genotype_findings"]] == [f"{cid}_biallelic"], both["genotype_findings"]
            assert both["headline"] == obj["readings"]["biallelic_possible"]["headline"]
            txt = both["genotype_findings"][0]["text"]
            assert U.PHASE_TOPIC.search(txt) and U.PHASE_LIMIT.search(txt), "the reading must say one file cannot show which copy each variant is on"
    elif inh == "XL":
        male = _run(_fresh(tmp_path, "male"), cid, [(a, "1/1")], sex="male")
        assert [f["id"] for f in male["genotype_findings"]] == [f"{cid}_male"], male["genotype_findings"]
        fem = _run(_fresh(tmp_path, "fem"), cid, [(a, "0/1")], sex="female")
        assert [f["id"] for f in fem["genotype_findings"]] == [f"{cid}_female"], fem["genotype_findings"]
    else:
        keys = obj["readings"]
        assert keys, "an 'other' inheritance record must name its readings"
        c = _run(_fresh(tmp_path, "any"), cid, [(a, "0/1")])
        assert c["status"] != "none_detected"


@pytest.mark.parametrize("path", READ_CONDS, ids=lambda p: p.stem)
def test_a_pathogenic_variant_outside_the_filter_is_listed_but_never_headlined_as_the_condition(path, tmp_path):
    obj = _read(path)
    cid = obj["id"]
    gene, counted, left = _split(cid)
    if not left:
        pytest.skip(f"{cid}: the filter counts every pathogenic two-star record of the gene")
    a = left[0]
    inh = U.inheritance_class(RECORDS[cid]["inheritance"])
    gt = "1/1" if inh in ("AR",) else "0/1"
    c = _run(tmp_path, cid, [(a, gt)], sex="female")
    assert not c["genotype_findings"], c["genotype_findings"]
    assert c["status"] in ("limited_review", "not_assessed"), c["status"]
    if c["status"] == "limited_review":
        assert "not one this screen reads as" in c["headline"] or "weaker review" in c["headline"]
    listed = [r for r in c["attention"] if r["hgvs_c"] == a["hgvs_c"]]
    assert listed and listed[0]["pathogenic"] is True


@pytest.mark.parametrize("path", READ_CONDS, ids=lambda p: p.stem)
def test_no_variant_in_a_covered_gene_prints_the_clean_sentence_wrongly(path, tmp_path):
    obj = _read(path)
    cid = obj["id"]
    c = load_registry()["conditions"][cid]
    out = _run(tmp_path, cid, [])
    if c.deletions_not_assessed:
        assert out["status"] == "small_variants_only" and "not assessed" in out["headline"]
    else:
        assert out["status"] == "none_detected" and out["headline"] == f"No pathogenic {c.genes[0]} variant detected."
    assert out["not_assessed_reason"] == ""


def test_a_sentence_never_states_a_probability_for_a_person():
    pat = re.compile(r"\b(you have a|your (chance|risk|odds)|will develop|\d+ ?% chance of developing)\b", re.I)
    for p in READINGS:
        obj = _read(p)
        texts = [obj["description"]["text"]] + [r["text"] for r in (obj.get("readings") or {}).values()] + [b["text"] for b in obj["blind_spots"]]
        for t in texts:
            assert not pat.search(t), (obj["id"], t[:80])


# ── conditions with no two-star ClinVar record: routing on SYNTHETIC records injected into the snapshot ─────────────────────────────────────────
def _inject(monkeypatch, gene: str, n: int = 2, consequence: str = "stop_gained", conditions: str = "not provided") -> list[dict]:
    """n distinct pathogenic two-star records of one consequence class, made from the gene's own transcript model and added to the loaded snapshot (undone after the
    test). Positions are spaced apart so they are different codons. NOT real ClinVar records."""
    from risk.gene_detection.clinvar_snapshot import ClinVarRecord, load_snapshot
    m, snap = detect.load_model(gene), load_snapshot(gene)
    found: list[dict] = []
    for lo, hi in m.exons_g:
        for pos in range(lo, hi + 1):
            if found and abs(pos - found[-1]["pos"]) < 30:
                continue
            ref = m.plus_base(pos)
            if not ref:
                continue
            for alt in "ACGT":
                ann = m.annotate(pos, ref, alt) if alt != ref else None
                if ann is not None and ann.consequence == consequence:
                    rec = ClinVarRecord(chrom=m.chrom, pos=pos, ref=ref, alt=alt, vcv=f"VCV99990000{len(found) + 1}", rcvs=(f"RCV99990000{len(found) + 1}",),
                                        significance="Pathogenic", review_status="criteria_provided,_multiple_submitters,_no_conflicts", stars=2,
                                        variant_class="single nucleotide variant", molecular_consequence="nonsense", conditions=conditions,
                                        title=f"synthetic {gene} {pos}", allele_id="1", conflict_detail="")
                    monkeypatch.setitem(snap._records, ann.normalized, [rec])
                    found.append({"chrom": m.chrom, "pos": pos, "ref": ref, "alt": alt, "hgvs_c": ann.hgvs_c, "consequence": consequence,
                                  "consequences": (consequence,), "conditions": conditions})
                    break
            if len(found) >= n:
                return found
    raise AssertionError(f"could not build {n} synthetic {consequence} variants in {gene}")


def test_a_recessive_condition_with_no_real_two_star_record_routes_on_synthetic_records(tmp_path, monkeypatch):
    cid = "uro_lrig2"
    obj = _read(U.READINGS_DIR / f"{cid}.json")
    assert not _split(cid)[1], "LRIG2 now has a counted two-star record: this synthetic test is no longer needed, delete it"
    a, b = _inject(monkeypatch, "LRIG2")
    one = _run(_fresh(tmp_path, "one"), cid, [(a, "0/1")])
    assert [f["id"] for f in one["genotype_findings"]] == [f"{cid}_carrier"] and one["headline"].startswith(obj["readings"]["carrier"]["headline"][:30])
    hom = _run(_fresh(tmp_path, "hom"), cid, [(a, "1/1")])
    assert [f["id"] for f in hom["genotype_findings"]] == [f"{cid}_homozygous"] and hom["status"] == "genotype_detected"
    two = _run(_fresh(tmp_path, "two"), cid, [(a, "0/1"), (b, "0/1")])
    assert [f["id"] for f in two["genotype_findings"]] == [f"{cid}_biallelic"]
    assert "(moderate evidence)" in hom["headline"] and "(moderate evidence)" in two["headline"]               # PREREGISTRATION s3: MODERATE is labeled


def test_the_custom_readings_of_a_complex_inheritance_condition_never_contradict_each_other(tmp_path, monkeypatch):
    cid = "uro_myocd"
    obj = _read(U.READINGS_DIR / f"{cid}.json")
    assert not _split(cid)[1], "MYOCD now has a counted two-star record: this synthetic test is no longer needed, delete it"
    assert RECORDS[cid]["inheritance"] == "complex" and set(obj["readings"]) >= {"homozygous", "two_variants", "male_one_copy", "female_one_copy"}
    a, b = _inject(monkeypatch, "MYOCD")
    ids = lambda c: sorted(f["id"].split(cid + "_")[1] for f in c["genotype_findings"])               # noqa: E731
    assert ids(_run(_fresh(tmp_path, "m1"), cid, [(a, "0/1")], sex="male")) == ["male_one_copy"]
    f1 = _run(_fresh(tmp_path, "f1"), cid, [(a, "0/1")], sex="female")
    assert ids(f1) == ["female_one_copy"] and f1["status"] in ("carrier_detected", "reading_only")      # a female carrier is not a finding
    for sex in ("male", "female"):
        d = _fresh(tmp_path, f"two_{sex}")
        assert ids(_run(d, cid, [(a, "0/1"), (b, "0/1")], sex=sex)) == ["two_variants"], sex            # never also "one copy"
        d = _fresh(tmp_path, f"hom_{sex}")
        assert ids(_run(d, cid, [(a, "1/1")], sex=sex)) == ["homozygous"], sex


def test_every_reading_of_every_condition_is_reachable_with_the_class_of_variant_it_names(tmp_path):
    """No reading is dead text: each rule's requirement is satisfiable by a variant of a class the condition's filter names."""
    reg = load_registry()
    for cid, c in reg["conditions"].items():
        if c.section != "urologic":
            continue
        classes = set(c.genotype_rules[0]["requires"][0].get("consequence_in") or [])
        for r in c.genotype_rules:
            for q in r["requires"]:
                assert q["gene"] == c.genes[0] and q["classification"] == "P/LP", (cid, r["id"])
                assert set(q.get("consequence_in") or []) == classes, (cid, r["id"], "readings of one condition must share one variant filter")


def test_a_file_whose_sex_is_unknown_is_told_that_sex_is_what_the_reading_needs(tmp_path, monkeypatch):
    cid = "uro_myocd"
    a, _b = _inject(monkeypatch, "MYOCD")
    for sex in (None, "unknown", ""):
        d = _fresh(tmp_path, f"s{sex}")
        c = _run(d, cid, [(a, "0/1")], sex=sex)
        assert not c["genotype_findings"] and c["status"] == "limited_review"
        assert "sex of this file could not be determined" in c["headline"] and "not one this screen reads" not in c["headline"]
    # a reading that does not depend on sex still fires without a known sex
    d = _fresh(tmp_path, "hom")
    assert [f["id"] for f in _run(d, cid, [(a, "1/1")], sex=None)["genotype_findings"]] == [f"{cid}_homozygous"]


def test_phase_applies_to_the_custom_readings_of_a_complex_inheritance_condition(tmp_path, monkeypatch):
    cid = "uro_myocd"
    a, b = _inject(monkeypatch, "MYOCD")
    gene = load_registry()["conditions"][cid].genes[0]

    def run(gta, gtb, sex):
        m = detect.load_model(gene)
        lo, hi = m.span_g()
        lines = [f"chr{x['chrom']}\t{x['pos']}\t.\t{x['ref']}\t{x['alt']}\t50\tPASS\t.\tGT:PS:DP:GQ\t{gt}:900:40:99\n" for x, gt in ((a, gta), (b, gtb))]
        lines.append(f"chr{m.chrom}\t{lo}\t.\tN\t<*>\t.\t.\tEND={hi};MinDP=30\tGT:DP:GQ\t0/0:30:60\n")
        d = _fresh(tmp_path, f"{gta}{gtb}{sex}".replace("|", "p"))
        p = d / "s.vcf"
        p.write_text(HDR + "".join(sorted(lines, key=lambda ln: (ln.split("\t")[0], int(ln.split("\t")[1])))))
        c = analyze_gene_detection(str(p), "grch38", assay_scope="WGS", inferred_sex=sex, clinvar_table=None, mask=None, conditions=[cid])["conditions"][cid]
        return sorted(f["id"].split(cid + "_")[1] for f in c["genotype_findings"]), c

    ids, c = run("1|0", "0|1", "female")                      # read-backed: different copies, so both copies carry a variant
    assert ids == ["two_variants"] and "one on each copy" in c["genotype_findings"][0]["headline"]
    ids, c = run("1|0", "1|0", "female")                      # read-backed: the same copy, so the other copy is intact: the one-copy reading
    assert ids == ["female_one_copy"] and c["genotype_findings"][0]["phase"]["relation"] == "cis"
    ids, _c = run("1|0", "1|0", "male")
    assert ids == ["male_one_copy"]
