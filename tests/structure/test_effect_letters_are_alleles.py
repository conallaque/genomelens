# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every effect letter the program's Python gives an rsID is an allele of that SNP (A38, 2026-11-27; ledger E-111 and E-112).

WHY. A genotype is counted by the letter: `core.locus_resolution.allele_dose` returns `genotype.count(effect_allele)`, so a letter that is not an allele of the SNP (the other strand's letter, a typo, a withdrawn rsID)
is a dead instrument: the dose is 0 for every person, while a model that subtracts the expected score still adds `beta x 2 x af` for it, a constant bias. Three PheWAS rows were dead this way for months
(`rs143384` height, `rs2810226` systolic blood pressure, `rs10925130` chronotype; the first also fed the height tendency line of `risk/traits.py`) and a fourth is withdrawn from dbSNP (`rs909241`);
the allele-frequency and sign checks of E-163 and E-164 could not score them and left them listed, and Lane B fixed the first three in E-169 and E-170 (2026-11-27). No frequency, sign or panel check sees
this class, because it never reaches a genotype.

WHAT THIS PINS. An AST walk of the product code (the tests, the tools, the docs and the data are skipped) collects every `("rsNNN", "A")` tuple or list and every `{"rsid": ..., "effect_allele": ...}`
dict whose letter is a single base, and checks the letter against the SNP's alleles: the dbSNP table `data/dbsnp_alleles.tsv` (GRCh38 plus strand: reference and alternates) or, for the rsIDs it does not hold,
`data/dbsnp_alleles_extra.json` (Ensembl's allele string of each, read 2026-11-27). A new literal for an rsID in neither fails the coverage test and says where to add its alleles; a new dead letter fails
the first test. The known dead ones are listed below and the list only shrinks: fixing one means removing it here in the same change. Public allele facts only; no genotype.
"""
from __future__ import annotations

import ast
import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SKIP_TOP = {"tests", "tools", "docs", "validation", "data", "reference", "artifacts", "node_modules", "build", "dist"}
RSID = re.compile(r"rs\d+")
BASES = frozenset("ACGT")
LETTER_KEYS = ("effect_allele", "risk_allele", "allele")

#: (rsID, letter) -> why it is dead. The list only shrinks (`test_the_open_list_only_shrinks`). The three rows that were dead in `risk/phewas.py` and `risk/traits.py` (rs143384, rs2810226, rs10925130) were
#: fixed by Lane B in E-169 and E-170 and left this list in the same change that added this test on top of theirs.
KNOWN_OPEN: dict[tuple[str, str], str] = {
}


def _allele_sets() -> tuple[dict[str, frozenset[str]], set[str]]:
    """`({rsid: alleles}, {withdrawn rsids})` from the dbSNP table and the Ensembl supplement; an indel or any allele longer than one base keeps the rsID out (it is not a single-base question)."""
    sets: dict[str, frozenset[str]] = {}
    withdrawn: set[str] = set()
    with open(ROOT / "data" / "dbsnp_alleles.tsv", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if not row["ref"]:
                withdrawn.add(row["rsid"])
                continue
            alleles = {row["ref"], *[a for a in row["alts"].split(",") if a]}
            if all(len(a) == 1 for a in alleles):
                sets[row["rsid"]] = frozenset(alleles)
    extra = json.loads((ROOT / "data" / "dbsnp_alleles_extra.json").read_text(encoding="utf-8"))["alleles"]
    for rsid, string in extra.items():
        alleles = set(string.split("/"))
        if all(len(a) == 1 for a in alleles):
            sets[rsid] = frozenset(alleles)
    return sets, withdrawn


def _const_str(node: ast.AST) -> str | None:
    return node.value if isinstance(node, ast.Constant) and isinstance(node.value, str) else None


def _literals() -> dict[tuple[str, str], list[str]]:
    """`{(rsid, letter): [file:line, ...]}` for every effect-letter literal of the product code."""
    found: dict[tuple[str, str], list[str]] = {}
    for path in sorted(ROOT.rglob("*.py")):
        rel = path.relative_to(ROOT)
        if rel.parts[0] in SKIP_TOP or any(part.startswith(".") for part in rel.parts) or ".nosync" in str(rel):
            continue
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError):
            continue
        for node in ast.walk(tree):
            pair: tuple[str | None, str | None] = (None, None)
            if isinstance(node, ast.Tuple | ast.List) and len(node.elts) >= 2:
                pair = (_const_str(node.elts[0]), _const_str(node.elts[1]))
            elif isinstance(node, ast.Dict):
                fields = {_const_str(k): v for k, v in zip(node.keys, node.values, strict=True) if k is not None}
                letter_key = next((k for k in LETTER_KEYS if k in fields), None)
                if "rsid" in fields and letter_key:
                    pair = (_const_str(fields["rsid"]), _const_str(fields[letter_key]))
            rsid, letter = pair
            if rsid and letter and RSID.fullmatch(rsid) and letter in BASES:
                found.setdefault((rsid, letter), []).append(f"{rel}:{node.lineno}")
    return found


def test_the_walk_finds_the_effect_letters_it_is_meant_to_find():
    found = _literals()
    assert len(found) >= 150, f"the premise: the program holds about 195 (rsid, letter) literals; found {len(found)}"
    assert ("rs1042522", "G") in found and any(site.startswith("risk/prs.py") for site in found[("rs1042522", "G")])      # a polygenic panel row (a dict)
    assert ("rs10830963", "G") in found and any(site.startswith("risk/phewas.py") for site in found[("rs10830963", "G")])   # a PheWAS tuple


def test_every_effect_letter_is_an_allele_of_its_snp_except_the_listed_dead_ones():
    sets, withdrawn = _allele_sets()
    dead = {key: sites for key, sites in _literals().items()
            if key[0] in withdrawn or (key[0] in sets and key[1] not in sets[key[0]])}
    new = {key: sites for key, sites in dead.items() if key not in KNOWN_OPEN}
    assert not new, (f"an effect letter that is not an allele of its SNP: {new}. `allele_dose` counts the letter in the genotype string, so this is a dead instrument (dose 0 for everyone, "
                     "a constant bias in any model that subtracts the expected score). Give the letter of the SNP's plus-strand allele, or remove the row; a withdrawn rsID has no genotype.")


def test_every_rsid_with_an_effect_letter_has_its_alleles_in_the_repository():
    sets, withdrawn = _allele_sets()
    uncovered = sorted({rsid for rsid, _letter in _literals() if rsid not in sets and rsid not in withdrawn})
    assert not uncovered, (f"{uncovered} carry an effect letter and have no allele set. Add each rsID's plus-strand alleles to data/dbsnp_alleles_extra.json (Ensembl's allele string, "
                           "https://rest.ensembl.org/variation/human/{rsid}) or to data/dbsnp_alleles.tsv, so that the letter can be checked.")


def test_the_open_list_only_shrinks():
    sets, withdrawn = _allele_sets()
    literals = _literals()
    fixed = [key for key in KNOWN_OPEN
             if key not in literals or not (key[0] in withdrawn or (key[0] in sets and key[1] not in sets[key[0]]))]
    assert not fixed, f"{fixed} are no longer dead letters (fixed or removed): delete them from KNOWN_OPEN"
    assert all(why for why in KNOWN_OPEN.values())


def test_the_supplement_agrees_with_the_dbsnp_table_and_is_well_formed():
    extra = json.loads((ROOT / "data" / "dbsnp_alleles_extra.json").read_text(encoding="utf-8"))["alleles"]
    with open(ROOT / "data" / "dbsnp_alleles.tsv", encoding="utf-8", newline="") as fh:
        in_table = {row["rsid"]: row for row in csv.DictReader(fh, delimiter="\t") if row["ref"]}
    for rsid, string in extra.items():
        assert RSID.fullmatch(rsid) and re.fullmatch(r"[ACGT]+(/[ACGT]+)+", string), (rsid, string)
        assert rsid not in in_table, f"{rsid} is in the dbSNP table now: drop it from the supplement"
