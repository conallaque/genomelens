# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`GLOSSARY.md` names only code that exists, and the way in reaches it.

Every backticked name in the glossary's "In the code" column is checked. A code name is either a repository path that
exists or a dotted Python name that imports (the longest importable module prefix, then attributes). A name inside a
parenthesis is a key, field or member of the code name just before it (`wtp_per_qaly` in the parameter registry,
`nmb` in the decision rows) and must appear in that code's module. A rename or a move fails here instead of leaving
the glossary pointing at nothing. The README and ARCHITECTURE.md link the glossary.
"""
import importlib
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GLOSSARY = ROOT / "GLOSSARY.md"


def entries() -> list[tuple[str, list[str]]]:
    """Every code name in the "In the code" column, with the names its own parenthesis gives (keys, fields)."""
    out: list[tuple[str, list[str]]] = []
    for line in GLOSSARY.read_text().splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) == 4 and cells[0] != "Term" and set(cells[0]) - set("-"):
            for m in re.finditer(r"`([^`]+)`|\(([^)]*)\)", cells[3]):
                if m.group(1) is not None:
                    out.append((m.group(1), []))
                elif out:
                    out[-1][1].extend(re.findall(r"`([^`]+)`", m.group(2)))
    return out


def code_names() -> list[str]:
    return [name for name, _ in entries()]


def lookup(name: str):
    """The module holding a dotted name and the object it names, or None when it does not resolve."""
    parts = name.split(".")
    for i in range(len(parts), 0, -1):
        try:
            module = obj = importlib.import_module(".".join(parts[:i]))
        except ImportError:
            continue
        for attr in parts[i:]:
            if not hasattr(obj, attr):
                return None
            obj = getattr(obj, attr)
        return module, obj
    return None


def resolves(name: str) -> bool:
    if "/" in name or name.endswith((".py", ".md", ".json")):
        return (ROOT / name.rstrip("/")).exists()
    return lookup(name) is not None


def test_every_code_name_in_the_glossary_exists():
    names = code_names()
    assert len(names) > 40, "the parser no longer reads the glossary tables"
    missing = [n for n in names if not resolves(n)]
    assert not missing, f"GLOSSARY.md names code that no longer exists; update it: {missing}"


def test_every_key_or_field_named_in_a_parenthesis_is_in_that_code():
    checked = 0
    for name, notes in entries():
        if not notes:
            continue
        found = lookup(name)
        assert found, f"{name} does not resolve"
        source = Path(found[0].__file__).read_text()
        missing = [n for n in notes if not re.search(rf"\b{re.escape(n)}\b", source)]
        assert not missing, f"GLOSSARY.md says {name} has {missing}; its module no longer contains them"
        checked += len(notes)
    assert checked >= 10, "the parser no longer reads the parentheses"


def test_a_renamed_or_missing_name_is_caught():
    assert resolves("econ.totals.modeled_total.basis_of") and resolves("pipeline/stages/reads.py")
    assert not resolves("econ.totals.modeled_total.basis_of_renamed")
    assert not resolves("econ.no_such_module.thing") and not resolves("docs/no_such_file.md")


def test_the_readme_and_architecture_link_the_glossary():
    for doc in ("README.md", "ARCHITECTURE.md"):
        assert "(GLOSSARY.md)" in (ROOT / doc).read_text(), f"{doc} must link GLOSSARY.md"


def test_the_glossary_states_the_registrys_threshold_and_price_year():
    """The glossary said $100,000 per QALY in 2019 dollars for weeks after decision D-038 moved the code to $118,891.36
    in 2026 dollars, because the checks above test names, not numbers. The numbers it states are checked here."""
    from econ.parameters import params

    text = GLOSSARY.read_text()
    row = next(line for line in text.splitlines() if line.startswith("| Willingness to pay"))
    assert f"${params.value('wtp_per_qaly'):,.2f} per QALY in {params.PRICE_YEAR} dollars" in row
    price = next(line for line in text.splitlines() if line.startswith("| Price year"))
    assert f"{params.PRICE_YEAR} dollars" in price and "2019 dollars" not in price
