# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Check every PMID in the parameter registry against PubMed.

Run manually; it needs network. A wrong PMID is worse than a missing one --
it sends a reader to a different paper while looking more rigorous, and it
defeats the audit the registry exists to support. Five of the thirty-four
identifiers here once pointed at unrelated work: a shoulder-injection trial
standing in for a clopidogrel cost-effectiveness analysis, a congenital limb
malformation paper for a breast-screening CEA, B-cell lymphopoiesis for
CCR5-delta32, a USPSTF BRCA statement for a NAT2 bladder-cancer study, and a
CDC/AHA statement attributed to the wrong first author.

    python tools/verify_pmids.py

Exits non-zero if any registered PMID's authors do not include a surname named
in its source string. Combined sources ("A et al. ...; B et al. ...") are
checked against all of their named surnames.
"""

from __future__ import annotations
# Restructure Phase 6: `tools.verify_pmids` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.verify_pmids"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "verify_pmids", _sys.modules[__name__])

import json
import re
import sys
import unicodedata
import urllib.parse
import urllib.request

ESUMMARY = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            "?db=pubmed&retmode=json&id=")
# Corporate and consortium authorships have no personal surname to match.
_CORPORATE = {"ctt", "dpp", "cpic", "acmg", "uspstf", "who", "cms", "cdc",
              "nice", "giab", "clinvar", "pharmvar", "gnomad", "aha", "esc"}


def _ascii(text: str) -> str:
    return (unicodedata.normalize("NFKD", text)
            .encode("ascii", "ignore").decode().lower())


def _claimed_surnames(src: str) -> list[str]:
    """Every surname the source string names, one per semicolon-joined paper."""
    out = []
    for part in src.split(";"):
        m = re.match(r"\s*([A-Za-z'\-]+)", part)
        if m:
            out.append(_ascii(m.group(1)))
    return [s for s in out if s and s not in _CORPORATE]


def main() -> int:
    sys.path.insert(0, ".")
    from econ.parameters.params import CURATED_SOURCE_IDS

    pairs = [(pm, src)
             for src, ident in CURATED_SOURCE_IDS.items()
             for pm in re.findall(r"PMID:(\d+)", ident)]
    ids = ",".join(pm for pm, _ in pairs)
    with urllib.request.urlopen(ESUMMARY + urllib.parse.quote(ids),
                                timeout=60) as fh:
        result = json.load(fh)["result"]

    bad = []
    for pm, src in pairs:
        rec = result.get(pm)
        if not isinstance(rec, dict) or not rec.get("title"):
            bad.append((pm, src, "PMID does not resolve"))
            continue
        authors = [_ascii(a["name"]).split()[0] for a in rec.get("authors", [])]
        claimed = _claimed_surnames(src)
        if claimed and not any(c == a or c in a for c in claimed
                               for a in authors):
            bad.append((pm, src,
                        f"names {claimed} but the paper is "
                        f"{', '.join(authors[:3])} | {rec['source']} "
                        f"{rec.get('pubdate', '')[:4]} | {rec['title'][:70]}"))

    print(f"checked {len(pairs)} PMIDs across "
          f"{len(CURATED_SOURCE_IDS)} registered sources")
    for pm, src, why in bad:
        print(f"\nPMID {pm}\n  src: {src[:96]}\n  {why}")
    if bad:
        print(f"\n{len(bad)} mismatched")
        return 1
    print("all registered PMIDs match a surname in their source string")
    return 0


if __name__ == "__main__":
    sys.exit(main())
