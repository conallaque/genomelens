# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Verify the research behind the pediatric models against the cited PubMed abstracts.

For every published or derived model parameter, each number in its stated basis is searched for in the
abstract of each cited PMID. A number that is not in the abstract is reported, not hidden: it may sit in the
full text, or the basis may be wrong. Also checks that each GeneReviews chapter named by an analyst scenario
is the chapter for that condition. Writes data/pediatric_registry/verification.json."""
from __future__ import annotations
# Restructure Phase 6: `tools.verify_pediatric_research` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.verify_pediatric_research"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "verify_pediatric_research", _sys.modules[__name__])

import json
import pathlib
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

from econ.research import pediatric_models as pm

ROOT = pathlib.Path(__file__).resolve().parents[2]
REG = ROOT / "data" / "pediatric_registry" / "registry.json"
OUT = ROOT / "data" / "pediatric_registry" / "verification.json"
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(url: str) -> bytes:
    """NCBI E-utilities, no key: at least 1.5 s between calls, back off on 429."""
    for wait in (0, 5, 15, 40, 90):
        time.sleep(wait + 1.5)
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code != 429:
                raise
    raise RuntimeError("NCBI kept returning 429")


def abstracts(ids: list[str]) -> dict[str, str]:
    out = {}
    for i in range(0, len(ids), 60):
        q = urllib.parse.urlencode({"db": "pubmed", "retmode": "xml", "tool": "condfw", "id": ",".join(ids[i:i + 60])})
        root = ET.fromstring(get(EU + "efetch.fcgi?" + q))
        for art in list(root.findall(".//PubmedArticle")) + list(root.findall(".//PubmedBookArticle")):
            pid = art.findtext(".//PMID")
            txt = " ".join("".join(t.itertext()) for t in art.findall(".//AbstractText"))
            title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
            out[pid] = (title + " " + txt)
        time.sleep(1.6)
    return out


def norm(s: str) -> str:
    return re.sub(r"(?<=\d),(?=\d{3})", "", s).replace("−", "-").replace("–", "-").lower()


def numbers_in(basis: str) -> list[str]:
    b = re.sub(r"PMID[ :]*(?:\d{6,9}(?:,? ?(?:and )?)?)+", " ", basis)
    b = re.sub(r"\[web:[^\]]+\]", " ", b)
    b = re.sub(r"\b(19|20)\d{2}\b", " ", b)               # years are not claims
    toks = re.findall(r"\d+(?:,\d{3})*(?:\.\d+)?%?", b)
    return [t for t in dict.fromkeys(toks) if t.replace(",", "").replace("%", "") not in ("0", "1", "2")]


def present(tok: str, text: str) -> bool:
    t = norm(tok)
    bare = t.rstrip("%")
    return bool(re.search(r"(?<![\d.])" + re.escape(bare) + r"(?![\d])", text))


def main():
    cites = json.loads((ROOT / "data" / "pediatric_registry" / "citations.json").read_text(encoding="utf-8"))
    params = []
    for name, (fn, base, rank) in pm.MODELS.items():
        for k, v in base.items():
            if v["tier"] in ("published", "derived"):
                params.append((name, rank, k, v, pm.sources_of(v["basis"])))
    ids = sorted({s for *_, src in params for s in src if s.isdigit()})
    abs_ = abstracts(ids)
    rows, tally = [], {"all numbers found": 0, "some numbers not in the abstract": 0, "no abstract source (web or database)": 0, "no number to check": 0}
    for name, rank, k, v, src in params:
        pm_ids = [s for s in src if s.isdigit()]
        nums = numbers_in(v["basis"])
        if not pm_ids:
            status = "no abstract source (web or database)"
            found, missing = [], nums
        elif not nums:
            status = "no number to check"; found, missing = [], []
        else:
            text = norm(" ".join(abs_.get(i, "") for i in pm_ids))
            found = [t for t in nums if present(t, text)]
            missing = [t for t in nums if t not in found]
            status = "all numbers found" if not missing else "some numbers not in the abstract"
        tally[status] += 1
        rows.append({"model": name, "rank": rank, "parameter": k, "tier": v["tier"], "value": v["value"], "pmids": pm_ids,
                     "web": [s for s in src if not s.isdigit()], "numbers_checked": nums, "found_in_abstract": found,
                     "not_in_abstract": missing, "status": status})
    # GeneReviews chapters named by the analyst scenarios
    reg = json.loads(REG.read_text(encoding="utf-8"))
    chap = []
    for c in reg["conditions"]:
        sc = c.get("analyst_scenario")
        m = re.search(r"NBK\d+", (sc or {}).get("clinical_source", ""))
        if not m:
            continue
        ids_b = json.loads(get(EU + "esearch.fcgi?" + urllib.parse.urlencode({"db": "pubmed", "term": m.group(0), "retmode": "json", "tool": "condfw"})))["esearchresult"]["idlist"]
        title = ""
        if ids_b:
            title = abstracts([ids_b[0]]).get(ids_b[0], "")[:160]
        words = [w for w in re.findall(r"[A-Za-z0-9]{4,}", c["condition"].replace("-", " ")) if w.lower() not in ("disease", "syndrome", "type", "deficiency", "related", "congenital")]
        genes = c["genes"]
        match = any(w.lower() in title.lower() for w in words) or any(g.lower() in title.lower() for g in genes)
        chap.append({"rank": c["original_rank"], "condition": c["condition"], "nbk": m.group(0), "chapter_title": title, "title_matches_condition_or_gene": bool(match)})
    OUT.write_text(json.dumps({"verified": "2026-10-05", "method": "numbers in each parameter basis searched in the cited PubMed abstracts (title + abstract text)",
                               "tally": tally, "parameters": rows, "genereviews": chap}, indent=1, ensure_ascii=False), encoding="utf-8")
    print(tally)
    print("GeneReviews chapters:", len(chap), "title matches:", sum(x["title_matches_condition_or_gene"] for x in chap))


if __name__ == "__main__":
    main()
