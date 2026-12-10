# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The reference sheet of every source the program cites, harvested from the code and data and indexed.

Layer: outside the product (developer tooling). Owner, 2026-11-06: "can you build a comprehensive indexed part that works
as our reference sheet for all sources in the program". This reads every tracked `.py`, `.md`, `.json` and `.yml` file
(never a data file such as `.txt`, `.csv` or `.vcf`, so no genotype export or lab file is ever opened), finds each cited
source, and records where it is cited: the path and the enclosing function or class for code, the key path for JSON, the
nearest heading for Markdown. Sources are:

- PubMed articles, by PMID (`PMID 123`, `PMID:123`, a pubmed.ncbi.nlm.nih.gov link, a `"pmid"` key), with PMC IDs;
- DOIs;
- US price and coding sources: CPT and HCPCS codes and MS-DRGs, with the fee schedule named beside them;
- named public datasets (BLS CPI, HCUP, MEPS, NADAC, life tables, NHANES, gnomAD, ClinVar and the like);
- other web links, by site.

Titles, authors, journals and years come from PubMed (NCBI esummary) and are kept in `data/reference/pubmed_metadata.json`,
so the documents regenerate offline; a PMID not yet looked up is listed as such. An audit compares the author and year a
citing line names with PubMed's record for the PMID beside it, because a wrong PMID sends a reader to another paper while
looking rigorous. Tests are scanned separately (they hold fixture and deliberately wrong PMIDs), and the files the
commercial build marks private are not scanned at all.

    python -m tools.dev.sources_index            rewrite docs/reference/SOURCES.md and docs/reference/sources/*.md
    python -m tools.dev.sources_index --fetch    first look up the PMIDs the cache lacks (needs network)
    python -m tools.dev.sources_index --check    exit 1 if a document is stale (offline)
"""
from __future__ import annotations

import argparse
import ast
import bisect
import contextlib
import json
import re
import subprocess
import sys
import time
import unicodedata
import urllib.request
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.dev.code_metrics import MOVED_MARKER  # noqa: E402

CACHE = ROOT / "data" / "reference" / "pubmed_metadata.json"
OUT_DIR = ROOT / "docs" / "reference"
INDEX = OUT_DIR / "SOURCES.md"
PARTS = OUT_DIR / "sources"
#: Every row of the audit below is a citation whose named author or year disagrees with PubMed's record for the PMID beside it. A row is either a parser
#: ARTIFACT (a journal, a series, an organization or a drug read as an author; a neighbor's name in a list) or a FINDING (a wrong PMID, name or year), and
#: `--check` fails for a row nobody has classified (E-334, 2026-11-28: the audit was generated and nothing read it, so a truncated PMID that sent readers to a
#: 1979 cervical-test paper sat in it, unresolved, among 66 other rows). A finding is LISTED here and fixed by whoever owns the citing file, never by this tool.
REVIEWED = ROOT / "data" / "reference" / "citation_audit_reviewed.json"
EXTENSIONS = (".py", ".md", ".json", ".yml", ".yaml")
#: generated documents, which repeat what they are generated from, and the files the commercial build keeps private
SKIP_PREFIXES = ("docs/reference/", "hooks-local/", ".git/")
SKIP_FILES = {"econ/AREAS.md", "CONNECTIONS.md", "validation/personal_second_path_collapse.md",
              str(CACHE.relative_to(ROOT))}
GENERATED_FROM = "<!-- BEGIN GENERATED"          # a Markdown file is read only above its first generated section
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"

_PMID_LABELED = re.compile(r"\bPMIDs?\b[\s:#=]*((?:\d{4,8})(?:\s*(?:,|;|and|&)\s*(?:PMID\s*)?\d{6,8}\b)*)", re.I)
_PUBMED_URL = re.compile(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d{4,8})")
_PMID_KEY = re.compile(r"\bpmids?[\"']?\s*[:=]\s*\(?[\"']?(\d{4,8})", re.I)    # "pmid": "123", pmid=123
_PMC = re.compile(r"\bPMC(\d{4,9})\b")
_DOI = re.compile(r"\b(10\.\d{4,9}/[^\s\"'<>\]\)\},]+)")
_CPT = re.compile(r"\b(?:CPT|HCPCS)(?:\s+codes?)?\s*#?\s*([0-9]{4}[0-9A-Z]|[A-Z][0-9]{4})\b")
_DRG = re.compile(r"\bMS-DRGs?\s*#?\s*(\d{3})\b")
_URL = re.compile(r"https?://([A-Za-z0-9.-]+)[^\s\"'<>\)\]]*")
#: named public datasets and agencies, and the patterns that name them in code and data
DATASETS = {
    "BLS Consumer Price Index (CPI-U, medical care)": r"\bCPI-U\b|CUUR0000SAM|\bBLS CPI\b|Consumer Price Index",
    "CMS Clinical Laboratory Fee Schedule": r"\bCLFS\b|Clinical Laboratory Fee Schedule",
    "CMS Physician Fee Schedule": r"Physician Fee Schedule|\bMPFS\b",
    "CMS inpatient MS-DRG payments": r"\bMS-DRG\b",
    "CMS NADAC (drug acquisition cost)": r"\bNADAC\b",
    "Medicaid": r"\bMedicaid\b",
    "HCUP (Healthcare Cost and Utilization Project)": r"\bHCUP\b|Healthcare Cost and Utilization Project",
    "MEPS (Medical Expenditure Panel Survey)": r"\bMEPS\b|Medical Expenditure Panel Survey",
    "US life tables (CDC NCHS / SSA)": r"\blife tables?\b|\bNCHS\b|\bSSA\b actuarial",
    "NHANES": r"\bNHANES\b",
    "gnomAD": r"\bgnomAD\b",
    "ClinVar": r"\bClinVar\b",
    "CPIC guidelines": r"\bCPIC\b",
    "ClinPGx / PharmGKB": r"\bClinPGx\b|\bPharmGKB\b",
    "PharmVar": r"\bPharmVar\b",
    "UK Biobank": r"\bUK Biobank\b",
    "1000 Genomes": r"\b1000 Genomes\b|\b1000G\b",
    "PGS Catalog": r"\bPGS Catalog\b",
    "ACMG guidance": r"\bACMG\b",
    "ACOG guidance": r"\bACOG\b",
    "USPSTF recommendations": r"\bUSPSTF\b",
    "NCCN guidelines": r"\bNCCN\b",
    "ICER reports": r"\bICER report|Institute for Clinical and Economic Review",
    "NICE": r"\bNICE\b",
    "WHO": r"\bWHO\b",
    "AlphaMissense": r"\bAlphaMissense\b",
    "REVEL": r"\bREVEL\b",
}
_DATASETS = {name: re.compile(pat) for name, pat in DATASETS.items()}
#: the literal words each pattern needs, checked first: a plain substring test is far cheaper than the pattern itself
_HINTS = {name: tuple(re.sub(r".\?|\\b|[()]", "", alt).strip() for alt in pat.split("|"))   # "tables?" -> "table"
          for name, pat in DATASETS.items()}
_TRIGGERS = ("pmid", "pubmed", "pmc", "10.", "cpt", "hcpcs", "drg", "http")      # a line with none names no other source
_CORPORATE = {"ctt", "dpp", "cpic", "acmg", "uspstf", "who", "cms", "cdc", "nice", "giab", "clinvar", "pharmvar",
              "gnomad", "aha", "esc", "acog", "nccn", "icer", "the", "and", "see", "table", "figure", "supplement"}
_NAME_YEAR = re.compile(r"\b([A-Z][a-z][A-Za-z'\-]+)(?:\s+[A-Z]{1,3})?(?:\s+et\s+al\.?)?,?\s*\(?((?:19|20)\d{2})\b")
#: words that precede a year without being an author's name
_NOT_NAMES = {"january", "february", "march", "april", "may", "june", "july", "august", "september", "october",
              "november", "december", "college", "med", "journal", "society", "group", "study", "trial", "report",
              "committee", "association", "foundation", "institute", "hospital", "university", "network", "registry",
              "program", "survey", "panel", "consortium", "collaboration", "guideline", "guidelines", "update", "review",
              "data", "dataset", "census", "fee", "schedule", "medicare", "medicaid", "release", "version", "edition",
              "year", "years", "since", "from", "until", "through", "before", "after", "in", "of", "dollars", "price",
              "cost", "costs", "searched", "read", "accessed", "retrieved", "published", "diabetes", "cancer", "health",
              "jan", "feb", "mar", "apr", "jun", "jul", "aug", "sep", "sept", "oct", "nov", "dec", "states", "united",
              "national", "added", "sample", "definitive", "inhibitors", "estimated", "updated", "revised", "reported",
              "based", "using", "fiscal", "calendar", "cohort", "series", "approved", "label", "labels", "launched",
              "submitted", "classified", "moderate", "strong", "limited", "probable", "possible", "overall", "total"}
#: drug-name endings: "Bevacizumab 2024" names a drug and its year, not an author
_DRUG_ENDINGS = ("mab", "nib", "tide", "vir", "cillin", "mycin", "sertib", "parin", "statin", "pril", "sartan", "olol")
#: where one citation ends and the next begins, in the text before a PMID
_CLAUSE_END = re.compile(r"(?i);|\bPMIDs?\b|\bdoi\b|https?://|\[|\]|\bPMC\d")


@dataclass(frozen=True)
class Cite:
    kind: str          # "pmid", "pmc", "doi", "cpt", "drg", "dataset", "url"
    key: str           # the identifier, normalized
    path: str          # repository-relative path
    where: str         # the enclosing function or class, JSON key path, Markdown heading, or "module"
    context: str       # the citing text before the identifier, for the author and year audit (never printed in full)
    in_tests: bool


def _ascii(text: str) -> str:
    return unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode().lower()


def tracked_files() -> list[str]:
    out = subprocess.run(["git", "ls-files", "-z", "--", *[f"*{e}" for e in EXTENSIONS]], cwd=ROOT,
                         capture_output=True, check=True).stdout.decode().split("\0")
    return sorted(p for p in out if p and not p.startswith(SKIP_PREFIXES) and p not in SKIP_FILES
                  and "personal" not in p.lower())


def _enclosing(source: str) -> dict[int, str]:
    """Line number -> the qualified name of the innermost function or class that holds it (module level: absent)."""
    out: dict[int, str] = {}

    def visit(node, prefix: str) -> None:
        for child in ast.iter_child_nodes(node):
            if isinstance(child, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
                name = prefix + child.name
                for n in range(child.lineno, (child.end_lineno or child.lineno) + 1):
                    out[n] = name
                visit(child, name + ".")
            elif isinstance(child, ast.Assign | ast.AnnAssign) and not prefix:
                targets = child.targets if isinstance(child, ast.Assign) else [child.target]
                names = [t.id for t in targets if isinstance(t, ast.Name)]
                if names:
                    for n in range(child.lineno, (child.end_lineno or child.lineno) + 1):
                        out.setdefault(n, names[0])
            else:
                visit(child, prefix)

    with contextlib.suppress(SyntaxError):
        visit(ast.parse(source), "")
    return out


def _from_text(text: str) -> list[tuple[str, str, int, int]]:
    """(kind, key, start, end) for every source named in `text`."""
    found: list[tuple[str, str, int, int]] = []
    datasets = [name for name, hints in _HINTS.items() if any(h in text for h in hints)]
    if not datasets and not any(t in text.lower() for t in _TRIGGERS):
        return found
    for m in _PMID_LABELED.finditer(text):
        for d in re.finditer(r"\d{4,8}", m.group(1)):
            found.append(("pmid", str(int(d.group())), m.start(1) + d.start(), m.start(1) + d.end()))
    for m in _PUBMED_URL.finditer(text):
        found.append(("pmid", str(int(m.group(1))), m.start(1), m.end(1)))
    for m in _PMID_KEY.finditer(text):
        found.append(("pmid", str(int(m.group(1))), m.start(1), m.end(1)))
    for m in _PMC.finditer(text):
        found.append(("pmc", "PMC" + m.group(1), m.start(), m.end()))
    for m in _DOI.finditer(text):
        found.append(("doi", m.group(1).rstrip(".;:").lower(), m.start(1), m.end(1)))
    for m in _CPT.finditer(text):
        found.append(("cpt", m.group(1), m.start(1), m.end(1)))
    for m in _DRG.finditer(text):
        found.append(("drg", m.group(1), m.start(1), m.end(1)))
    for name in datasets:
        for m in _DATASETS[name].finditer(text):
            found.append(("dataset", name, m.start(), m.end()))
    for m in _URL.finditer(text):
        host = m.group(1).lower().removeprefix("www.")
        if host not in ("pubmed.ncbi.nlm.nih.gov", "doi.org", "dx.doi.org"):
            found.append(("url", host, m.start(), m.end()))
    return found


def _cites_in(text: str, path: str, where, in_tests: bool) -> list[Cite]:
    """The citations in `text`. `where` is a fixed label, or a function from a character offset to one (code and
    Markdown are searched whole, once per pattern, and each match is placed by its offset)."""
    out = []
    seen = set()
    place = where if callable(where) else (lambda _offset: where)
    for kind, key, start, _end in sorted(_from_text(text), key=lambda f: f[2]):
        label = place(start)
        if kind in ("dataset", "url"):
            if (kind, key, label) in seen:
                continue
            seen.add((kind, key, label))
        line_start = text.rfind("\n", 0, start) + 1                 # the audit reads only the citing line
        out.append(Cite(kind, key, path, label, text[max(line_start, start - 160):start], in_tests))
    return out


def _json_strings(node, path: str = ""):
    if isinstance(node, dict):
        for k, v in node.items():
            sub = f"{path}.{k}" if path else str(k)
            if re.fullmatch(r"pmids?", str(k), re.I):
                for x in (v if isinstance(v, list) else [v]):
                    if isinstance(x, int | str) and str(x).strip().isdigit():
                        yield sub, f"PMID {int(str(x).strip())}"
            yield from _json_strings(v, sub)
    elif isinstance(node, list):
        for i, v in enumerate(node):
            yield from _json_strings(v, f"{path}[{i}]")
    elif isinstance(node, str):
        yield path, node


def _line_of(text: str):
    """A function from a character offset to its 1-based line number."""
    starts = [0] + [m.end() for m in re.finditer("\n", text)]
    return lambda offset: bisect.bisect_right(starts, offset)


def harvest(files: list[str] | None = None) -> list[Cite]:
    """Every citation in the tracked files, with its location."""
    cites: list[Cite] = []
    for rel in files if files is not None else tracked_files():
        p = ROOT / rel
        try:
            text = p.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        if MOVED_MARKER in text:
            continue
        in_tests = rel.startswith("tests/")
        if rel.endswith(".py"):
            symbol, line = _enclosing(text), _line_of(text)
            cites += _cites_in(text, rel, lambda offset, symbol=symbol, line=line: symbol.get(line(offset), "module"),
                               in_tests)
        elif rel.endswith(".json"):
            try:
                data = json.loads(text)
            except ValueError:
                continue
            # every string of the file joined, one per line, searched once; a match is placed by its offset
            paths, starts, parts, pos = [], [], [], 0
            for key_path, s in _json_strings(data):
                s = s.replace("\n", " ")
                paths.append(re.sub(r"\[\d+\]", "[]", key_path) or "(top level)")
                starts.append(pos)
                parts.append(s)
                pos += len(s) + 1

            def key_of(offset: int, paths=paths, starts=starts) -> str:
                return paths[bisect.bisect_right(starts, offset) - 1]
            if parts:
                cites += _cites_in("\n".join(parts), rel, key_of, in_tests)
        else:
            if rel.endswith(".md") and GENERATED_FROM in text:
                text = text.split(GENERATED_FROM, 1)[0]
            heads = [(m.start(), m.group(1).strip()[:80]) for m in re.finditer(r"(?m)^#{1,6}\s+(.*)$", text)]
            offsets = [o for o, _h in heads]

            def heading(offset: int, heads=heads, offsets=offsets) -> str:
                i = bisect.bisect_right(offsets, offset) - 1
                return heads[i][1] if i >= 0 else "(top)"
            cites += _cites_in(text, rel, heading, in_tests)
    return cites


# ── PubMed metadata (looked up once, kept in the repository, so the documents regenerate offline) ──────────────────────

def load_cache() -> dict:
    if CACHE.exists():
        return json.loads(CACHE.read_text(encoding="utf-8"))
    return {"_what_this_is": ("PubMed metadata (NCBI esummary) for every PMID the program cites; written by "
                              "`python -m tools.dev.sources_index --fetch`."), "records": {}}


def fetch(pmids: list[str], cache: dict, batch: int = 150, pause: float = 0.4) -> int:
    """Look up the PMIDs the cache lacks. Sends only the PMIDs and a tool name; no email, no personal data."""
    todo = [p for p in pmids if p not in cache["records"]]
    for i in range(0, len(todo), batch):
        ids = todo[i:i + batch]
        url = f"{ESUMMARY}?db=pubmed&retmode=json&tool=genomelens&id={','.join(ids)}"
        with urllib.request.urlopen(url, timeout=60) as r:          # a fixed https endpoint
            result = json.loads(r.read().decode()).get("result", {})
        for pmid in ids:
            rec = result.get(pmid) or {"error": "not returned"}
            if "error" in rec:
                cache["records"][pmid] = {"error": str(rec["error"])}
                continue
            ids_ = {a.get("idtype"): a.get("value") for a in rec.get("articleids", [])}
            cache["records"][pmid] = {
                "title": rec.get("title", "").strip(),
                "authors": [a.get("name", "") for a in rec.get("authors", []) if a.get("authtype", "Author") == "Author"],
                "journal": rec.get("source", ""), "year": (rec.get("pubdate", "") or "")[:4],
                "doi": ids_.get("doi", ""), "pmc": ids_.get("pmc", ""),
            }
        time.sleep(pause)
    return len(todo)


def save_cache(cache: dict) -> None:
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    cache["records"] = dict(sorted(cache["records"].items(), key=lambda kv: int(kv[0])))
    CACHE.write_text(json.dumps(cache, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


# ── the author and year audit ─────────────────────────────────────────────────────────────────────────────────────────

def _surnames(rec: dict) -> set[str]:
    out = set()
    for a in rec.get("authors", []):
        parts = a.split()
        tokens = parts[:-1] if len(parts) > 1 else parts          # "Castelo Taboada A" -> Castelo, Taboada
        for t in tokens:
            for piece in re.split(r"[-']", _ascii(t)):
                if piece:
                    out.add(piece)
    return out


_PLACES = {"america", "american", "europe", "european", "asia", "africa", "australia", "canada", "china", "chinese",
           "japan", "japanese", "korea", "taiwan", "india", "france", "french", "germany", "german", "italy", "italian",
           "spain", "switzerland", "netherlands", "dutch", "sweden", "swedish", "norway", "denmark", "danish", "finland",
           "israel", "brazil", "turkey", "iran", "egypt", "saudi", "pakistan", "mexico", "england", "english", "scotland",
           "wales", "ireland", "britain", "british", "ontario", "quebec", "california", "texas", "york", "boston"}


def _fold(name: str) -> str:
    """A surname compared across spellings: accents dropped and German umlaut spellings folded (Koenig = Konig)."""
    s = _ascii(name)
    for a, b in (("oe", "o"), ("ue", "u"), ("ae", "a"), ("ss", "s")):
        s = s.replace(a, b)
    return s


def journal_words(records: dict) -> set[str]:
    """Every word of every cited journal's name: a word like "Pediatr" before a year is a journal, not an author."""
    return {w for rec in records.values() for w in re.findall(r"[a-z]+", _ascii(rec.get("journal", ""))) if len(w) > 2}


def audit_one(context: str, rec: dict, journals: frozenset[str] | set[str] = frozenset()) -> tuple[str, str] | None:
    """(cited, why) when the authors or year named just before a PMID disagree with PubMed; None when one of the names
    is an author (and its year is within one), or when the citation names no one."""
    if not rec or "error" in rec:
        return None
    context = re.sub(r"(?i)(\bPMIDs?\b[\s:#=]*|https?://pubmed\.ncbi\.nlm\.nih\.gov/)$", "", context)  # its own label
    cuts = list(_CLAUSE_END.finditer(context))
    clause = context[cuts[-1].end():] if cuts else context      # only this citation's own words
    candidates = []
    for m in _NAME_YEAR.finditer(clause):
        low = _ascii(m.group(1))
        if (low in _CORPORATE or low in _NOT_NAMES or low in _PLACES or low in journals or len(low) < 3
                or low.endswith(_DRUG_ENDINGS)):
            continue
        candidates.append((m.group(1), m.group(2)))
    if not candidates:
        return None
    names = {_fold(n) for n in _surnames(rec)}
    for name, year in candidates:
        if any(_fold(piece) in names for piece in re.split(r"[-']", name) if piece):
            if rec.get("year") and abs(int(rec["year"]) - int(year)) > 1:
                return (f"{name} {year}", f"PubMed dates it {rec['year']}")
            return None
    name, year = candidates[-1]
    return (f"{name} {year}", f"PubMed lists {', '.join(rec.get('authors', [])[:3]) or 'no authors'}")


# ── rendering ─────────────────────────────────────────────────────────────────────────────────────────────────────────

GROUPS = (("a-c", "ABC"), ("d-g", "DEFG"), ("h-k", "HIJK"), ("l-m", "LM"), ("n-r", "NOPQR"), ("s", "S"),
          ("t-z", "TUVWXYZ"))


def _first_author(rec: dict) -> str:
    a = (rec.get("authors") or [""])[0]
    return a.split()[0] if a else ""


def _group_of(rec: dict) -> str:
    first = _ascii(_first_author(rec))[:1].upper() or "Z"
    return next((slug for slug, letters in GROUPS if first in letters), "t-z")


def _md(text: str) -> str:
    return text.replace("|", "\\|").replace("\n", " ").strip()


def _locations(cites: list[Cite], cap: int = 12) -> str:
    seen, items = set(), []
    for c in sorted(cites, key=lambda c: (c.path, c.where)):
        k = (c.path, c.where)
        if k not in seen:
            seen.add(k)
            items.append(f"`{c.path}` ({_md(c.where)})")
    more = len(items) - cap
    return "; ".join(items[:cap]) + (f"; and {more} more" if more > 0 else "")


def audit_flags(by: dict, found: list[str], recs: dict) -> list[tuple]:
    """(pmid, cite, cited, why) for every citation whose named author or year disagrees with PubMed's record for the PMID."""
    flags = []
    journals = journal_words(recs)
    for p in found:
        for c in by[("pmid", p)]:
            a = audit_one(c.context, recs[p], journals)
            if a:
                flags.append((p, c, *a))
    return flags


def load_reviewed() -> dict[str, dict]:
    """The classification of the audit's rows: `{"<pmid>|<cited as>": {"disposition": "artifact" | "finding", "reason": ..., "ledger": ...}}`."""
    if not REVIEWED.exists():
        return {}
    return json.loads(REVIEWED.read_text(encoding="utf-8")).get("reviewed", {})


def review_key(pmid: str, cited: str) -> str:
    return f"{pmid}|{cited}"


def unreviewed(flags: list[tuple], reviewed: dict[str, dict]) -> list[str]:
    """The audit rows (as `pmid|cited as`) that nobody has classified, sorted."""
    return sorted({review_key(p, cited) for p, _c, cited, _why in flags} - set(reviewed))


def render(cites: list[Cite], cache: dict) -> dict[Path, str]:
    """The index page and the section pages, as {path: text}."""
    recs = cache["records"]
    prod = [c for c in cites if not c.in_tests]
    by: dict[tuple[str, str], list[Cite]] = defaultdict(list)
    for c in prod:
        by[(c.kind, c.key)].append(c)
    pmids = sorted({k for kind, k in by if kind == "pmid"}, key=int)
    test_only = sorted({c.key for c in cites if c.in_tests and c.kind == "pmid"} - set(pmids), key=int)
    found = [p for p in pmids if p in recs and "error" not in recs[p]]
    missing = [p for p in pmids if p in recs and "error" in recs[p]]
    unlooked = [p for p in pmids if p not in recs]
    flags = audit_flags(by, found, recs)
    reviewed = load_reviewed()
    pages: dict[Path, str] = {}

    def entry(p: str) -> str:
        rec = recs.get(p, {})
        authors = rec.get("authors", [])
        who = ", ".join(authors[:3]) + (" et al." if len(authors) > 3 else "")
        doi = f" · DOI [{rec['doi']}](https://doi.org/{rec['doi']})" if rec.get("doi") else ""
        pmc = f" · {rec['pmc']}" if rec.get("pmc") else ""
        return (f'<a id="pmid-{p}"></a>\n**{_md(who) or "(no authors listed)"} ({rec.get("year", "")}).** '
                f'{_md(rec.get("title", ""))} *{_md(rec.get("journal", ""))}.* '
                f"PMID [{p}](https://pubmed.ncbi.nlm.nih.gov/{p}/){doi}{pmc}  \n"
                f"Cited in {len({(c.path, c.where) for c in by[('pmid', p)]})} places: {_locations(by[('pmid', p)])}\n")

    groups: dict[str, list[str]] = defaultdict(list)
    for p in sorted(found, key=lambda p: (_ascii(_first_author(recs[p])), recs[p].get("year", ""), int(p))):
        groups[_group_of(recs[p])].append(p)
    for slug, letters in GROUPS:
        body = "\n".join(entry(p) for p in groups.get(slug, []))
        pages[PARTS / f"pubmed-{slug}.md"] = (
            f"# PubMed sources, first authors {letters[0]} to {letters[-1]}\n\n"
            f"Generated by `python -m tools.dev.sources_index`; do not edit by hand. Titles, authors, journals and years are "
            f"from PubMed. Back to the [index](../SOURCES.md).\n\n{body}")

    def other(kind: str, title: str, note: str) -> str:
        keys = sorted({k for kd, k in by if kd == kind}, key=lambda k: (len(k), k) if kind == "cpt" else k)
        rows = "\n".join(f"| {_md(k)} | {len({(c.path, c.where) for c in by[(kind, k)]})} | {_locations(by[(kind, k)], 8)} |"
                         for k in keys)
        return f"## {title}\n\n{note}\n\n| Source | Places | Cited in |\n|---|---:|---|\n{rows}\n"

    pages[PARTS / "other.md"] = (
        "# Sources outside PubMed\n\nGenerated by `python -m tools.dev.sources_index`; do not edit by hand. Back to the "
        "[index](../SOURCES.md).\n\n"
        + other("dataset", "Named datasets, agencies and guidelines", "Matched by name in the code and data.")
        + "\n" + other("cpt", "CPT and HCPCS codes", "Procedure and laboratory codes the engine prices; the fee schedule and "
                                                     "year are named where each is cited.")
        + "\n" + other("drg", "MS-DRGs", "Medicare inpatient payment groups.")
        + "\n" + other("pmc", "PubMed Central articles", "Open full texts cited by PMC ID.")
        + "\n" + other("url", "Other web sources, by site", "Links other than PubMed and doi.org."))

    pages[PARTS / "dois.md"] = (
        "# DOIs\n\nGenerated by `python -m tools.dev.sources_index`; do not edit by hand. Back to the "
        "[index](../SOURCES.md).\n\n" + other("doi", "Every DOI cited directly",
                                              "A DOI that belongs to a PMID is also on that PMID's entry."))

    def _review_cell(p: str, cited: str) -> str:
        r = reviewed.get(review_key(p, cited))
        if not r:
            return "NOT REVIEWED"
        return _md(f"{r['disposition']}: {r['reason']}" + (f" ({r['ledger']})" if r.get("ledger") else ""))

    audit_rows = "\n".join(f"| [{p}](https://pubmed.ncbi.nlm.nih.gov/{p}/) | {_md(cited)} | {_md(why)} | "
                           f"{_md(recs[p].get('title', ''))[:110]} | `{c.path}` ({_md(c.where)}) | {_review_cell(p, cited)} |"
                           for p, c, cited, why in flags)
    miss_rows = "\n".join(f"| {p} | {_md(recs[p]['error'])} | {_locations(by[('pmid', p)], 6)} |" for p in missing)
    unl_rows = "\n".join(f"| {p} | {_locations(by[('pmid', p)], 6)} |" for p in unlooked)
    pages[PARTS / "audit.md"] = (
        "# Source audit\n\nGenerated by `python -m tools.dev.sources_index`; do not edit by hand. Back to the "
        "[index](../SOURCES.md).\n\n"
        "## The author or year a citation names disagrees with PubMed\n\n"
        "For each cited PMID, the surname and year written just before it are compared with PubMed's record. A row here "
        "is a citation to check: a wrong PMID, a wrong name, or a name that belongs to a neighboring citation.\n\n"
        "| PMID | Cited as | PubMed | PubMed title | Where | Reviewed as |\n|---|---|---|---|---|---|\n"
        f"{audit_rows}\n\n## PMIDs PubMed does not return\n\n| PMID | PubMed says | Cited in |\n|---|---|---|\n{miss_rows}\n\n"
        f"## PMIDs not yet looked up\n\nRun `python -m tools.dev.sources_index --fetch` to look them up.\n\n"
        f"| PMID | Cited in |\n|---|---|\n{unl_rows}\n\n"
        f"## PMIDs cited only in tests\n\n{len(test_only)} PMIDs appear only under `tests/` (fixtures, and identifiers kept "
        f"to prove a wrong one is refused): {', '.join(test_only) or 'none'}.\n")

    n_cpt = len({k for kd, k in by if kd == "cpt"})
    lookup = "\n".join(
        f'| <a id="pmid-{p}"></a>[{p}](sources/pubmed-{_group_of(recs[p])}.md#pmid-{p}) | {_md(_first_author(recs[p]))} '
        f"{recs[p].get('year', '')} | {_md(recs[p].get('journal', ''))} | {len({(c.path, c.where) for c in by[('pmid', p)]})} |"
        if p in found else
        f'| <a id="pmid-{p}"></a>{p} | (see the [audit](sources/audit.md)) | | {len({(c.path, c.where) for c in by[("pmid", p)]})} |'
        for p in pmids)
    pages[INDEX] = (
        "# Sources: the program's reference sheet\n\n"
        "Every source the program cites, harvested from the tracked code, data and documents, with where each is cited. "
        "Generated by `python -m tools.dev.sources_index` (`tools/dev/sources_index.py`); do not edit by hand. Titles, "
        "authors, journals and years are from PubMed (NCBI esummary), kept in `data/reference/pubmed_metadata.json`. "
        "Data files (`.txt`, `.csv`, `.vcf`) are never read, and tests are counted apart.\n\n"
        "| What | Count |\n|---|---:|\n"
        f"| PubMed articles cited (PMIDs) | {len(pmids)} |\n| ... with PubMed metadata | {len(found)} |\n"
        f"| ... that PubMed does not return | {len(missing)} |\n| ... not yet looked up | {len(unlooked)} |\n"
        f"| Citations whose author or year disagrees with PubMed | {len(flags)} |\n"
        f"| DOIs | {len({k for kd, k in by if kd == 'doi'})} |\n| PMC full texts | {len({k for kd, k in by if kd == 'pmc'})} |\n"
        f"| CPT and HCPCS codes | {n_cpt} |\n| MS-DRGs | {len({k for kd, k in by if kd == 'drg'})} |\n"
        f"| Named datasets and guidelines | {len({k for kd, k in by if kd == 'dataset'})} |\n"
        f"| Other web sites | {len({k for kd, k in by if kd == 'url'})} |\n\n"
        "## The parts\n\n"
        + "".join(f"- [PubMed sources, first authors {letters[0]} to {letters[-1]}](sources/pubmed-{slug}.md) "
                  f"({len(groups.get(slug, []))})\n" for slug, letters in GROUPS)
        + "- [Sources outside PubMed](sources/other.md): datasets and guidelines, fee schedules and codes, PMC texts, web sites\n"
        "- [DOIs](sources/dois.md): every DOI cited directly\n"
        "- [Audit](sources/audit.md): citations to check, PMIDs PubMed does not return, PMIDs cited only in tests\n\n"
        "## Every PMID\n\nLink to a source as `SOURCES.md#pmid-<PMID>`.\n\n"
        f"| PMID | First author, year | Journal | Places cited |\n|---|---|---|---:|\n{lookup}\n")
    return pages


def write(pages: dict[Path, str]) -> None:
    PARTS.mkdir(parents=True, exist_ok=True)
    from core import release_notice as _rn
    for path, text in pages.items():
        path.write_text(_rn.apply(path, text), encoding="utf-8")


def stale(pages: dict[Path, str]) -> list[str]:
    from core import release_notice as _rn
    return [str(p.relative_to(ROOT)) for p, text in pages.items()
            if not p.exists() or p.read_text(encoding="utf-8") != _rn.apply(p, text)]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fetch", action="store_true", help="look up the PMIDs the cache lacks (needs network)")
    ap.add_argument("--check", action="store_true", help="exit 1 if a document is stale; write nothing")
    args = ap.parse_args(argv)
    cites = harvest()
    cache = load_cache()
    if args.fetch:
        pmids = sorted({c.key for c in cites if c.kind == "pmid" and not c.in_tests}, key=int)
        n = fetch(pmids, cache)
        cache["records"] = {k: v for k, v in cache["records"].items() if k in set(pmids)}   # only what is cited
        save_cache(cache)
        print(f"looked up {n} PMIDs; the cache holds {len(cache['records'])}")
    pages = render(cites, cache)
    if args.check:
        bad = stale(pages)
        if bad:
            print("stale: run `python -m tools.dev.sources_index`:\n  " + "\n  ".join(bad))
            return 1
        recs = cache["records"]
        by_pmid = {("pmid", p): [c for c in cites if c.kind == "pmid" and c.key == p and not c.in_tests]
                   for p in {c.key for c in cites if c.kind == "pmid" and not c.in_tests}}
        found = sorted(p for p in {k[1] for k in by_pmid} if p in recs and "error" not in recs[p])
        loose = unreviewed(audit_flags(by_pmid, found, recs), load_reviewed())
        if loose:
            print("citations the audit flags that nobody has classified (add each to data/reference/citation_audit_reviewed.json as an artifact "
                  "or a finding):\n  " + "\n  ".join(loose))
            return 1
        print("sources index current; every audit row is classified")
        return 0
    write(pages)
    print(f"wrote {len(pages)} pages under {OUT_DIR.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
