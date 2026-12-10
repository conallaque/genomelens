# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Supply-chain records for the product's locked environment: the lock, the license notices, the license policy, the SBOM.

Layer: outside the product (developer tooling), standard library only. Milestone C12 (2026-11-23).

    python -m tools.dev.supply_chain check              offline: the lock, licenses, notices, SBOM and vulnerability scan agree
    python -m tools.dev.supply_chain build WHEELHOUSE   write validation/supply_chain/licenses.json and THIRD_PARTY_NOTICES.md
                                                        from the wheels the lock names (each verified against the lock's hashes)

THE FILES. `requirements.lock` is the hash-pinned closure of `requirements.txt` (the audited pins), compiled by
`uv pip compile --universal --generate-hashes --no-build` (the exact command is its first line): every wheel of each pinned
version carries its SHA-256, so `pip install --require-hashes -r requirements.lock` installs the same bytes anywhere, and no
package is built from source. `validation/supply_chain/licenses.json` and `THIRD_PARTY_NOTICES.md` are written from the
wheels themselves (their METADATA and bundled license files, read as data and never run). `validation/supply_chain/sbom.cdx.json`
is a CycloneDX document made by `cyclonedx-py environment` in an environment installed from the lock.
`validation/supply_chain/license_review.json` holds what a person has read and accepted. `vulnerability_scan_<date>.json` is
`pip-audit`'s result for the lock, with the lock's SHA-256 it was run on; `advisory_review.json` says, for each advisory it
reported, whether it applies here and what to do.

THE POLICY. A package's declared license is classified `permissive`, `review` (weak copyleft such as MPL or LGPL) or `denied`
(GPL, AGPL, PolyForm, SSPL, Business Source, non-commercial terms). A denied license in the lock fails the check: it is
reported, not added (D-034). A `review` license, and any license FILE that mentions a copyleft license (a wheel can bundle
other people's libraries under their own terms), needs an entry in `license_review.json` saying what it is and why it is
acceptable, so a new package or a version bump that brings one cannot pass unread.
"""
from __future__ import annotations

import argparse
import email.parser
import hashlib
import json
import re
import sys
import zipfile
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOCK = ROOT / "requirements.lock"
PINS = ROOT / "requirements.txt"
DIR = ROOT / "validation" / "supply_chain"
LICENSES = DIR / "licenses.json"
REVIEW = DIR / "license_review.json"
SBOM = DIR / "sbom.cdx.json"
NOTICES = ROOT / "THIRD_PARTY_NOTICES.md"


def normalize(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


# ── the lock ─────────────────────────────────────────────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class Pin:
    name: str
    version: str
    hashes: tuple[str, ...]
    marker: str = ""


_PIN = re.compile(r"^([A-Za-z0-9][A-Za-z0-9._-]*)==([^\s;\\]+)\s*(?:;\s*([^\\]+?))?\s*\\?$")
_HASH = re.compile(r"--hash=sha256:([0-9a-f]{64})")


def parse_lock(text: str) -> dict[str, Pin]:
    """The pins of a `uv pip compile --generate-hashes` file, by normalized name."""
    pins: dict[str, Pin] = {}
    current: tuple[str, str, str] | None = None
    hashes: list[str] = []

    def close() -> None:
        if current is not None:
            pins[normalize(current[0])] = Pin(current[0], current[1], tuple(hashes), current[2])
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        if line[0] not in " \t":
            close()
            m = _PIN.match(line.strip())
            current, hashes = ((m.group(1), m.group(2), (m.group(3) or "").strip()) if m else None), []
            continue
        hashes += _HASH.findall(line)
    close()
    return pins


def parse_pins(text: str) -> dict[str, str]:
    """`name==version` lines of requirements.txt (comments and blank lines ignored)."""
    out = {}
    for line in text.splitlines():
        m = re.match(r"^([A-Za-z0-9][A-Za-z0-9._-]*)(?:\[[^\]]*\])?==([^\s#;]+)", line.strip())
        if m:
            out[normalize(m.group(1))] = m.group(2)
    return out


def lock_problems(lock_text: str, pins_text: str) -> list[str]:
    """What is wrong with the lock: a pin of requirements.txt missing or at another version, an entry without a SHA-256."""
    lock, pins = parse_lock(lock_text), parse_pins(pins_text)
    problems = [f"{n}=={v} is in requirements.txt but {'not in' if n not in lock else lock[n].version + ' is in'} the lock"
                for n, v in sorted(pins.items()) if n not in lock or lock[n].version != v]
    problems += [f"{p.name}=={p.version} has no hash" for p in lock.values() if not p.hashes]
    if not lock:
        problems.append("the lock holds no pins")
    return problems


# ── the licenses ─────────────────────────────────────────────────────────────────────────────────────────────────────────

_DENIED = re.compile(r"(?<![A-Za-z])AGPL(?![A-Za-z])|(?<![A-Za-z])GPL(?:v?\d(?:\.\d)?\+?)?(?![A-Za-z])|GNU (Affero )?General Public|PolyForm|SSPL|Server Side Public|"
                     r"Business Source|BUSL|Commons Clause|non-?commercial|CC-BY-NC|proprietary", re.I)
_REVIEW = re.compile(r"LGPL|Lesser General Public|Mozilla Public|(?<![A-Za-z])MPL|Eclipse Public|(?<![A-Za-z])EPL|CDDL|"
                     r"CC-BY-SA|EUPL|Artistic|(?<![A-Za-z])OSL", re.I)
_PERMISSIVE = re.compile(r"(?<![A-Za-z])(MIT|BSD|ISC|0BSD|Zlib|CC0|HPND|PSF|PostgreSQL|X11|Unlicense|BlueOak)|Apache|Python Software "
                         r"Foundation|Public Domain|MIT-CMU", re.I)
_MENTION = re.compile(r"(?<![A-Za-z])(AGPL|LGPL|GPL|PolyForm|MPL)(?:v?\d(?:\.\d)?\+?)?(?![A-Za-z])|"
                      r"GNU (Affero |Lesser |Library )?General Public|Mozilla Public", re.I)
_LICENSE_FILE = re.compile(r"(^|/)(licen[cs]es?|copying|notice)([^/]*)$", re.I)
_ORDER = {"permissive": 0, "review": 1, "denied": 2, "unknown": 3}


def classify(declared: str) -> str:
    """`permissive`, `review`, `denied` or `unknown` for a declared license: an SPDX expression (OR takes the best
    alternative, AND the worst), a classifier, or the first words of a License field."""
    text = " ".join(declared.split())
    if not text:
        return "unknown"
    if re.search(r"\bOR\b", text):
        return min((classify(part) for part in re.split(r"\s+OR\s+", text)), key=_ORDER.__getitem__)
    if re.search(r"\bAND\b", text):
        return max((classify(part) for part in re.split(r"\s+AND\s+", text)), key=_ORDER.__getitem__)
    if _DENIED.search(text):
        return "denied"
    if _REVIEW.search(text):
        return "review"
    return "permissive" if _PERMISSIVE.search(text) else "unknown"


def _mention_token(m: re.Match) -> str:
    """AGPL, LGPL, GPL, MPL or POLYFORM for a match of `_MENTION`, whether it was written as a name or as the long form."""
    if m.group(1):
        return m.group(1).upper()
    long = m.group(0).lower()
    return "AGPL" if "affero" in long else "LGPL" if ("lesser" in long or "library" in long) else "MPL" if "mozilla" in long else "GPL"


def wheel_info(path: Path) -> dict:
    """What a wheel says about itself, read as data: its metadata, its declared license, its license files, and which
    copyleft licenses those files mention (a wheel can bundle other people's libraries under their own terms)."""
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        meta = next(n for n in names if n.endswith(".dist-info/METADATA"))
        m = email.parser.Parser().parsestr(z.read(meta).decode("utf-8", "replace"))
        files = {n: z.read(n).decode("utf-8", "replace").replace("\r\n", "\n")
                 for n in sorted(names) if _LICENSE_FILE.search(n) and not n.endswith("/")}
    classifiers = [c.split("::")[-1].strip() for c in (m.get_all("Classifier") or []) if c.startswith("License ::")]
    field = " ".join((m.get("License") or "").split())
    declared = m.get("License-Expression") or "; ".join(classifiers) or field[:120]
    mentions = sorted({_mention_token(x) for t in files.values() for x in _MENTION.finditer(t)})
    return {"name": m["Name"], "version": m["Version"], "declared": declared, "class": classify(declared),
            "home_page": m.get("Home-page") or next((u.split(",", 1)[-1].strip() for u in (m.get_all("Project-URL") or [])
                                                     if u.lower().startswith(("homepage", "home"))), ""),
            "mentions": mentions, "files": files, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def records(lock_text: str, wheelhouse: Path) -> list[dict]:
    """One record per locked package, from the wheel in `wheelhouse`, which must be one the lock hashes."""
    out, problems = [], []
    for _, pin in sorted(parse_lock(lock_text).items()):
        stem = re.sub(r"[-_.]+", "_", pin.name).lower() + "-" + pin.version + "-"
        found = [w for w in sorted(wheelhouse.glob("*.whl")) if w.name.lower().startswith(stem)]
        if not found:
            problems.append(f"{pin.name}=={pin.version}: no wheel in {wheelhouse}")
            continue
        info = wheel_info(found[0])
        if info["sha256"] not in pin.hashes:
            problems.append(f"{found[0].name}: its SHA-256 is not one the lock lists")
        out.append({**info, "name": pin.name, "version": pin.version, "wheel": found[0].name})
    if problems:
        raise SystemExit("the wheelhouse does not match the lock:\n  " + "\n  ".join(problems))
    return out


def license_problems(licenses: list[dict], review: dict) -> list[str]:
    """The policy: nothing denied or unknown; a `review` license and every copyleft mention in a license file acknowledged."""
    problems = []
    for r in licenses:
        who = f"{r['name']} {r['version']}"
        if r["class"] in ("denied", "unknown"):
            problems.append(f"{who}: license {r['declared']!r} is {r['class']}")
        note = review.get(normalize(r["name"]), {})
        if r["class"] == "review" and not note.get("reason"):
            problems.append(f"{who}: license {r['declared']!r} needs a reviewed reason in license_review.json")
        unread = sorted(set(r["mentions"]) - set(note.get("acknowledged_mentions", [])))
        if unread:
            problems.append(f"{who}: its license files mention {', '.join(unread)}, not yet acknowledged in license_review.json")
    return problems


# ── the notices ──────────────────────────────────────────────────────────────────────────────────────────────────────────

def render_optional_programs(programs: list[dict]) -> list[str]:
    """The notice section for programs the person may install outside the repository: named, versioned, licensed, and never vendored or redistributed."""
    if not programs:
        return []
    out = ["", "## Optional external programs", "",
           "These programs are not part of the product and are not in this repository, its lock or any bundle. The person may install them, each at the pinned version below, "
           "outside the repository (`tools/install_pinned_tool.py`, with the archive's SHA-256 checked); the product runs them as separate programs, never links, vendors or redistributes them, and works without them:", ""]
    return out + [f"- **{e['name']} {e['version']}** ({e['license']}): {e['use']}" for e in programs]


NOTICES_MARK = "## 7. Package notices (generated)"


def notices_preamble() -> list[str]:
    """The hand-written part of THIRD_PARTY_NOTICES.md (the license's third-party sections), kept as written above the generated part."""
    try:
        text = NOTICES.read_text(encoding="utf-8")
    except OSError:
        return ["# Third-party notices", ""]
    return text[:text.index(NOTICES_MARK)].rstrip("\n").split("\n") + [""] if NOTICES_MARK in text else ["# Third-party notices", ""]


def render_notices(licenses: list[dict], review: dict, excluded: list[dict], optional: list[dict] | None = None) -> str:
    out = notices_preamble() + [NOTICES_MARK, "",
           "GenomeLens runs on the open-source packages below, locked in `requirements.lock` to the exact files whose SHA-256 each",
           "wheel was checked against. This section is generated from those wheels by `python -m tools.dev.supply_chain build`,",
           "which keeps everything above it as written; each package's own license files follow. A wheel can bundle other people's",
           "libraries under their own terms: where one mentions a copyleft license, the reviewed reason is given with the package.", "",
           "## Packages", "", "| Package | Version | Declared license | Class |", "|---|---|---|---|"]
    out += [f"| {r['name']} | {r['version']} | {r['declared'] or '(none stated)'} | {r['class']} |" for r in licenses]
    notes = [(r, review.get(normalize(r["name"]), {})) for r in licenses]
    notes = [(r, n) for r, n in notes if n.get("reason")]
    if notes:
        out += ["", "## Reviewed licenses", ""]
        out += [f"- **{r['name']} {r['version']}** ({r['declared']}): {n['reason']}" for r, n in notes]
    if excluded:
        out += ["", "## Reported, not added", "",
                "Licenses the product cannot carry (decision D-034) are not in the lock. These were considered and left out:", ""]
        out += [f"- **{e['name']}** ({e['license']}): {e['reason']}" for e in excluded]
    out += render_optional_programs(optional or [])
    out += ["", "## License texts", ""]
    for r in licenses:
        out += [f"### {r['name']} {r['version']}", ""]
        if not r["files"]:
            out += ["(the wheel ships no license file; its declared license is above)", ""]
        for name, text in r["files"].items():
            out += [f"#### `{name.split('.dist-info/')[-1]}`", "", "```text", text.rstrip("\n"), "```", ""]
    return "\n".join(out).rstrip("\n") + "\n"


def licenses_json(licenses: list[dict]) -> str:
    keep = ("name", "version", "declared", "class", "mentions", "wheel", "sha256", "home_page")
    rows = [{**{k: r[k] for k in keep}, "license_files": sorted(r["files"])} for r in licenses]
    return json.dumps({"lock": "requirements.lock", "packages": rows}, indent=2) + "\n"


# ── the consistency check (offline) ──────────────────────────────────────────────────────────────────────────────────────

def sbom_problems(sbom: dict, lock: dict[str, Pin]) -> list[str]:
    """The SBOM's library components against the lock: the same names and versions (the product itself aside)."""
    seen = {normalize(c["name"]): c.get("version") for c in sbom.get("components", []) if c.get("type") == "library"}
    problems = [f"{p.name}=={p.version} is locked but not in the SBOM" if n not in seen else
                f"{p.name}: the SBOM has {seen[n]}, the lock {p.version}" for n, p in sorted(lock.items())
                if seen.get(n) != p.version]
    problems += [f"{n} is in the SBOM but not in the lock" for n in sorted(set(seen) - set(lock) - {"pip", "setuptools"})]
    return problems


def scan_problems(scan: dict, lock_text: str, advisories: dict) -> list[str]:
    """The recorded vulnerability scan against the lock and the reviews: it was run on THIS lock (a changed lock needs a new
    scan), it covers every locked package at its version, and every advisory it reported has a reviewed assessment."""
    lock = parse_lock(lock_text)
    problems = []
    if scan.get("lock_sha256") != hashlib.sha256(lock_text.encode("utf-8")).hexdigest():
        problems.append("the vulnerability scan was run on another version of requirements.lock: scan it again")
    audited = {normalize(d["name"]): d["version"] for d in scan.get("result", {}).get("dependencies", [])}
    problems += [f"{p.name}=={p.version} was not covered by the vulnerability scan" for n, p in sorted(lock.items())
                 if audited.get(n) != p.version]
    known = advisories.get("advisories", {})
    for d in scan.get("result", {}).get("dependencies", []):
        for v in d.get("vulns", []):
            note = known.get(v["id"], {})
            if not note.get("assessment") or normalize(note.get("package", "")) != normalize(d["name"]):
                problems.append(f"{d['name']} {d['version']}: advisory {v['id']} has no reviewed assessment in advisory_review.json")
    return problems


def check(root: Path = ROOT) -> list[str]:
    """Everything that can be checked without a download: the lock against requirements.txt, the recorded licenses against
    the lock and the policy, the notices against the licenses, the SBOM against the lock."""
    lock_text = (root / "requirements.lock").read_text(encoding="utf-8")
    problems = lock_problems(lock_text, (root / "requirements.txt").read_text(encoding="utf-8"))
    lock = parse_lock(lock_text)
    d = root / "validation" / "supply_chain"
    licenses = json.loads((d / "licenses.json").read_text(encoding="utf-8"))["packages"]
    review = json.loads((d / "license_review.json").read_text(encoding="utf-8")).get("packages", {})
    recorded = {normalize(r["name"]): r["version"] for r in licenses}
    problems += [f"{p.name}=={p.version} is locked but has no license record" if n not in recorded else
                 f"{p.name}: the license record is for {recorded[n]}, the lock has {p.version}"
                 for n, p in sorted(lock.items()) if recorded.get(n) != p.version]
    problems += [f"{r['name']} has a license record but is not in the lock" for r in licenses if normalize(r["name"]) not in lock]
    problems += license_problems(licenses, review)
    notices = (root / "THIRD_PARTY_NOTICES.md").read_text(encoding="utf-8")
    problems += [f"THIRD_PARTY_NOTICES.md has no section for {r['name']} {r['version']}" for r in licenses
                 if f"### {r['name']} {r['version']}\n" not in notices]
    problems += sbom_problems(json.loads((d / "sbom.cdx.json").read_text(encoding="utf-8")), lock)
    scans = sorted(d.glob("vulnerability_scan_*.json"))
    if not scans:
        problems.append("no vulnerability scan is recorded (validation/supply_chain/vulnerability_scan_<date>.json)")
    else:                                                       # the newest one decides
        problems += scan_problems(json.loads(scans[-1].read_text(encoding="utf-8")), lock_text,
                                  json.loads((d / "advisory_review.json").read_text(encoding="utf-8")))
    return problems


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check")
    b = sub.add_parser("build")
    b.add_argument("wheelhouse", type=Path)
    args = ap.parse_args(argv)
    if args.cmd == "check":
        problems = check()
        print("\n".join(problems) if problems else "supply chain: the lock, licenses, notices, SBOM and vulnerability scan agree")
        return 1 if problems else 0
    review_doc = json.loads(REVIEW.read_text(encoding="utf-8"))
    licenses = records(LOCK.read_text(encoding="utf-8"), args.wheelhouse)
    LICENSES.write_text(licenses_json(licenses), encoding="utf-8")
    NOTICES.write_text(render_notices(licenses, review_doc.get("packages", {}), review_doc.get("reported_not_added", []), review_doc.get("optional_external_programs", [])),
                       encoding="utf-8")
    print(f"wrote {LICENSES.relative_to(ROOT)} and {NOTICES.relative_to(ROOT)}: {len(licenses)} packages")
    return 0


if __name__ == "__main__":
    sys.exit(main())
