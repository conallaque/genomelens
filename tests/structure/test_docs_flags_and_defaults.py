# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The documents a reader follows name only flags, commands and defaults the code has (milestone C25, ledger E-401).

WHY. On 2026-11-25 a bare `python analyze.py FILE` asked the local Ollama for `qwen3:14b`: the parser's default was a
literal of its own, `docs/USAGE.md` called it "the default (~9 GB)", and the model the program's own comparison recommends
was a different one that the machine did have. Nothing set a sentence in a document beside the constant it describes, so the
sentence stayed true to no one, and a first run stopped at its first stage.

WHAT THIS CHECKS, in README.md, docs/USAGE.md, docs/LOCAL_WEB.md and every other document the documentation site is made
from (`tools/docs/pages.py`):

1. A command line that runs one of our programs names a file that exists, and every `--flag` on it is one that file
   defines (for `analyze`, the real parser, `cli.build_parser()`).
2. A `--flag` named in prose is defined by some file of ours, or is on the list of other programs' flags below.
3. A line that says what the default model is names the one the parser asks for, and `--help` names it too.
4. The defaults stated beside a flag (the ports, the report file, the signing identity, "off by default") are the code's.
   Each statement is one entry of CLAIMS, and an entry whose sentence is gone fails, so the list cannot rot quietly.
5. An environment variable named in a document is read by code.

WHEN IT FAILS, the message names the document, the line and what the code has. Fix the sentence, not this test. Add to
OTHER_PROGRAMS only a flag that belongs to a program that is not ours, and say whose.
"""
from __future__ import annotations

import argparse
import ast
import difflib
import re
import shlex
import subprocess
from collections.abc import Callable
from dataclasses import dataclass
from functools import cache
from pathlib import Path

import pytest

import genomelens
from core.module_source import real_source_file

ROOT = Path(__file__).resolve().parents[2]

FLAG = re.compile(r"(?<![\w-])(--[a-z][a-z0-9]*(?:-[a-z0-9]+)*)(?![\w-])")
QUOTED_FLAG = re.compile(r"""["'](--[a-z][a-z0-9]*(?:-[a-z0-9]+)*)["']""")
ENV_NAME = re.compile(r"\bGENOMELENS_[A-Z0-9_]+\b")

#: Flags that belong to programs that are not ours (pip, pytest, codesign, ...), where a document names them in prose.
#: A flag on a command line that starts with another program (`pip install --require-hashes`) is not looked at at all.
OTHER_PROGRAMS: dict[str, str] = {
    "--rpc": "llama.cpp's server",
    "--no-index": "pip",
    "--find-links": "pip",
    "--require-hashes": "pip",
    "--only-binary": "pip",
    "--without-pip": "venv",
    "--sign": "codesign",
    "--timestamp": "codesign",
    "--options": "codesign",
    "--keychain-profile": "xcrun notarytool",
    "--wait": "xcrun notarytool",
}

#: Programs a document runs with `python -m` that are not ours.
OTHER_MODULES = {"pip", "pytest", "venv", "build", "ruff", "mypy", "http", "json"}

#: What each `genomelens.py` command runs: "analyze" is the analysis parser (`cli.build_parser()`), a path is the file that
#: parses the command's arguments, a list is every file that does. `tools` takes none; `tool NAME` is `tools/NAME`.
COMMAND_TARGETS: dict[str, str | tuple[str, ...] | None] = {
    "analyze": "analyze",
    "setup": "setup.py",
    "web": "tools/run/web.py",
    "reanalyze": "risk/reanalysis.py",
    "serve": "serve/api.py",
    "batch": "serve/batch.py",
    "worker": ("analyze", "serve/worker.py"),
    "tools": None,
    "tool": None,
}


@dataclass(frozen=True)
class Finding:
    where: str
    what: str

    def __str__(self) -> str:
        return f"{self.where}: {self.what}"


# ── what the code has ─────────────────────────────────────────────────────────────────────────────────────────────

def read(rel: str) -> str:
    return (ROOT / rel).read_text(encoding="utf-8")


@cache
def code_files() -> tuple[str, ...]:
    """Every tracked Python and shell file that is not a test: the code a document can describe."""
    out = subprocess.run(["git", "ls-files", "-z", "--", "*.py", "*.sh"], cwd=ROOT, capture_output=True, check=True).stdout
    names = [n for n in out.decode().split("\0") if n and not n.startswith("tests/")]
    return tuple(sorted(names))


@cache
def code_text(rel: str) -> str:
    """A file's text, or, when the file is an alias left by a restructure move, the text of the module it stands for."""
    return real_source_file(ROOT / rel, ROOT).read_text(encoding="utf-8")


@cache
def all_flags() -> frozenset[str]:
    return frozenset(f for rel in code_files() for f in QUOTED_FLAG.findall(code_text(rel)))


@cache
def all_env_names() -> frozenset[str]:
    return frozenset(n for rel in code_files() for n in ENV_NAME.findall(code_text(rel)))


@cache
def analyze_parser():
    import cli
    return cli.build_parser()


def analyze_flags() -> frozenset[str]:
    return frozenset(s for a in analyze_parser()._actions for s in a.option_strings if s.startswith("--"))


def analyze_default(flag: str):
    return analyze_parser().get_default(flag.lstrip("-").replace("-", "_"))


def file_flags(rel: str) -> frozenset[str]:
    return frozenset(QUOTED_FLAG.findall(code_text(rel)))


def parser_default(rel: str, flag: str):
    """The default a file's `add_argument(flag, ...)` gives, read from the source (a named constant is looked up)."""
    tree = ast.parse(code_text(rel))
    constants = {t.id: n.value.value for n in tree.body if isinstance(n, ast.Assign) and isinstance(n.value, ast.Constant)
                 for t in n.targets if isinstance(t, ast.Name)}
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and getattr(node.func, "attr", "") == "add_argument":
            if flag not in [a.value for a in node.args if isinstance(a, ast.Constant)]:
                continue
            keywords = {k.arg: k.value for k in node.keywords}
            if "default" in keywords:
                value = keywords["default"]
                return constants[value.id] if isinstance(value, ast.Name) else ast.literal_eval(value)
            action = keywords.get("action")
            if isinstance(action, ast.Constant) and action.value in ("store_true", "store_false"):
                return action.value == "store_false"
            return None
    raise LookupError(f"{rel} has no add_argument({flag!r})")


# ── the documents ─────────────────────────────────────────────────────────────────────────────────────────────────

@cache
def sources() -> tuple[str, ...]:
    from tools.docs import pages
    named = {"README.md", "docs/USAGE.md", "docs/LOCAL_WEB.md"}
    return tuple(sorted(named | {p.source for p in pages.all_pages() if p.source}))


#: A line indented four spaces that starts a command: an indented code block, which some documents use instead of a fence.
INDENTED_COMMAND = re.compile(r"^ {4,}(?:\$ )?(?:python3? (?:-m \S+|\S+\.py)|genomelens\b|dna-analyze\b|(?:bash |sh )?\.?/?scripts/\S+)")


def scan(text: str) -> tuple[list[tuple[int, str]], list[tuple[int, str]]]:
    """A document's commands and its prose, each with the line it starts on.

    Commands: every line inside a code fence, every indented line that starts one, and every inline code span; a backslash
    continuation is joined to the line it continues. Prose: every other line, with its inline code spans taken out."""
    commands: list[tuple[int, str]] = []
    plain: list[tuple[int, str]] = []
    fenced, carry_line, carry = False, 0, ""
    for number, raw in enumerate(text.splitlines(), 1):
        if raw.lstrip().startswith("```"):
            fenced, carry = not fenced, ""
            continue
        if fenced or carry or INDENTED_COMMAND.match(raw):
            piece, line = raw.strip(), number
            if carry:
                piece, line = f"{carry} {piece}", carry_line
            if piece.endswith("\\"):
                carry_line, carry = line, piece[:-1].rstrip()
                continue
            carry = ""
            commands.append((line, piece))
        else:
            commands.extend((number, m.group(1).strip()) for m in re.finditer(r"`([^`]+)`", raw))
            plain.append((number, re.sub(r"`[^`]+`", " ", raw)))
    return commands, plain


def tokens_of(candidate: str) -> list[str]:
    candidate = re.sub(r"^\$\s+", "", candidate)
    try:
        tokens = shlex.split(candidate, comments=True)
    except ValueError:
        tokens = candidate.split()
    return [t for t in tokens if not re.fullmatch(r"[A-Z][A-Z0-9_]*=\S*", t)]


def flags_in(tokens: list[str]) -> list[str]:
    return [m.group(1) for t in tokens if (m := FLAG.match(t.strip("[]()")))]


def placeholder(text: str) -> bool:
    return "<" in text or "..." in text or text.startswith(("/", "~", "$", "."))


# ── resolving a command line to the file that parses it ──────────────────────────────────────────────────────────

Target = tuple[str, ...]   # ("analyze",) or ("file", relative path) or ("files", a, b)


def find_file(name: str) -> str | None:
    """A file a document names: by its path from the repository root, else by its name when only one file has it."""
    if name in code_files():
        return name
    same = [rel for rel in code_files() if Path(rel).name == name]
    return same[0] if len(same) == 1 else None


def module_file(module: str) -> str | None:
    base = module.replace(".", "/")
    return next((c for c in (f"{base}.py", f"{base}/__main__.py", f"{base}/__init__.py") if (ROOT / c).exists()), None)


def resolve(tokens: list[str]) -> tuple[str, Target | str | None]:
    """("ours", target), ("other", None) for a program that is not ours, or ("missing", what) for one we do not have."""
    head, rest = Path(tokens[0]).name, tokens[1:]
    if re.fullmatch(r"python3?(\.\d+)?", head):
        if not rest or (rest[0].startswith("-") and rest[0] != "-m"):
            return "other", None
        if rest[0] == "-m":
            if len(rest) < 2 or rest[1].split(".")[0] in OTHER_MODULES or placeholder(rest[1]):
                return "other", None
            found = module_file(rest[1])
            return ("ours", ("file", found)) if found else ("missing", f"runs `python -m {rest[1]}`, a module the repository does not have")
        return resolve_file(rest[0], rest[1:])
    if head == "genomelens":
        return resolve_command(rest)
    if head == "dna-analyze":
        return "ours", ("analyze",)
    if head in ("bash", "sh") and rest:
        return resolve_file(rest[0], rest[1:])
    if re.match(r"(\./)?scripts/", tokens[0]):
        return resolve_file(tokens[0], rest)
    if head.endswith((".py", ".sh")) and flags_in(rest):          # `build_app.py --identity`: a file named with its options
        return resolve_file(tokens[0], rest, strict=False)
    return "other", None                                             # a file named in passing (`pipeline.py`) is a reference


def resolve_file(name: str, args: list[str], strict: bool = True) -> tuple[str, Target | str | None]:
    """A file run by name. When `strict` (it follows `python` or `bash`), a file we do not have is a finding."""
    if placeholder(name) or not name.endswith((".py", ".sh")):
        return "other", None
    if name in ("genomelens.py", "./genomelens.py"):
        return resolve_command(args)
    if name in ("analyze.py", "./analyze.py"):
        return "ours", ("analyze",)
    found = find_file(name.removeprefix("./"))
    if found:
        return "ours", ("file", found)
    return ("missing", f"runs `{name}`, a file the repository does not have") if strict else ("other", None)


def resolve_command(args: list[str]) -> tuple[str, Target | str | None]:
    """`genomelens <command> ...` and `python genomelens.py <command> ...`."""
    if not args or args[0].startswith("-"):
        return "ours", ("files", "genomelens.py")
    command = args[0]
    if command not in genomelens.COMMANDS:
        return "missing", f"runs `genomelens {command}`, which genomelens.py does not have (it has {', '.join(genomelens.COMMANDS)})"
    if command == "tool":
        if len(args) < 2 or placeholder(args[1]):
            return "other", None
        found = module_file(f"tools.{args[1]}")
        return ("ours", ("file", found)) if found else ("missing", f"runs `genomelens tool {args[1]}`, and there is no tools/{args[1]}")
    target = COMMAND_TARGETS[command]
    if target is None:
        return "other", None
    return "ours", ("files", *([target] if isinstance(target, str) else target))


def flags_of(target: Target) -> frozenset[str]:
    kind, *names = target
    out: set[str] = set()
    for name in ["analyze"] if kind == "analyze" else names:
        out |= analyze_flags() if name == "analyze" else file_flags(name)
    return frozenset(out) | {"--help"}


# ── the checks, one document at a time ────────────────────────────────────────────────────────────────────────────

def default_model() -> str:
    import cli
    return cli.DEFAULT_OLLAMA_MODEL


MODEL = r"([a-z][a-z0-9_.-]*(?:/[A-Za-z0-9_.-]+)*:(?:\d[a-z0-9.]*|latest))"
#: The three ways a document says "this model is the default": `ollama pull X  # the default`, "`X` default", "default X".
MODEL_AS_DEFAULT = (re.compile(rf"ollama pull\s+{MODEL}[^\n]*\bdefault\b"),
                    re.compile(rf"{MODEL}`?\s+default\b"),
                    re.compile(rf"\bdefault(?: model)?(?: is|:)?\s+`?{MODEL}"))
OFF_BY_DEFAULT = re.compile(r"(--[a-z][a-z0-9-]*)`?[^.\n]{0,40}?\b(off|on) by default")


def unknown_flag(flag: str) -> bool:
    """A flag named on its own that no file of ours has and no other program owns."""
    return flag not in all_flags() and flag not in OTHER_PROGRAMS and flag != "--help"


def check_flags_and_commands(source: str, text: str) -> list[Finding]:
    found: list[Finding] = []
    commands, plain = scan(text)
    for number, command in commands:
        tokens = tokens_of(command)
        if not tokens:
            continue
        where = f"{source}:{number}"
        if tokens[0].lstrip("[").startswith("--"):                      # a flag named on its own, in code font
            found += [Finding(where, f"names `{f}`, which no file of ours defines{close(f, all_flags())}")
                      for f in flags_in(tokens) if unknown_flag(f)]
            continue
        kind, target = resolve(tokens)
        if kind == "missing":
            found.append(Finding(where, str(target)))
        elif kind == "ours" and isinstance(target, tuple):
            known = flags_of(target)
            home = "the analysis parser (cli.build_parser)" if target[0] == "analyze" else ", ".join(target[1:])
            found += [Finding(where, f"`{' '.join(tokens[:6])}` names `{f}`, which {home} does not define{close(f, known)}")
                      for f in flags_in(tokens) if f not in known]
    for number, line in plain:                                           # a flag in plain text
        found += [Finding(f"{source}:{number}", f"names `{f}`, which no file of ours defines{close(f, all_flags())}")
                  for f in flags_in(line.split()) if unknown_flag(f)]
    return found


def close(flag: str, known) -> str:
    near = difflib.get_close_matches(flag, sorted(known), n=2, cutoff=0.7)
    return f" (did you mean {' or '.join(f'`{n}`' for n in near)}?)" if near else ""


def check_default_model(source: str, text: str, default: str) -> list[Finding]:
    found = []
    for number, line in enumerate(text.splitlines(), 1):
        for pattern in MODEL_AS_DEFAULT:
            for m in pattern.finditer(line):
                name = m.group(1)
                if name != default and not re.search(r"\.(py|md|json|sh|toml|txt)$", name.split(":")[0]):
                    found.append(Finding(f"{source}:{number}", f"calls `{name}` the default model; the parser asks for `{default}` "
                                                              f"(cli.DEFAULT_OLLAMA_MODEL, which is core.privacy_mode.PERSONAL_DEFAULT_MODEL)"))
    return found


def check_on_off_by_default(source: str, text: str) -> list[Finding]:
    found = []
    for number, line in enumerate(text.splitlines(), 1):
        for m in OFF_BY_DEFAULT.finditer(line):
            flag, state = m.group(1), m.group(2)
            if flag not in analyze_flags():
                found.append(Finding(f"{source}:{number}", f"says `{flag}` is {state} by default, and the analysis parser has no such flag"))
            elif bool(analyze_default(flag)) != (state == "on"):
                found.append(Finding(f"{source}:{number}", f"says `{flag}` is {state} by default; the parser's default is {analyze_default(flag)!r}"))
    return found


def check_env_names(source: str, text: str) -> list[Finding]:
    return [Finding(f"{source}:{n}", f"names `{name}`, which no code reads")
            for n, line in enumerate(text.splitlines(), 1) for name in ENV_NAME.findall(line) if name not in all_env_names()]


def is_historical(text: str) -> bool:
    """A record of the program as it was on a past date (`<!-- historical-record -->` near the top) keeps the flags it names."""
    return any("<!-- historical-record -->" in line for line in text.splitlines()[:10])


def check_document(source: str, text: str) -> list[Finding]:
    if is_historical(text):
        return []
    return (check_flags_and_commands(source, text) + check_default_model(source, text, default_model())
            + check_on_off_by_default(source, text) + check_env_names(source, text))


#: "default 0.3", "default: UNKNOWN", "Defaults to X" in an option's help, or "On by default" / "Off by default".
HELP_DEFAULT = re.compile(r"\bdefaults?(?: to)?[:\s]\s*`?([A-Za-z0-9_.+:-]*[A-Za-z0-9])|\b(on|off) by default", re.I)


def check_help_defaults(parser: argparse.ArgumentParser, where: str = "--help") -> list[Finding]:
    """An option's help that states a default (and the option has one) says the value the parser has. A fallback worked out
    later, in words ("all but one core"), has no default to compare and is left to its own test."""
    found = []
    for action in parser._actions:
        if action.default is None or action.default is argparse.SUPPRESS:
            continue
        name = "/".join(action.option_strings) or action.dest
        for m in HELP_DEFAULT.finditer(" ".join((action.help or "").split())):
            stated, switch = m.group(1), m.group(2)
            if switch:
                ok = (switch.lower() == "on") == bool(action.default)
            elif isinstance(action.default, bool):
                continue
            elif isinstance(action.default, int | float):
                ok = stated.replace(",", "").lstrip("+") in {str(action.default), f"{float(action.default):g}"}
            else:
                ok = stated == str(action.default)
            if not ok:
                found.append(Finding(where, f"the help of {name} says the default is {stated or switch!r}; the parser's is {action.default!r}"))
    return found


# ── stated defaults that need the code's value looked up ──────────────────────────────────────────────────────────

@dataclass(frozen=True)
class Claim:
    source: str
    pattern: str                       # one group: the value the document states
    code_value: Callable[[], str]
    meaning: str


def _web_port() -> str:
    from tools.run import web
    return str(web.DEFAULT_PORT)


def _serve_port() -> str:
    from serve import api
    return str(api.DEFAULT_PORT)


def _report_name() -> str:
    """The file a run writes when `--output` is not given: the name the pipeline falls back to."""
    return re.search(r'else SCRIPT_DIR / "([^"]+)"', read("pipeline/stages/setup.py")).group(1)


def _report_name_in_help() -> str:
    return re.search(r"default: (\S+) in project directory", analyze_parser()._option_string_actions["--output"].help).group(1)


def _runner_caffeinate() -> str:
    """The options the run store puts on `caffeinate` when it starts a run (`serve/runs.py`)."""
    return re.search(r'\[caffeinate, "(-[a-z]+)"', read("serve/runs.py")).group(1)


def _script_caffeinate() -> str:
    return re.search(r"caffeinate (-[a-z]+)", read("scripts/run_personal.sh")).group(1)


WEB_PORT = Claim("docs/LOCAL_WEB.md", r"starts a page on this Mac, at `http://127\.0\.0\.1:(\d+)`", _web_port,
                 "the port `genomelens.py web` listens on")

CLAIMS: tuple[Claim, ...] = (
    WEB_PORT,
    Claim("docs/LOCAL_WEB.md", r"so `http://127\.0\.0\.1:(\d+)` opens directly", _web_port,
          "the port `genomelens.py web` listens on"),
    Claim("docs/LOCAL_WEB.md", r"genomelens\.py serve \[--port (\d+)\]", _serve_port, "the port `genomelens.py serve` listens on"),
    Claim("docs/USAGE.md", r"`--output` is the report FILE path \(default `([^`]+)` in the repository folder\)", _report_name,
          "the report file a run writes when --output is not given"),
    Claim("docs/USAGE.md", r"named by `--output` \(by default `([^`]+)` in the repository folder\)", _report_name,
          "the report file a run writes when --output is not given"),
    Claim("docs/USAGE.md", r"`--output` is the report FILE path \(default `([^`]+)` in the repository folder\)", _report_name_in_help,
          "the report file that `--help` says a run writes"),
    Claim("docs/DISTRIBUTION.md", r"build_app\.py --identity` already takes the identity; its default is the ad-hoc `([^`]+)`",
          lambda: parser_default("packaging/macos/build_app.py", "--identity"), "the signing identity build_app.py uses"),
    Claim("docs/LOCAL_WEB.md", r"Runs are started with `caffeinate (-[a-z]+)`", _runner_caffeinate,
          "the options the run store puts on caffeinate (serve/runs.py)"),
    Claim("docs/LOCAL_WEB.md", r"`scripts/run_personal\.sh` uses `caffeinate (-[a-z]+)`", _script_caffeinate,
          "the options scripts/run_personal.sh puts on caffeinate"),
)


def claim_findings(claim: Claim, text: str) -> list[Finding]:
    stated = re.findall(claim.pattern, text)
    where = f"{claim.source}"
    if not stated:
        return [Finding(where, f"no longer says what test_docs_flags_and_defaults.CLAIMS expects ({claim.meaning}): "
                               f"update the claim or restore the sentence; pattern {claim.pattern!r}")]
    have = claim.code_value()
    return [Finding(where, f"says {value!r} for {claim.meaning}; the code has {have!r}") for value in stated if value != have]


# ── the tests ─────────────────────────────────────────────────────────────────────────────────────────────────────

def test_every_document_names_only_flags_commands_and_defaults_the_code_has():
    findings = [f for source in sources() for f in check_document(source, read(source))]
    findings += [f for claim in CLAIMS for f in claim_findings(claim, read(claim.source))]
    assert not findings, f"{len(findings)} statement(s) in the documents that the code does not back:\n" + "\n".join(map(str, findings))


def test_the_help_of_every_analyze_option_states_the_default_it_has():
    findings = check_help_defaults(analyze_parser(), "analyze.py --help")
    assert not findings, "\n".join(map(str, findings))
    assert _report_name_in_help() == _report_name(), "the help's report file is not the one the pipeline falls back to"
    stated = [a for a in analyze_parser()._actions if a.default is not None and HELP_DEFAULT.search(a.help or "")]
    assert len(stated) >= 6, "the check found almost no stated defaults: its pattern no longer matches the help"


def test_the_genomelens_command_table_has_every_command():
    assert set(COMMAND_TARGETS) == set(genomelens.COMMANDS), "a genomelens.py command was added or removed: update COMMAND_TARGETS"
    for name, target in COMMAND_TARGETS.items():
        for rel in ((target,) if isinstance(target, str) else target or ()):
            assert rel == "analyze" or (ROOT / rel).exists(), f"{name}: {rel} does not exist"


def test_the_default_model_is_one_constant_and_the_help_says_it():
    import cli
    from core import ollama
    from core.privacy_mode import PERSONAL_DEFAULT_MODEL
    assert cli.DEFAULT_OLLAMA_MODEL == ollama.OLLAMA_MODEL == PERSONAL_DEFAULT_MODEL
    assert cli.build_parser().parse_args(["genome.txt"]).model == PERSONAL_DEFAULT_MODEL
    help_text = " ".join(analyze_parser()._option_string_actions["--model"].help.split())
    assert f"default: {PERSONAL_DEFAULT_MODEL}" in help_text
    assert "docs/evidence/LOCAL-MODEL-BOARD.md" in help_text and (ROOT / "docs/evidence/LOCAL-MODEL-BOARD.md").exists()
    assert "must already be installed" in help_text and "without --ai or --model needs no model" in help_text   # AI opt-in (E-985)


def test_a_bare_run_asks_the_daemon_for_the_default_model_and_proceeds_when_that_model_is_installed(monkeypatch):
    """E-401: with no `--model`, the run asked for a model of its own (`qwen3:14b`) that the daemon did not have, and stopped at its
    first stage. Here the daemon has exactly the personal default, and the run must get past the preflight to the input. Since E-985 the AI is
    opt-in, so the run that asks for the default model is `--ai` with no `--model`."""
    import sys

    import cli
    import pipeline
    from core import local_model_gate as gate
    from core.privacy_mode import PERSONAL_DEFAULT_MODEL

    class InputRead(Exception):
        pass

    def parse_input(*a, **k):
        raise InputRead

    modules = {pipeline, pipeline.common, *(sys.modules[s.__module__] for s in pipeline._STAGES)}
    lines: list[str] = []
    for module in modules:
        if hasattr(module, "parse_dna_file"):
            monkeypatch.setattr(module, "parse_dna_file", parse_input)
        if hasattr(module, "log"):
            monkeypatch.setattr(module, "log", lambda *a, **k: lines.append(" ".join(map(str, a))))
    installed = {"name": PERSONAL_DEFAULT_MODEL, "model": PERSONAL_DEFAULT_MODEL, "size": 2_019_393_189, "digest": "a" * 64,
                 "details": {"parameter_size": "3.2B", "quantization_level": "Q4_K_M"}}
    monkeypatch.setattr(gate, "daemon_tags", lambda *a, **k: [installed])
    with pytest.raises(InputRead):
        pipeline.run_pipeline(cli.build_parser().parse_args(["/nonexistent/genome.txt", "--ai"]))
    assert any("Local model verified" in ln and PERSONAL_DEFAULT_MODEL in ln for ln in lines), lines


# ── the checks must bite: each one, on text invented to break it ─────────────────────────────────────────────────

def _wrong_model() -> str:
    return "qwen3:14b" if default_model() != "qwen3:14b" else "llama3.2:3b"


@pytest.mark.parametrize(("text", "expect"), [
    ("```bash\npython analyze.py genome.txt --no-such-flag\n```", "--no-such-flag"),
    ("```bash\npython3 analyze.py genome.txt --no-ai \\\n    --also-not-a-flag\n```", "--also-not-a-flag"),
    ("Run `python genomelens.py web --not-a-web-flag`.", "--not-a-web-flag"),
    ("Run `python genomelens.py nosuchcommand`.", "nosuchcommand"),
    ("Run `python -m tools.nosuchtool --x`.", "tools.nosuchtool"),
    ("Run `python3 scripts/nosuch_script.sh`.", "nosuch_script.sh"),
    ("Pass `--frobnicate` to make it faster.", "--frobnicate"),
    ("Set `GENOMELENS_NO_SUCH_VARIABLE` first.", "GENOMELENS_NO_SUCH_VARIABLE"),
    ("    python3 -m tools.privacy_guard --no-such-option\n", "--no-such-option"),         # an indented code block, not a fence
    ("`--impute` is on by default.", "--impute"),                                          # it is off: --impute is a switch
])
def test_the_checks_notice_what_the_code_does_not_have(text, expect):
    findings = check_document("invented.md", text)
    assert any(expect in str(f) for f in findings), findings


def test_a_historical_record_keeps_the_flags_it_names():
    text = "# Old\n\n<!-- historical-record -->\n> Written on a past date.\n\n    python3 analyze.py x.txt --a-flag-removed-since\n"
    assert check_document("old.md", text) == []
    assert check_document("current.md", text.replace("<!-- historical-record -->", ""))


def test_the_checks_accept_what_the_code_has():
    text = ("```bash\npython analyze.py genome.txt --no-ai --output report.html\n"
            "python genomelens.py web --port 8800 --no-browser\npip install --require-hashes -r requirements.lock\n```\n"
            "Pass `--bloodwork` or `--no-ai`; `python -m pytest --ignore=tests/x` runs the tests; set `GENOMELENS_HOME`.\n"
            "`--impute` is off by default. A file named in passing, `value_of_information.py`, is not a command.\n")
    assert check_document("invented.md", text) == []


def test_the_default_model_check_catches_the_old_sentences_and_leaves_alternatives_alone():
    wrong = _wrong_model()
    for line in (f"ollama pull {wrong}   # the default (~9 GB)", f"- **AI:** Local Ollama runtime (`{wrong}` default; any chat model works)",
                 f"The default model is `{wrong}`."):
        assert check_default_model("invented.md", line, default_model()), line
    right = default_model()
    for line in (f"ollama pull {right}   # the default", f"ollama pull {wrong}   # a smaller alternative", f"--model {wrong}   # not the default"):
        assert not check_default_model("invented.md", line, right), line


def test_a_help_that_states_the_wrong_default_is_caught():
    parser = argparse.ArgumentParser()
    parser.add_argument("--rate", type=float, default=0.3, help="A rate (default 0.3).")
    parser.add_argument("--where", default="north", help="A place. Defaults to south.")
    parser.add_argument("--quiet", action="store_true", help="Say less. On by default.")
    parser.add_argument("--fast", action="store_true", help="Go fast. Off by default.")
    parser.add_argument("--size", default=None, help="Chosen later (default: all but one core).")
    said = [str(f) for f in check_help_defaults(parser)]
    assert len(said) == 2 and "--where" in said[0] and "--quiet" in said[1], said


def test_a_stated_default_that_the_code_does_not_have_is_caught():
    assert claim_findings(WEB_PORT, "starts a page on this Mac, at `http://127.0.0.1:9`.")           # a different value
    assert claim_findings(WEB_PORT, "this sentence is gone")                                         # the claim cannot rot quietly
    assert not claim_findings(WEB_PORT, f"starts a page on this Mac, at `http://127.0.0.1:{_web_port()}`.")
    assert check_on_off_by_default("invented.md", "`--no-ai` is off by default.") == []
    assert check_on_off_by_default("invented.md", "`--no-ai` is on by default.")
