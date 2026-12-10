# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One-off codemod (restructure Phase 4b): split `report.assemble.build_html_report` into ordered steps.

Layer: outside the product (developer tooling). Kept in the repository so the split can be audited and reproduced.

`build_html_report` was one function of about 2,160 lines: about 830 lines that prepare each part of the page, then one
f-string of about 1,265 lines holding the whole document (950 of them CSS). After this codemod:

- the preparation is a list of step functions (`_BUILD_STEPS`), each holding one section of the old body verbatim (same
  statements, same indentation). As in the pipeline (Phase 3a), values one step produces and a later step reads
  travel through a context object: a step loads the names it needs at the top and saves the names later steps need at
  the bottom. A name is loaded only if an earlier step saved it, so reading a name never assigned still fails the same
  way;
- the CSS is a plain constant, `report/components/report_css.py`;
- the document f-string is cut, at line boundaries in its literal text, into one function per part of the page (head,
  header, table of contents, sections, methodology, footer). They are concatenated in the same order, so every
  interpolated value is evaluated in the same order as before.

    python -m tools.dev.split_report_builder --check    report steps, sizes, inputs and outputs; change nothing
    python -m tools.dev.split_report_builder --write    rewrite report/assemble.py and write the CSS module
"""
from __future__ import annotations

import argparse
import ast
import symtable
import textwrap
from pathlib import Path

from tools.dev.split_pipeline import names_used

ROOT = Path(__file__).resolve().parents[2]
TARGET = ROOT / "report" / "assemble.py"
CSS_MODULE = ROOT / "report" / "components" / "report_css.py"
FUNCTION = "build_html_report"

# (step name, the comment line that starts it -- None for the first, what the step prepares)
STEPS = [
    ("categories", None, "expand the category map; count risk, unreadable and clear variants"),
    ("category_sections", "# ── Category sections ──", "one section per category of variants"),
    ("apoe", "# ── APOE section ──", "the APOE section"),
    ("executive_summary", "# ── Executive summary ──", "the executive summary"),
    ("hero_banner", "# ── Recommendations section (with economics hero banner) ──",
     "the canonical economic set and the economics hero banner tiles"),
    ("recommendations", "# --- Gene/variant recommendation list (existing logic preserved) ---",
     "the gene and variant recommendation list; the confidence and number-needed-to-screen block"),
    ("nudges", "# --- Cost of Waiting nudge ---", "the cost-of-waiting and loss-framing notes"),
    ("family_cascade", "# --- Family cascade value ---", "the family cascade value block"),
    ("value_propositions", "# --- Employer / insurer value proposition ---",
     "employer and insurer value, retention and reanalysis value, competitive positioning"),
    ("toc", "# ── TOC nav ──", "the table of contents entries"),
    ("module_sections", "# ── Y-DNA section ──", "the haplogroup, interaction, professional, V3, V4 and V5 sections"),
    ("personal_mode", "# ── PERSONAL MODE: one qualified path, the others suppressed",
     "personal mode: the one qualified economics path; the independent renderers suppressed"),
    ("late_sections", "# ── V9/V10 sections ──", "the V9 and V10 sections"),
]
DOCUMENT_SEAM = "# ── Full HTML ──"

# (function name, the literal line that starts the piece -- None for the first, what it renders)
PIECES = [
    ("_document_head", None, "doctype, <head> and the stylesheet"),
    ("_page_header", '<header class="hdr">', "the page header and build provenance"),
    ("_table_of_contents", '<nav class="toc">', "the table of contents"),
    ("_report_sections", None, "every report section, in reading order"),          # starts right after </nav>
    ("_methodology", '<section class="meth-section" id="methodology">', "the methodology section"),
    ("_page_footer", '<footer class="ftr">', "the footer and the end of the document"),
]

CONTEXT_CLASS = '''

class ReportContext:
    """Values one report-building step produces and a later step reads (see `build_html_report`).

    Starts with the arguments of `build_html_report`. A step loads a name only if it is here, and reading a name no
    step saved raises `UnboundLocalError`, so a missing value fails the same way it did in the single function.
    """

    def __init__(self, arguments):
        self.__dict__.update(arguments)

    def __contains__(self, name):
        return name in self.__dict__

    def __getattr__(self, name):            # only called for a name no step saved
        raise UnboundLocalError(f"cannot access local variable {name!r} where it is not associated with a value")

    def save(self, scope, names):
        for name in names:
            if name in scope:
                setattr(self, name, scope[name])
'''


def wrap(text: str) -> str:
    return textwrap.fill(text, width=116, initial_indent="    ", subsequent_indent="        ",
                         break_on_hyphens=False) + "\n"


def function_scope(source: str):
    table = symtable.symtable(source, str(TARGET), "exec")
    return next(c for c in table.get_children() if c.get_name() == FUNCTION)


def nested_defs_stay_in_their_step(fn_node, groups):
    """A nested function used outside the step that defines it would close over the wrong variables: refuse."""
    for name, _, chunk in groups:
        defined = {n.name for top in chunk for n in ast.walk(top) if isinstance(n, ast.FunctionDef)}
        for other, _, ochunk in groups:
            if other == name:
                continue
            used = {n.id for top in ochunk for n in ast.walk(top) if isinstance(n, ast.Name)}
            if defined & used:
                raise SystemExit(f"nested function(s) {sorted(defined & used)} from step {name} are used in {other}")


def plan(source: str):
    lines = source.splitlines(keepends=True)
    tree = ast.parse(source)
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == FUNCTION)
    params = [a.arg for a in fn.args.args + fn.args.kwonlyargs]
    body = list(fn.body)

    def seam_line(text):
        hits = [i + 1 for i in range(fn.lineno, fn.end_lineno) if lines[i - 1].strip().startswith(text)]
        assert len(hits) == 1, (text, hits)
        return hits[0]

    starts = [seam_line(s) for _, s, _ in STEPS[1:]] + [seam_line(DOCUMENT_SEAM)]
    groups, idx = [], 0
    for k, (name, _, desc) in enumerate(STEPS):
        chunk = []
        while idx < len(body) and body[idx].lineno < starts[k]:
            chunk.append(body[idx]); idx += 1
        assert chunk, f"step {name} is empty"
        groups.append((name, desc, chunk))
    document = body[idx:]
    assert len(document) == 2 and isinstance(document[0], ast.Assign) and isinstance(document[1], ast.Return), \
        "expected the document to be `html = f\"\"\"...\"\"\"` then `return html`"
    nested_defs_stay_in_their_step(fn, groups)

    scope = function_scope(source)
    locals_ = {s.get_name() for s in scope.get_symbols() if s.is_local()}
    rw = [names_used(chunk, locals_) for _, _, chunk in groups]
    doc_reads, _ = names_used([document[0]], locals_)
    out = []
    for k, (name, desc, chunk) in enumerate(groups):
        reads, writes = rw[k]
        earlier = set(params).union(*(w for _, w in rw[:k]))
        later = set().union(*(r for r, _ in rw[k + 1:])) | doc_reads
        inputs = sorted((reads | writes) & earlier)
        outputs = sorted(writes & later)
        out.append((name, desc, chunk, inputs, outputs))
    return fn, params, out, document, doc_reads, locals_, lines


def split_document(source: str, assign: ast.Assign):
    """The document f-string, cut into pieces at line starts in its literal text."""
    seg = ast.get_source_segment(source, assign.value)
    prefix = seg[:seg.index('"""')]
    assert prefix in ("f", "F"), prefix
    inner = seg[len(prefix) + 3:-3]
    style_open, style_close = "<style>\n", "\n</style>"
    a, b = inner.index(style_open) + len(style_open), inner.index(style_close)
    css_source = inner[a:b]
    css_value = ast.literal_eval('"""' + css_source.replace("{{", "{").replace("}}", "}") + '"""')
    inner = inner[:a] + "{REPORT_CSS}" + inner[b:]
    cuts = [0]
    for name, marker, _ in PIECES[1:]:
        if marker is None:                                           # right after the table of contents
            pos = inner.index("</nav>\n", cuts[-1]) + len("</nav>\n")
        else:
            assert inner.count("\n" + marker) == 1, marker
            pos = inner.index("\n" + marker) + 1
        cuts.append(pos)
    cuts.append(len(inner))
    pieces = [inner[cuts[i]:cuts[i + 1]] for i in range(len(PIECES))]
    assert "".join(pieces) == inner
    return prefix, pieces, css_source, css_value


def piece_names(prefix, text, locals_):
    tree = ast.parse(prefix + '"""' + text + '"""', mode="eval")
    return sorted({n.id for n in ast.walk(tree) if isinstance(n, ast.Name) and n.id in locals_})


def render(source: str) -> tuple[str, str]:
    fn, params, steps, document, doc_reads, locals_, lines = plan(source)
    prefix, pieces, css_source, css_value = split_document(source, document[0])
    n = len(steps)
    out = []
    # keep comments between the signature and the first statement with the first step
    prev_end = fn.lineno + (fn.body[0].lineno - fn.lineno) - 1
    while lines[prev_end - 1].lstrip().startswith("#"):
        prev_end -= 1
    for k, (name, desc, chunk, inputs, outputs) in enumerate(steps, 1):
        seg = "".join(lines[prev_end:chunk[-1].end_lineno])
        prev_end = chunk[-1].end_lineno
        head = [f"def _step_{name}(ctx: ReportContext):\n",
                f'    """Step {k} of {n}: {desc}.\n\n',
                wrap("Reads: " + (", ".join(inputs) or "only the arguments of build_html_report") + "."),
                wrap("Writes: " + (", ".join(outputs) or "nothing later steps read") + "."),
                '    """\n']
        head += [f'    if "{v}" in ctx:\n        {v} = ctx.{v}\n' for v in inputs]
        tail = ["    ctx.save(locals(), (" + ", ".join(f'"{v}"' for v in outputs) + ",))\n"] if outputs else []
        out.append("".join(head) + seg + "".join(tail) + "\n\n")
    piece_fns, calls = [], []
    for (pname, _, pdesc), text in zip(PIECES, pieces):
        names = piece_names(prefix, text, locals_)
        if names:
            sig = "\n" + textwrap.fill("*, " + ", ".join(names) + ",", width=116, initial_indent="        ",
                                        subsequent_indent="        ", break_on_hyphens=False) + "\n"
        else:
            sig = ""
        piece_fns.append(f"def {pname}({sig}) -> str:\n    \"\"\"{pdesc[0].upper() + pdesc[1:]}.\"\"\"\n"
                         f"    return {prefix}\"\"\"{text}\"\"\"\n\n\n")
        calls.append(f"{pname}(" + ", ".join(f"{v}=ctx.{v}" for v in names) + ")")
    doc_inputs = sorted(doc_reads)
    call_text = "\n            + ".join(
        textwrap.fill(c, width=116, subsequent_indent="                ", break_on_hyphens=False) for c in calls)
    doc_step = (f"def _render_document(ctx: ReportContext) -> str:\n"
                '    """The whole HTML document: each part of the page, in order (the values are evaluated in the\n'
                '    order of the single template this replaced)."""\n'
                + "    return (" + call_text + ")\n\n\n")
    step_list = "".join(f"    _step_{name},\n" for name, *_ in steps)
    sig_src = "".join(lines[fn.lineno - 1:fn.body[0].lineno - 1])
    sig_src = sig_src[:sig_src.rindex(":") + 1] + "\n"   # the def line(s), without the leading comments of the body
    orchestrator = (sig_src
                    + '    """Assemble the main HTML report from the results of every module; return the document.\n\n'
                    "    The work is the ordered list of steps in `_BUILD_STEPS`, then `_render_document`. Each step prepares\n"
                    "    part of the page; its docstring lists what it reads from earlier steps and what it saves for later\n"
                    "    ones. Values travel between steps in a `ReportContext`, which starts with this function's arguments.\n"
                    '    """\n'
                    "    ctx = ReportContext(locals())\n"
                    "    for step in _BUILD_STEPS:\n"
                    "        step(ctx)\n"
                    "    return _render_document(ctx)\n")
    prefix_src = "".join(lines[:fn.lineno - 1])
    suffix = "".join(lines[fn.end_lineno:])
    import_css = "from report.components.report_css import REPORT_CSS\n"
    new = (prefix_src.rstrip("\n") + "\n" + import_css + CONTEXT_CLASS + "\n\n" + "".join(out)
           + "# The preparation, in order. Each step is a function above.\n"
           + "_BUILD_STEPS = (\n" + step_list + ")\n\n\n"
           + "".join(piece_fns) + doc_step + orchestrator + suffix)
    css_module = ('"""The stylesheet of the main HTML report (moved verbatim out of the document template in\n'
                  '`report/assemble.py`, restructure Phase 4b).\n\nLayer: L3 presentation.\n"""\n\n'
                  f'REPORT_CSS = """{css_source.replace("{{", "{").replace("}}", "}")}"""\n')
    ns = {}
    exec(compile(css_module, str(CSS_MODULE), "exec"), ns)
    assert ns["REPORT_CSS"] == css_value
    return new, css_module


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--write", action="store_true")
    g.add_argument("--out", type=Path, help="write the results into this folder instead (for review)")
    args = ap.parse_args(argv)
    source = TARGET.read_text(encoding="utf-8")
    fn, params, steps, document, doc_reads, locals_, _ = plan(source)
    for name, _, chunk, inputs, outputs in steps:
        size = chunk[-1].end_lineno - chunk[0].lineno + 1
        print(f"{name:20s} lines {chunk[0].lineno:>5}-{chunk[-1].end_lineno:<5} ({size:>3})  in {len(inputs):>3}  out {len(outputs):>3}")
    print(f"document reads {len(doc_reads)} names")
    if args.write or args.out:
        new, css = render(source)
        compile(new, str(TARGET), "exec")
        if args.out:
            args.out.mkdir(parents=True, exist_ok=True)
            (args.out / "assemble.py").write_text(new, encoding="utf-8")
            (args.out / "report_css.py").write_text(css, encoding="utf-8")
        else:
            TARGET.write_text(new, encoding="utf-8")
            CSS_MODULE.write_text(css, encoding="utf-8")
        print("written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
