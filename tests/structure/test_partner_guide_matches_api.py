# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The partner guide says what the local API and its client do, and each statement is one the code has (C25; the sibling of
`test_docs_flags_and_defaults.py`).

`docs/PARTNER_API.md` is what a partner reads, and `docs/LOCAL_WEB.md` names the version 1 routes. This pins what they state:

- the guide's table of version 2 requests is the server's version 2 route table (`serve.api.ROUTES`), both ways;
- every route either document names is a route of the server (`POST .../start` is a route that ends so);
- the port, the banner the server prints, the key header, the longest wait, the job states and the error codes the guide
  gives are the server's;
- the calls in its Python example are calls of `serve.client.Client`, with parameters they have;
- the record fields and states it names are in the version 2.0 JSON Schema, and the files and pages it names exist.

`problems()` returns what is wrong, so the checks can be run on a guide that has been broken on purpose: each of them must
notice.
"""
from __future__ import annotations

import ast
import inspect
import json
import re
import subprocess
from pathlib import Path

import pytest

from serve import api, client, jobs

ROOT = Path(__file__).resolve().parents[2]
GUIDE = (ROOT / "docs" / "PARTNER_API.md").read_text(encoding="utf-8")
WEB = (ROOT / "docs" / "LOCAL_WEB.md").read_text(encoding="utf-8")
SCHEMA = json.loads((ROOT / "econ" / "partner" / "genomelens_partner_v2.0.schema.json").read_text(encoding="utf-8"))
METHODS = "GET|POST|DELETE|PUT|PATCH"


def shape(path: str) -> str:
    """A path without its parameter names: `{id}` in the guide and `{job_id}` in the route table are the same place."""
    return re.sub(r"\{[^}]*\}", "{}", path.rstrip(".,;"))


def schema_names(node, found: set[str] | None = None) -> set[str]:
    """Every property name, definition name and fixed string value (an enum member or a const) in a JSON Schema."""
    found = set() if found is None else found
    if isinstance(node, dict):
        for key, value in node.items():
            if key in ("properties", "$defs") and isinstance(value, dict):
                found.update(value)
            elif key == "enum" and isinstance(value, list):
                found.update(v for v in value if isinstance(v, str))
            elif key == "const" and isinstance(value, str):
                found.add(value)
            schema_names(value, found)
    elif isinstance(node, list):
        for value in node:
            schema_names(value, found)
    return found


def written_by_code(name: str) -> bool:
    out = subprocess.run(["git", "grep", "-l", "-F", name, "--", "*.py", ":!tests"], cwd=ROOT, capture_output=True, text=True)
    return bool(out.stdout.strip())


def problems(guide: str, web: str) -> list[str]:
    found: list[str] = []
    server = {(r.method, shape(r.path)) for r in api.ROUTES}
    server_v2 = {route for route in server if route[1].startswith("/v2/")}

    # 1. the table of version 2 requests, both ways
    rows = {(m, shape(p)) for m, p in re.findall(rf"^\| `({METHODS}) (/v2/[^`?]*)(?:\?[^`]*)?` \|", guide, re.M)}
    for method, path in sorted(rows - server_v2):
        found.append(f"the guide's table has {method} {path}, which the server does not answer")
    for method, path in sorted(server_v2 - rows):
        found.append(f"the server answers {method} {path}, which the guide's table does not list")

    # 2. every route either document names
    for name, text in (("docs/PARTNER_API.md", guide), ("docs/LOCAL_WEB.md", web)):
        for method, path in re.findall(rf"\b({METHODS}) `?(/v[12]/[^\s`),;]+)", text):
            if (method, shape(path)) not in server:
                found.append(f"{name} names {method} {path}, which the server does not answer")
        for method, tail in re.findall(rf"\b({METHODS}) `?\.\.\.(/[^\s`),;]+)", text):
            if not any(m == method and p.endswith(shape(tail)) for m, p in server):
                found.append(f"{name} names {method} ...{tail}, which no route of the server ends with")
        for path in re.findall(r"(?<![\w./])(/v[12]/[A-Za-z0-9_{}./-]*[A-Za-z0-9_}])", text):
            if not any(p == shape(path) or p.startswith(shape(path) + "/") for _, p in server):
                found.append(f"{name} names the path {path}, which is no route of the server or the start of one")

    # 3. the port, the banner, the key header
    for port in sorted(set(re.findall(r"127\.0\.0\.1:(\d+)", guide)) - {str(api.DEFAULT_PORT)}):
        found.append(f"the guide gives port {port}; the server's default is {api.DEFAULT_PORT}")
    for port in sorted(set(re.findall(r"port=(\d+)", guide)) - {str(api.DEFAULT_PORT)}):
        found.append(f"the guide's example gives port={port}; the default is {api.DEFAULT_PORT}")
    if client.DEFAULT_PORT != api.DEFAULT_PORT:
        found.append(f"the client's default port is {client.DEFAULT_PORT}, the server's is {api.DEFAULT_PORT}")
    banner = re.search(r'print\(f"(GenomeLens API: [^"\\]+)', inspect.getsource(api)).group(1)
    banner = banner.replace("{HOST}", api.HOST).replace("{port}", str(api.DEFAULT_PORT))
    if banner not in guide:
        found.append(f"the guide does not show the line the server prints: {banner!r}")
    if api.TOKEN_HEADER not in guide:
        found.append(f"the guide does not name the key header {api.TOKEN_HEADER}")

    # 4. the longest wait and the job states
    longest = re.search(r"at most (\d+) seconds", guide)
    if not longest or int(longest.group(1)) != int(jobs.MAX_WAIT_SECONDS):
        found.append(f"the guide's longest wait is {longest and longest.group(1)}; the server's is {jobs.MAX_WAIT_SECONDS:g}")
    found += [f"the guide asks for ?wait={s}, more than the longest wait" for s in re.findall(r"\?wait=(\d+)", guide)
              if int(s) > jobs.MAX_WAIT_SECONDS]
    sentence = re.search(r"A job is queued, running, or finished: ([^.(]+)", guide)
    stated = set(re.findall(r"`(\w+)`", sentence.group(1))) if sentence else set()
    if stated != set(jobs.TERMINAL):
        found.append(f"the guide's finished states are {sorted(stated)}; the server's are {sorted(jobs.TERMINAL)}")
    found += [f"the guide filters on ?state={s}, which is no job state" for s in re.findall(r"\?state=(\w+)", guide)
              if s not in jobs.STATES]

    # 5. the error codes, and the two success codes of a new job
    section = guide.split("## Errors", 1)[1] if "## Errors" in guide else ""
    sent = {c for c in re.findall(r"\b_(?:error|json)\((\d{3})", inspect.getsource(api)) if int(c) >= 400}
    listed = set(re.findall(r"\b([45]\d\d)\b", section))
    if listed != sent:
        found.append(f"the guide lists the error codes {sorted(listed)}; the server sends {sorted(sent)}")
    if "Answers 202" not in guide or "_json(202" not in inspect.getsource(api):
        found.append("the guide's 202 for a queued job is not one the server sends")

    # 6. the calls in the example, and the words it uses for what they return
    example = re.search(r"```python\n(.*?)```", guide, re.S)
    calls = [n for n in ast.walk(ast.parse(example.group(1) if example else "")) if isinstance(n, ast.Call)
             and isinstance(n.func, ast.Attribute) and isinstance(n.func.value, ast.Name) and n.func.value.id in ("client", "Client")]
    if len(calls) < 4:
        found.append("the guide's Python example makes fewer than four calls of the client")
    for call in calls:
        method = getattr(client.Client, call.func.attr, None)
        if method is None:
            found.append(f"the guide calls Client.{call.func.attr}(), which the client does not have")
            continue
        params = inspect.signature(method).parameters
        takes_any = any(p.kind is p.VAR_KEYWORD for p in params.values())
        found += [f"the guide calls {call.func.attr}({k.arg}=...), which takes no such parameter"
                  for k in call.keywords if k.arg not in params and not takes_any]
    found += [f"the guide names client.{n}(), which the client does not have" for n in re.findall(r"`client\.(\w+)\(", guide)
              if not hasattr(client.Client, n)]
    found += [f"the guide reads job[{k!r}], which a job does not have" for k in re.findall(r'job\["(\w+)"\]', guide)
              if k not in client.Job.__annotations__]
    found += [f"the guide reads ['{k}'] of an analysis, which it does not have" for k in re.findall(r'analysis\([^)]*\)\["(\w+)"\]', guide)
              if k not in client.Analysis.__annotations__]

    # 7. the record: its name, its fields and its states are the 2.0 schema's
    record = guide.split("## The record", 1)[1].split("## Versions", 1)[0] if "## The record" in guide else ""
    names = schema_names(SCHEMA) | {SCHEMA["title"]}
    for token in sorted(set(re.findall(r"`([a-z][a-z0-9_.]*)`", record))):
        if token not in names and not all(piece in names for piece in token.split(".")):
            found.append(f"the guide's record section names `{token}`, which the version 2.0 schema does not have")

    # 8. the files and the pages it names
    for name in sorted(set(re.findall(r"`(partner_export[\w.]*\.json)`", guide))):
        if not written_by_code(name):
            found.append(f"the guide names {name}, which no code writes")
    from tools.docs import pages
    titles = {p.title for p in pages.all_pages()}
    quoted = re.search(r'The pages\s+"([^"]+)" and "([^"]+)" are generated', guide)
    if not quoted:
        found.append("the guide no longer names its two generated pages in the words this check reads")
    found += [f'the guide names the page "{title}", which the documentation site does not have'
              for title in (quoted.groups() if quoted else ()) if title not in titles]
    return found


def test_the_partner_guide_and_the_local_web_page_state_what_the_server_and_the_client_do():
    assert not problems(GUIDE, WEB), "\n".join(problems(GUIDE, WEB))


@pytest.mark.parametrize(("old", "new", "expect"), [
    ("| `GET /v2/schema` |", "| `GET /v2/schemas` |", "/v2/schema"),
    ("| `DELETE /v2/jobs/{id}` |", "| `PUT /v2/jobs/{id}` |", "PUT /v2/jobs"),
    ("http://127.0.0.1:8766/v1", "http://127.0.0.1:8767/v1", "8767"),
    ("for at most 55 seconds", "for at most 60 seconds", "longest wait"),
    ("`canceled` or `interrupted`", "`canceled` or `abandoned`", "finished states"),
    ("403 (not this server's address", "402 (not this server's address", "error codes"),
    ("client.wait(job[\"id\"])", "client.await_job(job[\"id\"])", "await_job"),
    ("client.submit(genome, label=\"pilot 1\", key=\"pilot-1\")", "client.submit(genome, title=\"pilot 1\", key=\"pilot-1\")", "title"),
    ("`unlocked_by`", "`unblocked_by`", "unblocked_by"),
    ("`partner_export_v2.json` beside", "`partner_export_v3.json` beside", "partner_export_v3.json"),
    ("X-GenomeLens-Token", "X-Token", "key header"),                                         # named twice: both are changed
    ("GenomeLens API: http://127.0.0.1:8766/v1  (description", "GenomeLens API: http://127.0.0.1:8766/v1 (description", "line the server prints"),
])
def test_each_check_notices_a_guide_broken_on_purpose(old, new, expect):
    assert old in GUIDE, f"the guide no longer holds {old!r}; update this test with it"
    broken = problems(GUIDE.replace(old, new), WEB)
    assert any(expect in line for line in broken), broken


def test_a_route_named_in_the_local_web_page_that_the_server_lacks_is_noticed():
    web = WEB.replace("`POST /v1/runs/{id}/inputs`", "`POST /v1/runs/{id}/uploads`")
    assert any("/uploads" in line for line in problems(GUIDE, web))
    web = WEB.replace("`POST .../cancel`", "`POST .../abort`")
    assert any("abort" in line for line in problems(GUIDE, web))
