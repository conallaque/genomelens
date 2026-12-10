# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The two reference pages the site generates from the code instead of copying from a document (milestone C14, 2026-11-23).

Layer: outside the product (developer tooling), standard library only. Both pages are functions of data the program already
holds, so they cannot drift from it: the local API's OpenAPI description (`serve.api.openapi()`, the table of routes the server
dispatches on) and the JSON Schema of each version of the partner contract (`econ/partner/*.schema.json`, the files the
validator's tests hold to the same answers as the code).

`api_page` and `contract_page` return Markdown text. They never read a file or call the network.
"""
from __future__ import annotations

import json
import re
from typing import Any

_HTTP = ("get", "put", "post", "delete", "patch", "head", "options")
_ERROR_STATUSES = ("400", "401", "403", "404", "405")


def _cell(text: Any) -> str:
    """Text for a table cell: one line, no pipes."""
    return " ".join(str(text).split()).replace("|", "\\|")


def _type_of(schema: dict[str, Any]) -> str:
    """A short type name for a (sub)schema: `string`, `array of pathway`, `number or null`, `one of: a, b`."""
    if "$ref" in schema:
        return f"`{schema['$ref'].rsplit('/', 1)[-1]}`"
    if "const" in schema:
        return f"`{schema['const']}`"
    if "enum" in schema:
        return "one of " + ", ".join(f"`{v}`" for v in schema["enum"])
    kind = schema.get("type")
    if isinstance(kind, list):
        return " or ".join(f"`{k}`" for k in kind)
    if kind == "array":
        return f"array of {_type_of(schema.get('items', {})) or 'values'}"
    return f"`{kind}`" if kind else ""


def _fields_table(schema: dict[str, Any]) -> list[str]:
    required = set(schema.get("required", []))
    rows = ["| Field | Required | Type | Meaning |", "|---|---|---|---|"]
    for name, sub in schema.get("properties", {}).items():
        extra = ""
        if "minimum" in sub or "maximum" in sub:
            extra = f" Between {sub.get('minimum', '-inf')} and {sub.get('maximum', 'inf')}."
        rows.append(f"| `{name}` | {'yes' if name in required else 'no'} | {_type_of(sub)} | {_cell(sub.get('description', ''))}{extra} |")
    return rows


def _rules(schema: dict[str, Any]) -> list[str]:
    """The conditional rules (if / then / else, not, maxItems) of a schema as one folded block of its own JSON."""
    keep = {k: schema[k] for k in ("if", "then", "else", "not", "allOf", "anyOf", "oneOf") if k in schema}
    if not keep:
        return []
    return ["", '??? note "Rules that depend on a value (the schema\'s own words)"', "",
            "    ```json", *("    " + line for line in json.dumps(keep, indent=2).splitlines()), "    ```"]


def contract_page(schemas: dict[str, dict[str, Any]], files: dict[str, str]) -> str:
    """The partner contract: one section per version, newest first. `files` maps a version to the schema file the site serves."""
    lines = ["# The partner contract", "",
             "The versioned, machine-readable record a partner receives for one genome. It is generated from the JSON Schema of each "
             "version this program reads, so the tables below are the contract itself and cannot differ from it. The contract is "
             "closed: a record holding a field its version does not list is refused, so every new field comes with a new version.", ""]
    for version in sorted(schemas, key=lambda v: [int(n) for n in re.findall(r"\d+", v)], reverse=True):
        schema = schemas[version]
        lines += [f"## {schema.get('title', version)}", "", _cell(schema.get("description", "")), "",
                  f"Schema file: [{files[version].rsplit('/', 1)[-1]}]({files[version]}) (JSON Schema, draft 2020-12).", "", "### Top level", "",
                  *_fields_table(schema), *_rules(schema)]
        for name, sub in schema.get("$defs", {}).items():
            lines += ["", f"### `{name}`", "", _cell(sub.get("description", "")), "", *_fields_table(sub), *_rules(sub)]
        lines.append("")
    return "\n".join(lines)


def _operation_lines(method: str, path: str, op: dict[str, Any]) -> list[str]:
    lines = [f"### `{method.upper()} {path}`", "", f"**{op.get('summary', '').rstrip('.')}.**" if op.get("summary") else "", ""]
    if op.get("description"):
        lines += [op["description"].strip(), ""]
    params = op.get("parameters", [])
    if params:
        lines += ["| Parameter | In | Required | Type | Meaning |", "|---|---|---|---|---|"]
        lines += [f"| `{p['name']}` | {p['in']} | {'yes' if p.get('required') else 'no'} | {_type_of(p.get('schema', {}))} | "
                  f"{_cell(p.get('description', ''))} |" for p in params]
        lines.append("")
    body = op.get("requestBody", {})
    for media, content in body.get("content", {}).items():
        lines.append(f"Request body (`{media}`){' - required' if body.get('required') else ''}:")
        schema = content.get("schema", {})
        lines += ["", *(_fields_table(schema) if schema.get("properties") else [f"{_type_of(schema)}"]), ""]
    ok = {s: r for s, r in op.get("responses", {}).items() if s not in _ERROR_STATUSES}
    lines += ["| Status | Meaning |", "|---|---|", *(f"| {s} | {_cell(r.get('description', ''))} |" for s, r in ok.items()), ""]
    return lines


def api_page(spec: dict[str, Any], openapi_file: str) -> str:
    """The local API reference from its OpenAPI description. `openapi_file` is where the site serves the JSON itself."""
    info = spec.get("info", {})
    server = (spec.get("servers") or [{}])[0]
    token = next(iter(spec.get("components", {}).get("securitySchemes", {}).values()), {})
    lines = [f"# {info.get('title', 'Local API')} reference", "",
             f"Version {info.get('version', '')}. Generated from the server's own OpenAPI {spec.get('openapi', '')} description, "
             f"which it also answers at `GET /v1/openapi.json`; this site serves the same file: [{openapi_file.rsplit('/', 1)[-1]}]({openapi_file}).", "",
             f"The server listens on this machine only (`{server.get('url', '')}`). Every call carries the session key in the "
             f"`{token.get('name', '')}` header.", "", "## Routes", "", "| Method | Path | What it does |", "|---|---|---|"]
    operations = [(m, p, op) for p, ops in spec.get("paths", {}).items() for m, op in ops.items() if m in _HTTP]
    lines += [f"| {m.upper()} | `{p}` | {_cell(op.get('summary', ''))} |" for m, p, op in operations]
    lines += ["", "## Errors", "", "Every route can answer with these, each with a JSON body `{\"error\": \"...\"}` saying why:", "",
              "| Status | Meaning |", "|---|---|"]
    seen: set[str] = set()
    for _, _, op in operations:
        for status in _ERROR_STATUSES:
            response = op.get("responses", {}).get(status)
            if response and status not in seen:
                seen.add(status)
                lines.append(f"| {status} | {_cell(response.get('description', ''))} |")
    lines += ["", "## Operations", ""]
    for method, path, op in operations:
        lines += _operation_lines(method, path, op)
    if info.get("description"):
        lines += ["## About this API", "", info["description"].strip(), ""]
    return "\n".join(lines)
