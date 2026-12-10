# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`GET /v1/openapi.json` is a valid OpenAPI 3.1 description (C7, checked 2026-11-23 against the official schema).

C7 built the description from the route table and tested that it matches the routes both ways, but could not check it
against the OpenAPI Initiative's own schema, which was not available offline. It was checked by hand on 2026-11-23 against
the published 3.1 schema (`https://spec.openapis.org/oas/3.1/schema/2022-10-07`, SHA-256 recorded in `build-notes/lane-c.md`):
valid, and six deliberately broken copies were each rejected. What is pinned here needs no download:

- every Schema Object in it (request bodies, parameters, response schemas) is valid JSON Schema 2020-12;
- the rules the 3.1 schema leaves to a reader hold: each operation id is unique, each path parameter is declared, required
  and used, each security scheme used is defined, and each operation has a success response;
- those checks reject broken copies (so they cannot pass by checking nothing).

With `GENOMELENS_OAS31_SCHEMA` naming a copy of the official schema (a file kept outside the repository; it is never
committed), the description is also validated against it.
"""
from __future__ import annotations

import copy
import json
import os
import re
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from serve import api


def _schema_objects(node, path=""):
    """Every Schema Object: the `schema` of a media type or parameter, and the ones inside it."""
    if isinstance(node, dict):
        for key, value in node.items():
            if key == "schema" and isinstance(value, dict | bool):
                yield f"{path}/{key}", value
            else:
                yield from _schema_objects(value, f"{path}/{key}")
    elif isinstance(node, list):
        for i, value in enumerate(node):
            yield from _schema_objects(value, f"{path}/{i}")


def _problems(doc: dict) -> list[str]:
    out, seen = [], {}
    defined = set((doc.get("components") or {}).get("securitySchemes") or {})
    for where, sub in _schema_objects(doc):
        try:
            Draft202012Validator.check_schema(sub)
        except Exception as e:                                                  # not valid JSON Schema 2020-12
            out.append(f"{where}: {getattr(e, 'message', e)}")
    for scheme in (s for req in doc.get("security", []) for s in req):
        if scheme not in defined:
            out.append(f"the document requires an undefined security scheme {scheme!r}")
    for path, item in (doc.get("paths") or {}).items():
        templated = set(re.findall(r"\{([^}]+)\}", path))
        for method, op in item.items():
            where = f"{method.upper()} {path}"
            if op.get("operationId") in seen:
                out.append(f"{where}: operationId {op['operationId']!r} repeats {seen[op['operationId']]}")
            seen[op.get("operationId")] = where
            params = [p for p in op.get("parameters", []) if p.get("in") == "path"]
            if {p["name"] for p in params} != templated:
                out.append(f"{where}: path parameters {sorted(p['name'] for p in params)} against {sorted(templated)}")
            out += [f"{where}: path parameter {p['name']!r} is not required" for p in params if p.get("required") is not True]
            out += [f"{where}: undefined security scheme {s!r}" for r in op.get("security", []) for s in r if s not in defined]
            if not {"200", "default"} & set(op.get("responses", {})):
                out.append(f"{where}: no success response")
    return out


def test_every_schema_object_and_every_rule_the_schema_leaves_to_a_reader_holds():
    doc = api.openapi()
    assert sum(1 for _ in _schema_objects(doc)) > 50                         # it really walked the description
    assert _problems(doc) == []


def test_those_checks_reject_a_broken_description():
    doc = api.openapi()
    paths = doc["paths"]
    first = next(iter(paths))
    breaks = {
        "an invalid Schema Object": lambda d: d["paths"]["/v1/setup/start"]["post"]["requestBody"]["content"][
            "application/json"]["schema"]["properties"]["options"].update(minItems="one"),
        "a repeated operation id": lambda d: d["paths"]["/v1/analyses"]["get"].update(operationId="list_runs"),
        "an optional path parameter": lambda d: d["paths"]["/v1/runs/{run_id}"]["get"]["parameters"][0].update(
            required=False),
        "an undeclared path parameter": lambda d: d["paths"]["/v1/runs/{run_id}"]["get"].update(parameters=[]),
        "an undefined security scheme": lambda d: d["paths"][first]["get" if "get" in paths[first] else "post"].update(
            security=[{"nowhere": []}]),
        "no success response": lambda d: d["paths"]["/v1/runs"]["get"]["responses"].pop("200"),
    }
    for name, apply in breaks.items():
        broken = copy.deepcopy(doc)
        apply(broken)
        assert _problems(broken), name


@pytest.mark.skipif(not os.environ.get("GENOMELENS_OAS31_SCHEMA"),
                    reason="set GENOMELENS_OAS31_SCHEMA to a copy of the official OpenAPI 3.1 schema to check against it")
def test_the_description_is_valid_against_the_official_openapi_3_1_schema():
    schema = json.loads(Path(os.environ["GENOMELENS_OAS31_SCHEMA"]).read_text(encoding="utf-8"))
    Draft202012Validator.check_schema(schema)
    validator = Draft202012Validator(schema)
    doc = api.openapi()
    assert [e.message for e in validator.iter_errors(doc)] == []
    broken = copy.deepcopy(doc)
    del broken["info"]["title"]                                              # the schema bites: a missing title is refused
    assert [e.message for e in validator.iter_errors(broken)]
