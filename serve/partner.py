# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The partner records of a runs folder: each run's `partner_export.json`, served only when it passes the contract.

Layer: L5 entry, beside `serve/api.py` (`/v1/analyses`) and `serve/batch.py` (`genomelens batch`), which share it.
Milestone C8 (2026-11-23).

A run's pipeline writes its partner record (`genomelens_partner_v1`, `econ/partner/partner_export.py`) beside its
reports, in the run's `output/` folder (stage 26). It is read back here and checked again with the contract's own
validator (`partner_export.validate`) before anything leaves this module: a record that fails is never served, and the
reason is given instead. Only a run that succeeded is read: a run that failed or was stopped may have written a record
before it stopped, but its outputs are not a finished analysis.

A record of an earlier version this build still reads (1.0) is served as it was written, under its own version, never
rewritten into the current one: `price_basis` was not promised then, and adding one would state a basis the run never
recorded. Each entry names the JSON Schema of its record's own version.

What goes with a record is the run's id, its finish time and, for a batch run, its batch and the label the manifest gave:
never the genome's file name or path. The contract itself holds no genotype, rsID or file name, and nothing here adds one.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from econ.partner import partner_export as px

#: The file a run's pipeline writes its partner record to (stage 26, `pipeline/stages/economic_outputs.py`), and, beside it, the
#: version 2.0 record (`/v2/analyses`, `genomelens_partner_v2.0`, milestone C15).
RECORD_NAME = "partner_export.json"
RECORD_NAME_V2 = "partner_export_v2.json"

#: The most a record file may hold. A record is a few kilobytes; a larger file is not one, and is not read.
MAX_RECORD_BYTES = 4 << 20


def schema_url(version: str) -> str:
    """Where `genomelens serve` answers with a version's JSON Schema."""
    return f"/v1/analyses/schemas/{version}"


def schemas() -> dict[str, str]:
    """Every contract version this build reads, with the address of its JSON Schema."""
    return {v: schema_url(v) for v in sorted(px.SUPPORTED_VERSIONS)}


def read_record(output: Path, name: str = RECORD_NAME) -> tuple[dict[str, Any] | None, str]:
    """The partner record in a run's output folder (`name`: the 1.x file, or the version 2.0 file), checked against the contract:
    (record, "") or (None, why none). The 2.0 file must hold a 2.0 record and the 1.x file never one."""
    path = output / name
    if path.is_symlink() or not path.is_file():
        return None, "the run wrote no partner record"
    if path.stat().st_size > MAX_RECORD_BYTES:
        return None, "the run's partner record file is too large to be one"
    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValueError):
        return None, "the run's partner record is not JSON"
    try:
        checked = px.validate(record)
    except px.PartnerExportError as e:
        return None, f"the run's partner record does not pass the contract ({e})"
    if (checked["schema_version"] == px.V2_VERSION) != (name == RECORD_NAME_V2):
        return None, f"the run's partner record is not the version {name} holds"
    return checked, ""


def run_record(run: dict[str, Any], output: Path, name: str = RECORD_NAME) -> tuple[dict[str, Any] | None, str]:
    """The partner record of a run (its `run.json` as `serve/runs.py` keeps it), only once the run has succeeded."""
    state = run.get("state")
    if state == "succeeded":
        return read_record(output, name)
    if state in ("draft", "queued", "running"):
        return None, "the run has not finished"
    code = run.get("exit_code")
    return None, f"the run did not finish ({state}{'' if code is None else f', exit code {code}'})"


def about(run: dict[str, Any]) -> dict[str, Any]:
    """What is said about a run beside its record: its id and finish time, and its batch and label when it has them."""
    out = {"run_id": run.get("id"), "finished": run.get("finished")}
    for key in ("batch", "label"):
        if run.get(key):
            out[key] = run[key]
    return out


def entry(run: dict[str, Any], record: dict[str, Any]) -> dict[str, Any]:
    """One analysis as `/v1/analyses` serves it: the run, the record, and where its version's JSON Schema is."""
    return {**about(run), "schema": schema_url(record["schema_version"]), "record": record}


__all__ = ["MAX_RECORD_BYTES", "RECORD_NAME", "RECORD_NAME_V2", "about", "entry", "read_record", "run_record", "schema_url", "schemas"]
