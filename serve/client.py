# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A typed Python client for `genomelens serve`, standard library only, for this machine only (milestone C15, 2026-11-23).

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

Layer: L5 entry. It imports nothing from the product, so this one file can be handed to a partner. The server it talks to
(`serve/api.py`) answers at 127.0.0.1 and no other address; so does the client: it refuses any other host, ignores the proxy
settings of the environment, follows no redirect, and opens no connection but the one to the server.

    from serve.client import Client

    client = Client.from_runs_folder("~/genomelens-runs", port=8766)     # the key is read from the runs folder
    job = client.submit("/Users/me/genomes/synthetic.vcf.gz", label="pilot 1", key="pilot-1")   # queued at once
    record = client.run("/Users/me/genomes/synthetic.vcf.gz", key="pilot-1")   # submit, wait, return the record

`submit` returns at once with the job; the server runs one job at a time in the order submitted. `wait` holds until the job has
finished; `analysis` returns its version 2.0 partner record (`genomelens_partner_v2.0`), which holds the decisions the genome puts
in play, per-gene callability and the price basis, and never a genotype, a variant, an rsID, a file name or a path.
"""
from __future__ import annotations

import ipaddress
import json
import os
import socket
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any, TypedDict

DEFAULT_PORT = 8766
TOKEN_HEADER = "X-GenomeLens-Token"
TERMINAL_STATES = ("succeeded", "failed", "canceled", "interrupted")
_LOOPBACK_NAMES = ("127.0.0.1", "localhost", "::1")
_SLICE_SECONDS = 50.0                  # one long-polling request; the server holds a request for at most 55 seconds


class Job(TypedDict):
    """One job (`GET /v2/jobs/{id}`)."""
    id: str
    state: str                         # queued, running, succeeded, failed, canceled or interrupted
    created: str | None
    queued: str | None
    started: str | None
    finished: str | None
    label: str | None
    key: str | None
    position: int | None               # 1 is the next to run; None unless queued
    progress: dict[str, Any] | None    # the stage reached: {"stage", "of", "title"}
    error: str | None                  # one fixed sentence for a job that did not succeed
    analysis: str | None               # where the record is, once the job has succeeded


class Decision(TypedDict):
    """A clinical decision (`clinical_decisions`)."""
    decision: str
    mechanism: str
    economic_state: str                # evidence_qualified, conditional, scenario_only or unpriced
    beneficiary: str
    expected_present_value: float | None   # only with the state evidence_qualified; US dollars of the record's price year
    blocked_by: str | None
    unlocked_by: str | None


class CarrierDecision(TypedDict):
    """A carrier decision (`carrier_decisions`): the reproductive decision of one gene with a pathogenic copy."""
    decision: str
    carrier_state: str                 # carrier (one copy) or affected (two, or a compound state)
    mechanism: str
    economic_state: str
    beneficiary: str
    blocked_by: str
    unlocked_by: str | None


class PartnerRecord(TypedDict):
    """The version 2.0 partner record. `pathways` holds the pharmacogenomic decisions as version 1.1 did, with the fields of
    `econ/partner/genomelens_partner_v2.0.schema.json`; an empty list is never an all-clear."""
    schema_version: str
    analysis: dict[str, Any]
    pathways: list[dict[str, Any]]
    callability: dict[str, Any]
    price_basis: dict[str, Any]
    clinical_decisions: list[Decision]
    carrier_decisions: list[CarrierDecision]
    carrier_screen: dict[str, Any]


class Analysis(TypedDict):
    """A record with the job it came from (`GET /v2/analyses/{id}`): never the genome's file name or path."""
    run_id: str
    finished: str | None
    schema: str
    record: PartnerRecord


class ApiError(RuntimeError):
    """The server refused a request, or could not be reached."""

    def __init__(self, status: int, message: str):
        super().__init__(f"{status}: {message}" if status else message)
        self.status, self.message = status, message


class JobNotSucceeded(RuntimeError):
    """`run` found the job finished without a record; `job` says how it ended."""

    def __init__(self, job: Job):
        super().__init__(f"the job {job['id']} ended {job['state']}: {job.get('error') or 'no reason given'}")
        self.job = job


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):      # a local server never redirects; one that does is not trusted
        raise urllib.error.HTTPError(req.full_url, code, "redirects are not followed", headers, fp)


def _is_loopback(host: str) -> bool:
    """Whether `host` is this machine only: a loopback address, or a name every address of which is one."""
    try:
        return ipaddress.ip_address(host.strip("[]")).is_loopback
    except ValueError:
        pass
    if host.lower() not in _LOOPBACK_NAMES:
        return False
    try:
        found = {info[4][0] for info in socket.getaddrinfo(host, None)}
    except OSError:
        return False
    return bool(found) and all(ipaddress.ip_address(a.split("%")[0]).is_loopback for a in found)


class Client:
    """A connection to one `genomelens serve` on this machine."""

    def __init__(self, port: int = DEFAULT_PORT, token: str | None = None, *, host: str = "127.0.0.1", timeout: float = 60.0):
        if not _is_loopback(host):
            raise ValueError(f"{host!r} is not this machine: the GenomeLens API is local only, and so is this client")
        token = token or os.environ.get("GENOMELENS_API_KEY")
        if not token:
            raise ValueError("a key is needed: pass token=, set GENOMELENS_API_KEY, or use Client.from_runs_folder()")
        self.base = f"http://{'[::1]' if ':' in host else host}:{int(port)}"
        self._token, self._timeout = token, timeout
        self._opener = urllib.request.build_opener(urllib.request.ProxyHandler({}), _NoRedirect)    # never through a proxy

    @classmethod
    def from_runs_folder(cls, runs_folder: str | os.PathLike[str], port: int = DEFAULT_PORT, **kwargs: Any) -> Client:
        """A client whose key is the one the server keeps in its runs folder (`<folder>/web/.session-token`)."""
        path = Path(runs_folder).expanduser() / "web" / ".session-token"
        try:
            return cls(port, path.read_text().strip(), **kwargs)
        except OSError as e:
            raise ValueError(f"no key at {path}: is this the runs folder of a server that has run? ({e.strerror})") from None

    # ── the transport ────────────────────────────────────────────────────────

    def _call(self, method: str, path: str, body: Mapping[str, Any] | None = None, query: Mapping[str, Any] | None = None) -> Any:
        url = self.base + path + (f"?{urllib.parse.urlencode(query)}" if query else "")
        data = None if body is None else json.dumps(body).encode()
        request = urllib.request.Request(url, data=data, method=method, headers={
            TOKEN_HEADER: self._token, "Accept": "application/json", **({"Content-Type": "application/json"} if data else {})})
        timeout = self._timeout + (float(query["wait"]) if query and "wait" in query else 0.0)
        try:
            with self._opener.open(request, timeout=timeout) as response:
                return json.loads(response.read() or b"null")
        except urllib.error.HTTPError as e:
            try:
                message = json.loads(e.read()).get("error") or e.reason
            except (ValueError, AttributeError):
                message = e.reason
            raise ApiError(e.code, str(message)) from None
        except (urllib.error.URLError, OSError) as e:
            raise ApiError(0, f"cannot reach the server at {self.base}: {getattr(e, 'reason', e)}") from None

    # ── the API ───────────────────────────────────────────────────────────────

    def openapi(self) -> dict[str, Any]:
        """The server's own OpenAPI description."""
        return self._call("GET", "/v1/openapi.json")

    def schema(self) -> dict[str, Any]:
        """The JSON Schema of the version 2.0 partner contract."""
        return self._call("GET", "/v2/schema")

    def submit(self, genome: str | os.PathLike[str], *, files: Iterable[Mapping[str, str]] = (), options: Mapping[str, Any] | None = None,
               label: str | None = None, key: str | None = None) -> Job:
        """Queue one genome (the full path of its main file) and return its job at once. A second call with the same `key` returns
        the first job, so a call that timed out can be repeated without queueing the genome twice."""
        body: dict[str, Any] = {"genome": str(Path(genome).expanduser())}
        if files:
            body["files"] = [dict(f) for f in files]
        if options:
            body["options"] = dict(options)
        if label:
            body["label"] = label
        if key:
            body["key"] = key
        return self._call("POST", "/v2/jobs", body)

    def job(self, job_id: str, *, wait: float = 0.0) -> Job:
        """One job; with `wait` seconds (up to 55) the call is held until the job has finished."""
        return self._call("GET", f"/v2/jobs/{job_id}", query={"wait": wait} if wait else None)

    def jobs(self, state: str | None = None) -> list[Job]:
        """Every job, newest first, optionally only those in one state."""
        return self._call("GET", "/v2/jobs", query={"state": state} if state else None)["jobs"]

    def cancel(self, job_id: str) -> Job:
        """Cancel a queued or running job."""
        return self._call("DELETE", f"/v2/jobs/{job_id}")

    def wait(self, job_id: str, *, timeout: float = 3600.0) -> Job:
        """The job once it has finished. Raises TimeoutError when it has not within `timeout` seconds (the job goes on)."""
        deadline = time.monotonic() + timeout
        while True:
            job = self.job(job_id, wait=min(_SLICE_SECONDS, max(1.0, deadline - time.monotonic())))
            if job["state"] in TERMINAL_STATES:
                return job
            if time.monotonic() >= deadline:
                raise TimeoutError(f"the job {job_id} is {job['state']} after {timeout:g} seconds; it is still queued or running")

    def analysis(self, job_id: str) -> Analysis:
        """The version 2.0 record of a job that succeeded, with its run id and finish time. Raises ApiError (404) otherwise."""
        return self._call("GET", f"/v2/analyses/{job_id}")

    def analyses(self) -> list[Analysis]:
        """The records of every job that succeeded, newest first."""
        return self._call("GET", "/v2/analyses")["analyses"]

    def run(self, genome: str | os.PathLike[str], *, timeout: float = 3600.0, **submit: Any) -> PartnerRecord:
        """Submit a genome, wait for its job and return its record. Raises JobNotSucceeded when the job ends without one."""
        job = self.wait(self.submit(genome, **submit)["id"], timeout=timeout)
        if job["state"] != "succeeded" or not job["analysis"]:
            raise JobNotSucceeded(job)
        return self.analysis(job["id"])["record"]


__all__ = ["TERMINAL_STATES", "Analysis", "ApiError", "CarrierDecision", "Client", "Decision", "Job", "JobNotSucceeded", "PartnerRecord"]
