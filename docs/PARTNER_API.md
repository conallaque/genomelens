# The partner API, version 2

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

`genomelens serve` answers on this machine only, at `127.0.0.1`. Version 2 of its API (milestone C15, 2026-11-23) lets a program on this
machine queue a genome, come back for the result, and read it as a partner record that holds the decisions the genome puts in play.
Nothing leaves the machine: the server accepts no other address, and the Python client that comes with it refuses one.

("Version 2" here is the API's and the partner contract's own number, `genomelens_partner_v2.0`. It is not the GenomeLens release, which is also named v2.0 and has its own version, `2.0.0`.)

## Start it, and get the key

```text
python genomelens.py serve --runs-dir ~/genomelens-runs
GenomeLens API: http://127.0.0.1:8766/v1  (description: /v1/openapi.json)
  send the key in the X-GenomeLens-Token header: ...
```

Every request carries the key in the `X-GenomeLens-Token` header. The key is kept in the runs folder, so a restart does not change it,
and a request that comes from a web page is refused.

## Queue a genome and read its record

```python
from serve.client import Client

genome = "/full/path/of/the/main/file"                                  # a chip export, a VCF or a FASTQ read file
client = Client.from_runs_folder("~/genomelens-runs", port=8766)       # one file, standard library only
job = client.submit(genome, label="pilot 1", key="pilot-1")
print(job["state"], job["position"])                                    # queued 1, or running
job = client.wait(job["id"])                                            # holds until it is done
record = client.analysis(job["id"])["record"]                           # the version 2.0 partner record
```

`client.run(genome, key=...)` does the three steps and returns the record. The server runs one job at a time, in the order they were
queued; `position` says where a job stands (1 is next). A second `submit` with the same `key` returns the first job, so a call that
timed out can be repeated without queueing the genome twice. Without the client the same calls are plain HTTP and JSON:

| Request | What it does |
|---|---|
| `POST /v2/jobs` | Queue one genome. The body holds `genome` (the full path of the main file, used where it is and never copied), and optionally `files`, `options`, `label` and `key`. Answers 202 with the job, or 200 with the first job when the key was used before. |
| `GET /v2/jobs` | Every job, newest first; `?state=queued` keeps one state. |
| `GET /v2/jobs/{id}` | One job. `?wait=30` holds the request until the job finishes, for at most 55 seconds. |
| `DELETE /v2/jobs/{id}` | Cancel a queued or running job. |
| `GET /v2/analyses/{id}` | The job's version 2.0 record, only once the job succeeded and the record passes the contract. |
| `GET /v2/analyses` | The records of every job that succeeded, and the reason for each that has none. |
| `GET /v2/schema` | The JSON Schema of the version 2.0 record. |

A job is queued, running, or finished: `succeeded`, `failed`, `canceled` or `interrupted` (the server stopped while it waited or ran).
A job that did not succeed says so in one fixed sentence, and never in the log's words. A job and its record say nothing of the
genome's file name or path.

## The record

`genomelens_partner_v2.0` holds everything version 1.1 holds, and adds three things:

* `pathways`: the pharmacogenomic decisions the genome puts in play, each with its state, who it benefits, how well its genomic identity
  is established, and its figures (an expected present value, or what the decision would be worth if its trigger occurred, never
  both), as in version 1.1;
* `clinical_decisions`: the other clinical decisions the genome puts in play. A decision is in one list only, so a pharmacogenomic one
  is in `pathways` and not here. Each has a state (`evidence_qualified`, `conditional`, `scenario_only` or `unpriced`), who it
  benefits, and **a figure only when its state is `evidence_qualified`**. When it is `unpriced`, `blocked_by` says why in one of a fixed
  set of phrases and `unlocked_by` says what would change that;
* `carrier_decisions`: one per gene in which the genome carries a pathogenic copy: the reproductive decision it puts in play (testing
  the partner for a carrier, confirmatory testing and follow-up for two copies). They benefit a prospective child and carry no figure;
* `carrier_screen`: how much of the carrier panel the analysis could read.

**An empty list is never an all-clear.** It says that nothing was found in what could be read. `carrier_screen.panel_fraction_read` says
how much that was, and `callability` says the same for the pharmacogenomic genes. The record never holds a genotype, a variant, an rsID,
a file name, a local path, a parameter table or a per-gene call.

## Versions

The record is versioned in its own `schema_version`, and each version has a JSON Schema that is closed: a record holding a field its
version does not list is refused, so any new field comes with a new version. Version 2.0 is written beside the 1.1 record
(`partner_export_v2.json` beside `partner_export.json`), which is not changed, and `/v1/analyses` still serves 1.1. The pages
"The partner contract" and "Local API reference" are generated from the schemas and the server's own description, so they cannot differ
from them.

## Errors

A refused request answers with a JSON body `{"error": "..."}` and one of: 400 (the request cannot be done, and why: a path that is not a
file, an option the pipeline does not know, a key that is not valid), 401 (no key, or the wrong one), 403 (not this server's address, or
sent from a web page), 404 (no such job, or no record is served for it, with the reason), 405 (the route does not take that method).

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
