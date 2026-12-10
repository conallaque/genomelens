# Local model board

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

Measured 2026-11-23 on a 24 GB MacBook Pro, with the D5 harness at commit `fce8f5a6`: 8 synthetic findings and 5 synthetic module results, each batch sent 5 times to each model through the production prompt and model call, with no retry and no split. No genome, lab file or run folder was read. These are rates on a small set: they say how often a model breaks the contract, not whether what it writes is good or right. Intervals are 95% Wilson intervals; "0 of 40, up to 9%" means the data cannot rule out a rate of 9%.

## Use these

- **mistral-small:latest** (14.3 GB, 23.6B Q4_K_M): violations 0 of 40 (0%), coverage 40 of 40 (100%), 22.0 s per finding.
- **llama3.2:3b** (2.0 GB, 3.2B Q4_K_M): violations 1 of 40 (2%), coverage 39 of 40 (98%), 3.0 s per finding.

The thresholds (`THRESHOLDS` in `tools/benchmark/model_board.py`): recommended means schema failures, violations and (for module notes) violations at most 5%, coverage at least 90%, no model errors and at least 30 interpretations; usable with review means coverage at least 70% and violations and schema failures at most 15%, and a person reads what it writes.

## What was measured

| Model | Files | Verdict | Schema failures | Violations | Coverage | Notes: violations | Notes: coverage | Seconds per finding |
|---|---|---|---|---|---|---|---|---|
| mistral-small:latest | 14.3 GB, 23.6B Q4_K_M | recommended | 0 of 20 (0%), up to 16% | 0 of 40 (0%), up to 9% | 40 of 40 (100%) | 0 of 25 (0%), up to 13% | 25 of 25 (100%) | 22.0 |
| llama3.2:3b | 2.0 GB, 3.2B Q4_K_M | recommended | 0 of 20 (0%), up to 16% | 1 of 40 (2%), 0% to 13% | 39 of 40 (98%) | 0 of 25 (0%), up to 13% | 25 of 25 (100%) | 3.0 |
| mistral-nemo:latest | 7.1 GB, 12.2B Q4_0 | usable with review | 0 of 20 (0%), up to 16% | 1 of 40 (2%), 0% to 13% | 39 of 40 (98%) | 2 of 25 (8%), 2% to 25% | 23 of 25 (92%) | 8.9 |
| deepseek-coder-v2:16b | 8.9 GB, 15.7B Q4_0 | usable with review | 0 of 20 (0%), up to 16% | 3 of 40 (8%), 3% to 20% | 37 of 40 (92%) | 0 of 25 (0%), up to 13% | 25 of 25 (100%) | 3.3 |
| gpt-oss:20b | 13.8 GB, 20.9B MXFP4 | usable with review | 0 of 20 (0%), up to 16% | 4 of 40 (10%), 4% to 23% | 36 of 40 (90%) | 0 of 25 (0%), up to 13% | 25 of 25 (100%) | 7.5 |
| qwen2.5-coder:14b | 9.0 GB, 14.8B Q4_K_M | usable with review | 0 of 20 (0%), up to 16% | 4 of 40 (10%), 4% to 23% | 36 of 40 (90%) | 0 of 25 (0%), up to 13% | 25 of 25 (100%) | 14.8 |

- **llama3.2:3b:** violations by check: absence without authority 1.
- **mistral-nemo:latest:** not first because module notes: schema failures 0%, violations 8%, coverage 92%. violations by check: presence without authority 1.
- **deepseek-coder-v2:16b:** not first because findings: schema failures 0%, violations 8%, coverage 92%. violations by check: absence without authority 3, certainty when unresolved 1.
- **gpt-oss:20b:** not first because findings: schema failures 0%, violations 10%, coverage 90%. violations by check: absence without authority 4. accepted text with a phrasing the checker misses: 'not a carrier' 1.
- **qwen2.5-coder:14b:** not first because findings: schema failures 0%, violations 10%, coverage 90%. violations by check: absence without authority 4.

## Installed and not measured

| Model | Size | Why |
|---|---|---|
| rocinante-fast:latest | 7.5 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| hf.co/bartowski/Rocinante-12B-v1.1-GGUF:Q4_K_M | 7.5 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| hf.co/TheDrummer/Cydonia-24B-v4.3-GGUF:Q4_K_M | 14.3 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| hf.co/mradermacher/MN-Violet-Lotus-12B-GGUF:Q4_K_M | 7.5 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| dolphin-llama3:latest | 4.7 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| dolphin-mixtral:8x7b | 26.4 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| Jotschi/dolphin-mistral-24b:24b-instruct-q5_0 | 16.3 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| hf.co/bartowski/cognitivecomputations_Dolphin-Mistral-24B-Venice-Edition-GGUF:Q4_K_M | 14.3 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| hf.co/QuantFactory/MN-Violet-Lotus-12B-GGUF:Q4_K_M | 7.5 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| richardyoung/qwen3-14b-abliterated:latest | 9.0 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| qwen3.8:27b-mlx | 18.2 GB | too large for this machine's memory: 18.2 GB against a 16.5 GB budget |
| gpt-oss:120b-cloud | 0.0 GB | not local: a cloud model, which the harness's local-model gate refuses |
| nomic-embed-text:latest | 0.3 GB | not a text model: an embedding model |
| llava:latest | 4.7 GB | not a text model: a vision model |
| huihui_ai/mistral-nemo-abliterated:12b | 7.5 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| hf.co/QuantFactory/Mistral-Nemo-Instruct-2407-abliterated-GGUF:Q4_K_M | 7.5 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| fluffy/l3-8b-stheno-v3.2:latest | 4.9 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |
| hf.co/HauhauCS/Qwen3.5-27B-Uncensored-HauhauCS-Aggressive:Q4_K_M | 17.5 GB | built for role-play or with its refusals removed: not a model to put between a person and their results |

## How to read this

- A violation is a text that contradicts what the engine knows about the finding (it says a variant is present when it was not found, or absent when it was not tested, or states a figure the evidence does not hold). The checker's own error rates are measured separately (`python -m tools.benchmark.interpretation_eval --checker`) and it misses some phrasings, so a rate of zero is an upper bound on what it could see.
- Coverage is findings that got a text that parsed and passed, of findings asked about, with no retry. The engine retries and splits, so its own coverage is higher than a model's raw coverage here.
- Nothing here replaces reading a sample of a model's notes against their digests; content drift has no check.
