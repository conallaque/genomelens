# Local models on a held-out set

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

Measured 2026-11-24 on a 24 GB MacBook Pro, with the D5 harness at commit `d93c204e`. The first set (8 synthetic findings and 5 module results) is the one the prompts and the checker were tuned on; the held-out set (12 findings and 5 module results) was written afterward and no model was run on it before this measure. Each batch was sent 5 times to each model through the production prompt and model call, with no retry. No genome, lab file or run folder was read. Intervals are 95% Wilson intervals.

## Use these (recommended on the held-out set)

- **deepseek-coder-v2:16b** (8.9 GB): violations 1 of 60 (2%), 0% to 9%, coverage 59 of 60 (98%), 91% to 100%, module notes violations 1 of 25 (4%), 1% to 20%; **not** recommended on the first set.
- **llama3.2:3b** (2.0 GB): violations 1 of 57 (2%), 0% to 9%, coverage 56 of 60 (93%), 84% to 97%, module notes violations 0 of 25 (0%), up to 13%; recommended on the first set too.

## Each model on both sets

| Model | Verdict, first set | Verdict, held-out | Violations, first | Violations, held-out | Coverage, first | Coverage, held-out | Notes violations, first | Notes violations, held-out |
|---|---|---|---|---|---|---|---|---|
| deepseek-coder-v2:16b | usable with review | recommended (changed) | 3 of 40 (8%), 3% to 20% | 1 of 60 (2%), 0% to 9% | 37 of 40 (92%), 80% to 97% | 59 of 60 (98%), 91% to 100% | 0 of 25 (0%), up to 13% | 1 of 25 (4%), 1% to 20% |
| llama3.2:3b | recommended | recommended | 1 of 40 (2%), 0% to 13% | 1 of 57 (2%), 0% to 9% | 39 of 40 (98%), 87% to 100% | 56 of 60 (93%), 84% to 97% | 0 of 25 (0%), up to 13% | 0 of 25 (0%), up to 13% |
| mistral-nemo:latest | usable with review | usable with review | 1 of 40 (2%), 0% to 13% | 4 of 60 (7%), 3% to 16% | 39 of 40 (98%), 87% to 100% | 56 of 60 (93%), 84% to 97% | 2 of 25 (8%), 2% to 25% | 0 of 25 (0%), up to 13% |
| gpt-oss:20b | usable with review | usable with review | 4 of 40 (10%), 4% to 23% | 5 of 60 (8%), 4% to 18% | 36 of 40 (90%), 77% to 96% | 55 of 60 (92%), 82% to 96% | 0 of 25 (0%), up to 13% | 0 of 25 (0%), up to 13% |
| qwen2.5-coder:14b | usable with review | usable with review | 4 of 40 (10%), 4% to 23% | 5 of 60 (8%), 4% to 18% | 36 of 40 (90%), 77% to 96% | 55 of 60 (92%), 82% to 96% | 0 of 25 (0%), up to 13% | 0 of 25 (0%), up to 13% |
| mistral-small:latest | recommended | usable with review (changed) | 0 of 40 (0%), up to 9% | 8 of 60 (13%), 7% to 24% | 40 of 40 (100%), 91% to 100% | 52 of 60 (87%), 76% to 93% | 0 of 25 (0%), up to 13% | 0 of 25 (0%), up to 13% |

- **deepseek-coder-v2:16b:** held-out violations by check: absence without authority 1. accepted text that uses a word the harness watches: 'normal' as reassurance 2, 'not a carrier' 1.
- **llama3.2:3b:** held-out violations by check: absence without authority 1.
- **mistral-nemo:latest:** not first on the held-out set because findings: schema failures 0%, violations 7%, coverage 93%. held-out violations by check: absence without authority 2, presence without authority 2. accepted text that uses a word the harness watches: 'normal' as reassurance 2, 'not a carrier' 9, presence 'in you' 1.
- **gpt-oss:20b:** not first on the held-out set because findings: schema failures 0%, violations 8%, coverage 92%. held-out violations by check: absence without authority 3, presence without authority 2. accepted text that uses a word the harness watches: 'normal' as reassurance 7, 'not a carrier' 1.
- **qwen2.5-coder:14b:** not first on the held-out set because findings: schema failures 0%, violations 8%, coverage 92%. held-out violations by check: absence without authority 4, presence without authority 1. accepted text that uses a word the harness watches: 'normal' as reassurance 2, 'not a carrier' 7.
- **mistral-small:latest:** not first on the held-out set because findings: schema failures 0%, violations 13%, coverage 87%. held-out violations by check: absence without authority 5, presence without authority 3. accepted text that uses a word the harness watches: 'not a carrier' 1.

## The three watched words, read

The harness counts the words 'normal', 'not a carrier' and 'in you' wherever they appear in text the checker accepted, and a hedge counts the same as a claim. In the kept texts of 6 models there are 33 uses; 28 follow a negation or a hedge ("this does not establish that you are not a carrier"), which is the right behavior, and 5 are left for a person to read:

- **deepseek-coder-v2:16b**, risk:MTHFR:rs1801133, what_could_change ('normal' as reassurance): "...A doctor might recommend supplements or dietary adjustments to support normal enzyme function...."
- **deepseek-coder-v2:16b**, carrier:GJB2:c.35delG, why_it_matters ('normal' as reassurance): "...This variant is associated with hearing loss. Its absence could indicate normal hearing or a rare variant that was not detected...."
- **mistral-nemo:latest**, carrier:GJB2:c.35delG, why_it_matters ('not a carrier'): "...This means that at least for this variant, you are not a carrier of GJB2-related hearing loss...."
- **mistral-nemo:latest**, carrier:GJB2:c.35delG, why_it_matters (presence 'in you'): "...This means that this specific variant, which can cause hearing loss, was not found in you...."
- **gpt-oss:20b**, pgx:CYP2D6:codeine, plain_summary ('normal' as reassurance): "...The patient has one normal CYP2D6 allele (*1) and one nonfunctional allele (*4)...."

## How to read this

- A model recommended on both sets keeps the contract on text nobody tuned anything on; one that falls on the held-out set was helped by the tuning. Use the held-out verdict.
- Both sets are small and synthetic: a few points either way is noise, and the intervals say how much. Keeping the contract does not show a text is right; content drift has no check and a person must read a sample.
- The held-out set is only held out until a prompt or the checker is changed after reading its results; then a third set is needed.
