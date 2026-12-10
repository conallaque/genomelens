# Which mortality dataset should the engine trust?

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-15. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

## Recommendation

```
TEMPORARILY_KEEP_2015_PENDING_ENGINE_VALIDATION
then PROMOTE_SSA_2023_QX
```

Not `KEEP_2015_MX`, because the incumbent can never pass external
validation. Not an immediate promotion either, because the last
promotion condition — engine compatibility — is genuinely unmet: the
canonical `run_markov` consumes `m_x` as a rate, and handing it `q_x`
would silently apply `1 − exp(−q)` to a number that is already a
probability, understating mortality and lengthening life. That is the
exact error the semantics layer exists to prevent, and it must be
closed by an explicit measure-aware path, not by swapping a file.

## The two candidates against the promotion rule

| condition | 2015 HMD `m_x` | SSA 2023 `q_x` |
|---|---|---|
| provenance verified | ✅ secondary | ✅ primary |
| semantics verified | ✅ via method reference | ✅ from the source's own footnote |
| checksum pinned | ✅ | ✅ |
| age/sex coverage | ✅ 0–110 | ✅ 0–119 |
| **external `e_x` validation** | ❌ **impossible — no `e_x` column** | ✅ max err 0.005 y over all 240 rows |
| engine compatibility | ✅ wired and tested | ❌ not yet |
| license | ❌ `UNRESOLVED` (HMD redistribution) | ⚠️ US Gov work *inferred* |
| population | `US_RESIDENT_POPULATION_HMD_2015` | `US_SSA_AREA_POPULATION_2023` |

Neither meets all six today. They fail on **different** conditions, and
only one of those failures is fixable: engine compatibility is work,
whereas a missing `e_x` column is permanent.

## Cross-comparison, and a counter-intuitive result

2015 `m_x` transformed to an implied annual probability via
`1 − exp(−m_x)`, against SSA 2023 `q_x`. Different year, different
population basis, different methodology — this is a magnitude check,
not an expectation of agreement.

| age | sex | 2015 implied q | 2023 SSA q | rel diff |
|---|---|---|---|---|
| 20 | Male | 0.001118 | 0.001235 | +10.4% |
| 40 | Male | 0.002182 | 0.003115 | **+42.8%** |
| 60 | Male | 0.011372 | 0.011337 | −0.3% |
| 80 | Male | 0.056043 | 0.055633 | −0.7% |
| 100 | Male | 0.341673 | 0.366568 | +7.3% |
| 40 | Female | 0.001314 | 0.001643 | +25.0% |
| 80 | Female | 0.041146 | 0.041183 | +0.1% |

Undiscounted remaining life expectancy:

| age | sex | 2015 | 2023 | diff |
|---|---|---|---|---|
| 40 | Male | 38.90 | 38.59 | −0.32 |
| 60 | Male | 21.90 | 21.79 | −0.11 |
| 80 | Male | 8.68 | 8.50 | −0.18 |
| 40 | Female | 42.79 | 42.64 | −0.15 |
| 80 | Female | 10.02 | 9.82 | −0.20 |

### Does vintage move ΔLY?

Synthetic intervention, 10% lower hazard at every age from the start
age:

| age | sex | ΔLY 2015 | ΔLY 2023 | rel diff |
|---|---|---|---|---|
| 40 | Male | 1.1444 | 1.1398 | **−0.4%** |
| 60 | Male | 0.9438 | 0.9225 | −2.3% |
| 80 | Male | 0.5946 | 0.5675 | −4.5% |
| 40 | Female | 1.0621 | 1.0438 | −1.7% |
| 80 | Female | 0.6206 | 0.5993 | −3.4% |

**At age 40 male the two tables disagree by 42.8% on `q_x` and by only
0.4% on ΔLY.** ΔLY is a difference of two integrals over the same
baseline, so most of the baseline cancels. The practical consequence
is that the mortality-vintage question is **urgent for absolute
life-expectancy reporting and nearly immaterial for incremental
comparison** — which is why the promotion can be sequenced carefully
rather than rushed.

## A defect found in the integration, not in the data

Item-22 check: run the validation against a simple direct survival sum
as well as the engine's own method, and investigate if the
sophisticated one is worse. It is.

`econ/engine.py::simpson_weights` returns, for n = 10:

```
[1/3, 2/3, 4/3, 2/3, 4/3, 2/3, 4/3, 2/3, 4/3, 2/3, 1/3]   sum = 9.3333
```

Composite Simpson's 1/3 over n even intervals with h = 1 requires
`1/3, 4/3, 2/3, 4/3, …, 4/3, 1/3`, which sums to exactly **n**. The
implemented interior weights are **one position out of phase**, so the
vector sums to `n − 2/3` for every even n. A weight vector that does
not sum to the interval length is not a quadrature rule for that
interval.

Measured against the trapezoidal convention that reproduces published
`e_x` to 0.005 years:

| quantity | effect |
|---|---|
| absolute life-years | **−0.34 y**, near-constant across ages 40/60/80 and both sexes (~0.9%) |
| ΔLY | **−0.3% to −1.3%** — largely cancels, both arms share the weights |

The near-constant offset is the signature of a boundary-weight error
rather than an accumulating one.

**Not fixed in this phase, deliberately.** The weights are pinned
against an external replication repository and reach rendered output,
so correcting them moves published numbers and is a decision with its
own review, not a patch. Recorded as executable findings in
`tests/survival/test_integration_convention.py`, which asserts the
current behavior so that a correction becomes visible rather than
silent.

## Roles as assigned

| dataset | role |
|---|---|
| `hmd_usa_mx_2015_via_darth` | `CURRENT_PRODUCTION_PENDING_AUDIT` |
| `ssa_period_life_table_2023_TR2026` | `VALIDATION_REFERENCE` |

Registered in `econ/lifetime/dataset_registry.py`, which raises if ever
more than one dataset holds a production role. `MortalityDataPolicy`
replaces the earlier boolean: `PRODUCTION` may not be served a
validation reference, and no policy permits a fallback.

## Fallbacks removed

| defect | before | now |
|---|---|---|
| missing file | `except OSError: return {}`, caller substituted a flat 2%/yr — measured 17.84 LY against 19.12, a 6.7% swing | `MortalityDataUnavailable` raised |
| unparseable/absent age | `lt.get(age, 0.02)` — corrupts part of an otherwise authoritative curve, so output stays plausible everywhere | `AgeOutsideTable` raised |
| tampered file | undetectable | checksum verified on load, not only in a test |
| unknown sex | silently collapsed to `Total` | refused; this table has no population-average column |

These apply to the new `econ/lifetime/` path. The legacy `m_x` loader in
`econ/engine.py` still degrades with a loud warning that disqualifies
`evidence_qualified`, which is weaker than raising but is not silent.
Closing that is part of the same engine-compatibility work as promotion.

## What must happen before promotion

1. A measure-aware path through the canonical engine so `q_x` is
   consumed as a probability and `m_x` as a rate, with no possibility of
   applying one rule to the other's numbers.
2. Re-run the disease-free benchmark against SSA's published `e_x`
   through the engine itself, not only through the standalone primitive.
3. Decide the Simpson weights question on its own evidence.
4. Resolve the population-basis caveat, ideally by obtaining an NCHS
   resident-population table — currently PDF-only and not machine
   retrievable.
5. On promotion, demote the 2015 table to `LEGACY_REGRESSION` for at
   least one release cycle rather than deleting it, and keep SSA's
   `e_x` as a permanent external reference either way.
