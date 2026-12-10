# Blockers 1, 2 and 6 — forensic trace

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-15. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Status: **EVIDENCE COMPLETE, REPAIR NOT STARTED.** Every figure below is
computed from constants in this tree. Every behavioral claim was probed
by evaluating the actual expression against literal strings — no pipeline
run, no genome touched. Line numbers were verified against the current
source with `.claude/worktrees/` excluded.

`pipeline.py` line numbers are volatile (it was being edited
concurrently). `econ/engine.py`, `econ/value_of_information.py` and
`econ/health_economics.py` line numbers are assertable.

---

# BLOCKER 1 — personal-sheet gene-regex pooling

## Verified defect

`econ/engine.py:470-477` — the pooling key, three tiers:

```python
target = (str(it.get(target_key) or "").strip()
          or _extract_target(str(it.get(text_key, "")), vocabulary)
          or f"unique:{i}")
grouped.setdefault(target, []).append(it)
```

`target_key` defaults to `"pool_hint"`, `text_key` to `"finding"`
(`engine.py:442-447`). `_extract_target` (`engine.py:406-439`), the
load-bearing part at `:428-439`, lowercases the text, tests topic
substrings first, then `.upper()`s the whole string and matches tokens
against `DEFAULT_GENE_VOCABULARY` (`engine.py:382-405`, 78 bare symbols
including the 3-letter `HLA`, `ACE`, `APC`, `F5`, `F2`).

Four structural facts, all probed:

- **Topics are tested before genes** (`:428-431`), so a topic substring
  overrides every gene symbol in the string.
- **`.upper()` is applied to the whole text** before the regex, so the
  regex is not a gene-shape detector — every word is a candidate.
- **Tokens are split on `[*:\-]` before comparison** (`:437`), so a
  hyphenated vocabulary entry can never match.
- **First match in text order wins, and the function returns
  immediately.** No collision detection.

### Probed behavior on real producer strings

| display string | key |
|---|---|
| `HLA-B*58:01 carrier — allopurinol hypersensitivity risk` (`he:293`) | `HLA` |
| `HLA-A*31:01 carrier — carbamazepine hypersensitivity risk` (`he:301`) | `HLA` |
| `HLA-B*15:02 carrier — carbamazepine/phenytoin SJS/TEN risk` (`he:309`) | `HLA` |
| `CYP2C9/VKORC1 warfarin dosing` | `CYP2C9` |
| `VKORC1/CYP2C9 warfarin dosing` | `VKORC1` |
| `SLCO1B1 statin-induced myopathy risk` | `topic:statin-myopathy` |
| `RYR1 malignant hyperthermia — anesthesia myopathy risk` | `topic:statin-myopathy` |
| `PTPN22 autoimmune thyroid risk` | `topic:autoimmune` |
| `HLA-DQ celiac autoimmune risk` | `topic:autoimmune` |
| `ACE inhibitor response — blood pressure management` | `ACE` |
| `Protein C deficiency (activated protein C, APC resistance)` | `APC` |
| `Elevated coronary-artery-disease polygenic risk` (`he:170`) | `''` |
| `Elevated hypertension polygenic risk` (`he:232`) | `''` |
| `Elevated ischemic-stroke polygenic risk` (`he:240`) | `''` |
| `Factor V Leiden thrombophilia` | `''` |
| `F5 Leiden / F2 prothrombin combined thrombophilia` | `F5` |

- **Two vocabulary genes → first in text order, silently.**
  `CYP2C9/VKORC1` and `VKORC1/CYP2C9` are the same warfarin decision and
  get **different** keys from word order alone.
- **Zero genes → `f"unique:{i}"`** (`engine.py:472`), keyed on **list
  index**, never pooled. This is the polygenic case and the worst one:
  `_COI_ROUTES` (`he:2634-2637`) routes coronary-artery-disease,
  ischemic-stroke, hypertension-polygenic **and** atrial-fibrillation to
  the single `CAD` anchor, while `_extract_target` returns `''` for all
  four. Four panels book four averted cardiovascular events on one
  cardiovascular system and pooling cannot see it.
- **False gene attributions from prose:** `ACE inhibitor` (a drug class)
  → `ACE`; `activated protein C … APC resistance` → `APC`.
- **The vocabulary augmentation is dead code.** `he:4350-4357` and
  `he:2833-2840` add HLA entries as `k.split("*")[0].split(":")[0]` →
  `HLA-B`, `HLA-A`. But `re.split(r"[*:\-]", "HLA-B*58:01")` →
  `['HLA','B','58','01']` — **a base never contains a hyphen**, so every
  hyphenated augmented entry is unreachable and bare `HLA` matches
  first. The augmentation intended to separate HLA alleles cannot fire.

### The haircut

`engine.py:479-500`:

```python
shared = len(ranked) > 1 and not target.startswith("unique:")
for rank, it in enumerate(ranked):
    keep = (pen ** rank) if shared else 1.0
```

`pen = ep.value("correlated_signal_penalty")` (`engine.py:462`), defined
at `econ/params.py:860-869` as **`0.50`, unit `multiplier`, tier
`assumption`**, with its own note: *"Judgment; the alternative in use
before this was implicit independence"* — **no published basis**
(`dist="beta", low=0.25, high=0.80`). So `keep` is `1.0, 0.50, 0.25,
0.125, …` by rank.

`engine.py:497-500` multiplies **all five** of `avoided`, `qaly_value`,
`net`, `qaly` and `intervention` by `keep`. **`intervention` is scaled
too**, so a down-weighted duplicate also has its cost-to-act reduced —
the haircut does not even move the result monotonically toward
conservatism on the cash side.

A rank-1 item the code's own note at `engine.py:490-493` calls *"the
same genotype seen from another angle, not a second benefit"* still
contributes **exactly 50%** of that non-existent second benefit.

## Reachability — REACHABLE, two sites

```
cli.py:316 main → cli.py:325-326 analyze.main
  → pipeline.py:80 (module import) analyze_personal_economics
    → pipeline.py:2086-2088  personal_econ = analyze_personal_economics(…)
      → econ/health_economics.py:3799
        → he:4346  from . import engine as _ee        [function-local]
        → he:4358-4361  _ee.deduplicate_by_target(items, value_key="net", text_key="finding", …)
        → he:4373-4379  total_avoided / total_qaly / total_net / roi
```

Second site: `he:2831-2847` inside `_corrected_cohort_items`
(`he:2722`) — the cohort/payer view, same vocabulary, same call.

Rendered at `report/payload.py:803`
(`total_health_economic_value=_f(personal_econ.get("total_net"))` into
`PersonalView`, `:383`); the pooled key itself travels at
`report/payload.py:298` (`pool_target`) and `:1018`.

**A second defect in the same block.** `he:4345 try:` … `he:4365 except
Exception:` … `he:4368-4369 pooled_targets = []; _pooling_applied =
False`. Both the function-local import and the vocabulary comprehension
are inside the `try`, so any failure — including a `NameError` on one of
the eight economics dicts named at `he:4352-4355` — silently disables
pooling and the report prints the **higher, un-pooled** total. The
cohort site (`he:2848-2849`) has the identical shape.

## Numeric consequence

Three curated `HLA_ECONOMICS` records (`he:291-315`). Constants:
`_MARGINAL_COST_FRACTION = 0.60`, `_MIDPOINT_DISCOUNT = 1/1.03^5 =
0.8626088` (`he:3568`), `VALUE_PER_QALY = 100_000` (`he:3560`),
`adherence_pharmacological = 0.50` (`params.py:919`), `pen = 0.50`.

```
HLA-B*58:01 allopurinol             net = $1,370
HLA-A*31:01 carbamazepine           net = $  891
HLA-B*15:02 carbamazepine/phenytoin net = $  296

all three keyed "HLA":
  rank 0  keep 1.00   $1,370 -> $1,370
  rank 1  keep 0.50   $  891 -> $  446
  rank 2  keep 0.25   $  296 -> $   74

three independent drug-avoidance decisions, summed  = $2,557
what display-string pooling reports                 = $1,890
UNDER-count from false pooling                      =   $667  (26%)
```

And the mirror-image failure in the same sheet —
`NEUROCHEMISTRY_ECONOMICS["COMT"]` (`he:562-568`) via the producer at
`he:4192-4195`:

```
Neurochemistry COMT net                              = $4,170
a second COMT line from PGx, keyed "COMT" -> rank 1, keep 0.50
benefit still booked for a finding the code itself
  calls "not a second benefit" (engine.py:490-493)   = $2,085
```

**A $667 under-count on three independent findings and a $2,085
over-count on one duplicated finding, simultaneously.** Both follow from
one cause: the key is derived from prose, and the remedy is a multiplier
rather than a decision.

## Minimal invariant

**The obvious repair is not implementable as written.** Pooling on
`EconomicIdentity.credit_key = (intervention_id, clinical_outcome_id)`
(`econ/double_counting.py:560-563`) is not constructible from these
items today: `add()` (`he:3815-3875`) emits `economic_pathway_id`,
`gene`, `condition`, `variant`, `action` — never `intervention_id` or
`clinical_outcome_id`, and no mapping exists in the tree.

> **`deduplicate_by_target` may never derive a pooling key from a
> display string.** Delete `_extract_target`,
> `DEFAULT_GENE_VOCABULARY`, `DEFAULT_TOPIC_TARGETS`. The key must be a
> structured identity supplied by the producer — `pool_hint` today,
> `credit_key` once `add()` carries the pair. An item carrying neither
> is routed to refusal, **not** to `f"unique:{i}"`, because a list index
> asserts an independence nothing established. And pooling must be a
> **decision** — a shared key suppresses the duplicate outright — not a
> `pen ** rank` multiplier, since any multiplier other than 0 books a
> fraction of a benefit the key just asserted does not exist.

Viability: the mechanism already exists and two producers use it —
`he:2242` (`pool_hint=gene`) and `he:2418`
(`pool_hint=f"reproductive:{disease}"`).

## Acceptance tests + mutations

- **B1a false pooling.** Two items from `he:293` and `he:301` with
  distinct structured identities. Assert **both** `retained == 1.0` and
  **distinct** `pool_target`. Today: `1.0` and `0.5`, both
  `pool_target == "HLA"`. *Mutation:* reinstate `_extract_target` as
  tier 2 at `engine.py:471`.
- **B1b missed pooling.** Two items sharing one identity whose display
  strings share no vocabulary gene — `"Factor V Leiden thrombophilia"`
  (probed `''`) and `"F5 Leiden thrombophilia — situational
  anticoagulation"` (probed `'F5'`). Assert exactly one contributes a
  non-zero `net`. *Mutation:* restore `f"unique:{i}"`.
- **B1c the polygenic case, at the total.** Three records with the real
  strings at `he:170`, `he:232`, `he:240`, all routed to `CAD` by
  `_COI_ROUTES:2634-2636`. Assert `total_net` reflects one averted
  cardiovascular event. *Mutation:* remove the shared-anchor check.

**The existing suite enshrines the defect and must be rewritten, not
kept green.** `tests/unit/test_econ_engine.py:381` asserts
`_extract_target("HLA-B*58:01 allopurinol risk") == "HLA"`. `:373-374`
asserts the duplicate is *discounted* rather than suppressed. `:420-425`
(`test_pooling_only_ever_reduces_a_total`) asserts only monotonic
reduction — **false pooling also reduces a total, so that test passes
under both the correct and the incorrect behavior.**

---

# BLOCKER 2 — VOI flat per-finding sum

## Verified defect

`econ/value_of_information.py:1481-1483`:

```python
total_expost = sum(r["nmb"] for r in nmb_rows) - test_cost
wgs_only_value = sum(r["nmb"] for r in nmb_rows if r["wgs_only"])
chip_value = sum(r["nmb"] for r in nmb_rows if not r["wgs_only"]) - TEST_COST["chip"]
```

**A flat per-finding sum.** `nmb_rows` is one row per finding
(`voi.py:1426-1428`), keyed on `label` — a display string. There is no
decision key, no `credit_key`, no `coi_key` grouping anywhere between
`:1426` and `:1483`. Per-finding value is rounded at `:1472` and the
total is a sum of rounded parts. Published as `voi_expost_point`
(`:1495`), `voi_expost_undiscounted` (`:1496`), `marginal_chip_to_wgs`
(`:1497`), `chip_value_point` (`:1498`).

### The values share denominators

`_finding_nmb`, `voi.py:1274-1283`:

```python
coi = COI.get(f.get("coi_key"), COI["Pathogenic"])["cost"]
p, rrr, qaly = f.get("p_event", 0.2), f.get("rrr", 0.3), f.get("qaly", 0.5)
dcost = p * rrr * coi * MARGINAL_COST_FRACTION * disc
dqaly = p * rrr * qaly * disc
```

Each finding independently claims `p × rrr` of the **same**
`COI[coi_key]["cost"]`. `GENE_ANCHORS` holds exactly ten genes, and they
collide three ways:

| genes | shared `coi_key` | lines |
|---|---|---|
| BRCA1, BRCA2, PALB2 | `BreastOvarian` | `gene_anchors.py:70, 77, 84` |
| MLH1, MSH2, MSH6, PMS2 | `Colorectal` | `gene_anchors.py:91, 98, 105, 124` |
| LDLR, APOB, PCSK9 | `CAD` | `gene_anchors.py:131, 150, 164` |

The `_valued_genes` guard at `voi.py:372` skips a clinical-variant
finding whose **gene** was already valued. It does nothing about two
**different** genes on one anchor. Lynch syndrome is one syndrome and one
colon; MLH1 and MSH2 are summed as two.

### The decisive internal contradiction

The same findings are aggregated two incompatible ways inside one output
dict:

- `voi.py:1481` — flat sum, no pooling.
- `voi.py:1795-1796` — `pools = _ee.pool_findings(findings)` →
  `_ee.evaluate_pools(...)`, where `pool_findings`
  (`engine.py:363-371`) groups **by `coi_key`** and
  `ConditionPool._combine` (`engine.py:243-256`) applies
  complement-of-products with `correlated_signal_penalty = 0.50` and the
  `max_combined_rrr = 0.60` cap (`params.py:850-858`).

And `ConditionPool.to_dict` publishes the size of the discrepancy it
corrects — `engine.py:350-352`:

```python
"double_count_avoided": round(
    max(0.0, self.naive_sum_rrr() - self.pooled_efficacy_rrr()), 4),
```

**The engine computes the magnitude of the double-count that the
headline sum at `voi.py:1481` declines to apply.** Both numbers reach
the same payload.

### `wgs_only` is hardcoded

Six literal assignments, no derivation from input: `voi.py:278` (pgx,
False), `:352` (curated/ACMG, False), `:410` (phase-2 clinical variants,
True), `:508` (unanchored predicted, True), `:544` (anchored predicted,
True), `:585` (the "further variants" summary row, True).

`input_type` (parameter at `voi.py:1316`, default `"chip"`) is read in
exactly **three** places — `:1422` (`test_cost`), `:1490` (echoed into
the result), `:2990` (a methods string). **It never touches
`wgs_only`.**

Consequence, precisely: for one fixed `findings_with_economics` input, a
chip run and a WGS run produce a **byte-identical `wgs_only`
partition**; the only difference in `voi_expost_point` is the `$100` vs
`$300` test cost (`voi.py:47`). The partition expresses which *code
branch* built the finding, not what the *file* could carry. The
`wgs_not_estimable` note at `voi.py:1812-1816` therefore fires on
genuine WGS input whose findings all came from the pgx/ACMG branches.

Note `pipeline.py:1754` — `_input_type` **is** derived from the file. It
then reaches only `test_cost`. The one input-derived signal in the
function is not connected to the partition it appears to govern.

### No interval travels with the total, and absence renders as zero

`voi_expost_point` (`:1495`) is a point from point inputs. An interval
exists only from the PSA and only under numpy — `voi.py:1506-1508`:

```python
if _HAVE_NP:
    result.update(_psa(findings, test_cost, n_mc, seed))
else:
    result["psa_available"] = False
```

When `_psa` does not run:

- `voi.py:2126-2128` (`_risk_adjusted`): `mean = result.get(
  "voi_expost_mean", result.get("voi_expost_point", 0.0))`, then
  `lo = result.get("voi_ci_low", mean)`, `hi = result.get("voi_ci_high",
  mean)` → **`lo == hi == mean`**, a zero-width interval asserting
  perfect certainty. It is then divided into a reported dispersion:
  `sd = max(1e-9, (hi-lo)/3.92)` at `:2130` and `sharpe = mean/sd` at
  `:2132` — a reward-to-variability ratio built on a fabricated `sd` of
  `1e-9`.
- **`report/renderers.py:3319`**: `lo, hi = voi.get("voi_ci_low", 0),
  voi.get("voi_ci_high", 0)` → renders **`$0 – $0`** beside a non-zero
  mean from `:3318`. "Absent is not zero", violated at the render layer.

And the interval that *does* exist is computed under the same
independence assumption the blocker is about: `_psa`
(`voi.py:2183-2199`) shares one `cost_env` lognormal draw across
findings within an iteration — explicitly correcting cost correlation —
but `p_event` and `rrr` are drawn per-finding via `_beta` inside
`_finding_nmb` (`:1277-1279`), with `coi` re-sampled per finding at
`:1279`. **Two Lynch genes get two independent colons in the PSA too.
Attaching the existing interval does not repair the point estimate.**

### Construct discipline — a narrower finding than filed

`econ/value_of_information.py` **does not import
`econ/double_counting.py` at all**: a grep for
`double_counting|EconomicConstruct|RefusalGround|refusal_sentinel|EconomicIdentity`
across the file returns **zero hits**. So the enum that exists to forbid
adding unlike constructs (`double_counting.py:229-247`, whose docstring
says *"Three different things in this codebase have been called
`nmb`"*) has no jurisdiction here. `voi_expost_point` is, by that enum's
own definition (`:260-262`), `VALUE_OF_INFORMATION_EX_POST` — *"A
different decision problem"* — while every row feeding it is named
`nmb`.

**It could NOT be established that it is added to a quantity of a
different construct, and that is not claimed.** Checked and clean:
`report/payload.py:803` sets `total_health_economic_value` from
`personal_econ["total_net"]` only; the three external consumers of
`voi_expost_point` (`renderers.py:3318`, `analyze.py:1205`,
`pipeline.py:1765`) are display-only; and `voi.py:1990-1997` explicitly
separates the NMB from the cost component in prose — *"This is NOT
recoverable cash… Only the cost component bears on claims"* — which is
correct practice, not a defect.

So the honest finding is: **the constructs are reported adjacent and
unlabelled rather than added.** The defect is that nothing structurally
prevents the addition, because the authority is never consulted. Repair
it as a missing-authority defect.

## Numeric consequence

Two Lynch genes on one anchor. `coi_colorectal = 120_000`
(`params.py:396`), `MARGINAL_COST_FRACTION = 0.60`, `WTP["base"] =
100_000`, `DISCOUNT_RATE = 0.03`, `horizon = 25` → `disc =
_annuity_pv(25, 0.03)/25 = 0.7069738` (`voi.py:184-186`).

```
MLH1  p=0.50 rrr=0.50   averted $12,726   dQALY 0.0884   nmb $21,063
MSH2  p=0.45 rrr=0.50   averted $11,453   dQALY 0.0795   nmb $18,906

FLAT SUM at voi.py:1481:  nmb $39,969
                          averted cost $24,179   dQALY 0.1679
fraction of ONE colorectal case claimed averted = 0.475

the engine's own treatment of the identical pair (engine.py:243-256):
  naive additive rrr                = 1.00   <- claims the risk is ELIMINATED
  complement-of-products w/ penalty = 0.6250, capped to 0.60
```

**$24,179 of averted colorectal-cancer cost booked against a $120,000
cost-of-illness figure for one colon**, claiming 0.475 of a single case
averted by treating each gene's penetrance as belonging to a different
person.

## Minimal invariant

> **No total in this module may be a sum over rows keyed on a display
> label.** `total_expost`, `wgs_only_value` and `chip_value` must be
> computed from `_ee.pool_findings(...)` / `_ee.evaluate_pools(...)` —
> the same pooled path the frontier already uses at `voi.py:1795-1796` —
> so findings sharing a `coi_key` share one denominator. One aggregation
> function, consumed by both surfaces; a finding `pool_findings` cannot
> place is refused, not summed. Corollaries: (i) any published total
> carries an interval, and a missing interval serializes as `None`,
> never as `mean` (`voi.py:2127-2128`) and never as `0`
> (`renderers.py:3319`); (ii) `wgs_only` is derived from the input's
> declared capability, not written as a literal in the producing branch.

## Acceptance tests + mutations

- **B2a the double-count, at the total.** Two records `gene="MLH1"` and
  `gene="MSH2"` (both → `Colorectal`). Assert `voi_expost_point +
  test_cost` equals the pooled total, and the implied averted fraction
  is `<= max_combined_rrr` (0.60). Today `$39,969`, fraction `0.475`,
  naive RRR `1.00`. *Mutation:* revert `voi.py:1481` to the flat sum.
- **B2b the partition.** Call twice with identical inputs,
  `input_type="chip"` then `"wgs"`. Assert the `wgs_only` flag sets
  **differ**, and `marginal_chip_to_wgs` is `None` (not `0`) when the
  input cannot carry sequencing-only findings. *Mutation:* restore the
  six literals.
- **B2c the interval must not fabricate itself.** Monkeypatch
  `voi._HAVE_NP = False`. Assert `voi_ci_low`/`voi_ci_high` are
  absent-or-`None`, no `reward_to_variability` is published, and the
  render contains no `$0 – $0`. *Mutation:* restore
  `result.get("voi_ci_low", mean)` and `voi.get("voi_ci_low", 0)`.

---

# BLOCKER 6 — `or 0.5` QALY fabrication

## The complete swept set

Swept `econ/ report/ risk/ wellness/ pgx/ core/ interpret/ ancestry/`
for `or 0.<n>`, `or 1.0`, `, 0.5)`, `get("utility"…)`,
`DEFAULT_UTILITY`, `disutility`, `health_state`, `hsuv`, `decrement`,
and `float(x or <literal>)` in utility/QALY contexts. **There is no
`DEFAULT_UTILITY` symbol anywhere in the tree and no
`get("utility", 0.5)`.**

| site | expression | verdict |
|---|---|---|
| **`voi.py:334`** | `"qaly": float(f.get("qaly_gain") or 0.5),` | **LIVE FABRICATION** |
| `voi.py:1276` | `p, rrr, qaly = f.get("p_event", 0.2), f.get("rrr", 0.3), f.get("qaly", 0.5)` | **DEAD defaults** |
| `he:1756` | `qaly_gain=(curated_qaly or 0.0) if eligible else None` | benign; **feeds 334** |
| `he:2804` | `raw_qaly = float(f.get("qaly_gain") or 0.0)` | conflates measured-zero with absent; fabricates nothing |
| `he:2907` | `legacy_qalys += affected * float(f.get("qaly_gain") or 0.0)` | same |
| `econ/plain.py:130` | `q = float(qalys or 0.0)` | display only |
| `econ/value_mechanism.py:327` | `e["qalys"] += float(c.qalys or 0.0)` | `or 0.0` |
| `econ/frontier.py:495` | `dq = r.get("incremental_qaly") or 0.0` | `or 0.0` |
| `econ/frontier.py:227, 239` | `float(s.get("qaly_sd", 0.04))` | a **dispersion** default, not a utility |
| `econ/reproductive_canonical.py:580` | `…, 0.0) or 0.0` | `or 0.0` |

**`voi.py:1276` is unreachable.** `_finding_nmb` opens with its own
guard at `voi.py:1239-1245`, and `_REQUIRED_COI_FIELDS` (`:1215`) is
`("p_event", "rrr", "qaly", "coi_key")`:

```python
if _missing := missing_pathway_fields(f):
    raise ValueError(f"pathway {f.get('label','?')!r} reached _finding_nmb without …")
```

The guard is inside the function body, so every caller passes through it
(`:1427, 1486, 1891, 2167, 2188, 2232, 2240, 2426, 2532`, plus
`tools/cohort_simulator.py:228`). A pathway missing `qaly` raises; one
carrying `qaly` never consults the default.

## Why `voi.py:334` is worse than "a default"

```python
voi.py:334    "qaly": float(f.get("qaly_gain") or 0.5),
voi.py:344    "qaly_explicit": f.get("qaly_gain") is not None,
```

The `or` at 334 is falsiness-based; the `is not None` at 344 is
identity-based. **They disagree on `0.0`.** For `qaly_gain = 0.0`:

- `:334` → `0.0 or 0.5` → **`0.5`** — a measured zero becomes a
  fabricated 0.5.
- `:344` → `0.0 is not None` → **`True`** — the record now claims the
  source supplied this figure.

And `qaly_explicit=True` is not inert. `voi.py:1713-1717`:

```python
qaly_override=(float(f["qaly"])
               if f.get("qaly_explicit")
               and f.get("qaly") is not None
               else None))
```

whose own comment (`:1714-1715`) reads *"Only a QALY figure the source
actually stated may override the registry's per-condition anchor."* So
the fabricated `0.5` is promoted to `qaly_override` and **shadows the
registry anchor on the engine/frontier path as well. Both aggregation
paths in the run are corrupted, and the guard designed to stop it is the
thing that waves it through.**

## A real production producer of `qaly_gain = 0.0` — a deliberate refusal

`econ/health_economics.py:3452-3469`, inside `analyze_health_economics`:

```python
declared = f.get("declared_coi_key")
if not declared:
    f["registry_basis"] = "no-declared-anchor"
    f["curated_qaly_gain"] = f.get("qaly_gain")
    f["outcome_value"] = 0
    f["qaly_gain"] = 0.0
    f["roi"] = None
    continue
```

Its own comment (`:3459-3461`) says *"Zeroing a value and erasing the
evidence that a value was ever computed are different acts, and only the
first is intended here."* **The zero is the intended statement.** And
crucially this branch sets **no `not_valued_reason`**, so the filter at
`voi.py:214-222` does not exclude the record.

Also `he:3473-3475`: `if not key: f["registry_basis"] = "curated";
continue` — `qaly_gain` is left as the producer set it, never replaced
by the anchor.

## The two classifiers disagree, which is what makes the refusal reachable

- `he:2708-2719 coi_key_for_finding(finding, category)` matches only
  `_COI_ROUTES` substrings against `f"{finding} {category}".lower()`.
  **It never consults the gene.**
- `voi.py:689-731 _classify_category(category, label, gene=…,
  condition=…)` consults the **gene first**: `a = _ga.anchor_for(gene);
  if a is not None: return ("coi", a["coi_key"])` (`:723-726`).

`GENE_ANCHORS` holds ten genes; `_COI_ROUTES` (`he:2634-2679`) has a
needle for nine. **`PALB2` is the one with no route** — `grep -in palb2
econ/health_economics.py` returns only a comment at `he:2177`.

The complete verified chain:

```
he:3452-3469  no declared anchor -> f["qaly_gain"] = 0.0, no not_valued_reason
voi.py:214    not filtered (no not_valued_reason)
voi.py:224    _classify_category(..., gene="PALB2") -> anchor_for("PALB2") is not None
                                                    -> ("coi", "BreastOvarian")
voi.py:334    float(0.0 or 0.5)   -> qaly = 0.5           <-- FABRICATED
voi.py:344    0.0 is not None     -> qaly_explicit = True <-- STAMPED AS SOURCED
voi.py:1239   guard passes (qaly=0.5 present)
voi.py:1283   dqaly = p * rrr * 0.5 * disc
voi.py:1481   summed -> voi.py:1495 "voi_expost_point"
voi.py:1715   qaly_override = 0.5 -> shadows the registry anchor on the pooled path too
```

**The `qaly` entry in the guard is dead.** Because `voi.py:334`
guarantees `qaly` is never `None` or `""`, the `"qaly"` element of
`_REQUIRED_COI_FIELDS` (`voi.py:1215`) **can never fire for any pathway
built by `_collect`**. Deleting it breaks no test today — the
repository's own doctrine, *"a guard that survives its own deletion with
zero test failures proves nothing"*, instantiated exactly.

## Numeric consequence

PALB2, where the classifiers disagree. Anchor `gene_anchors.py:83-89`:
`penetrance = 0.40`, `rrr = 0.40`, `coi_key = "BreastOvarian"`,
`cost = 2_000`. `coi_breast_ovarian = 150_000` (`params.py:405`),
`MARGINAL_COST_FRACTION = 0.60`, `WTP = 100_000`, `horizon = 25`
→ `disc = 0.7069738`. Intervention `_gene_cost("PALB2") = 2_000`
(`voi.py:632-642`).

```
dcost_averted                        = $10,180.42
dQALY with the FABRICATED 0.5        =   0.0565579
QALY-side NMB from the fabrication   = $ 5,655.79
dQALY honoring the measured 0.0     =   0.0000000
QALY-side NMB honoring the 0.0      = $     0.00

nmb as reported (fabricated)         = $13,836.21
nmb honoring the source's own 0.0   = $ 8,180.42
```

**A single `or 0.5` adds $5,655.79 of monetized health to
`voi_expost_point` — 41% of the finding's reported value — from a record
whose QALY gain was set to `0.0` on purpose by `he:3465`.** Refusing
yields no figure for that finding at all, which is the correct output.

Scale across the other reachable anchors, QALY-side NMB from the
fabricated 0.5 alone:

```
generic defaults  p=0.20 rrr=0.30   dQALY 0.02121   $2,120.92
PALB2             p=0.40 rrr=0.40   dQALY 0.05656   $5,655.79
MLH1              p=0.50 rrr=0.50   dQALY 0.08837   $8,837.16
BRCA1             p=0.60 rrr=0.45   dQALY 0.09544   $9,544.14
```

## Is the fabrication distinguishable downstream? No — structurally so

`econ/finding_provenance.py:46-49`:

```python
def resolve_tier(*, source: str = "", pricing_path: str = "",
                 pgx_basis: str = "", intervention_cost_basis: str = "",
                 not_valued_reason: str = "") -> tuple[str, str]:
```

**There is no QALY parameter.** `resolve_tier` cannot see this
fabrication **in principle**, regardless of `_FALLBACK_MARKERS`
(`:33-34`). Its single call site (`he:1262-1272`) passes exactly those
five and no QALY signal.

The one field that could have carried the fact does not.
`voi.py:337-338` reads `"qaly_basis": str(f.get("qaly_basis") or "")` —
it **copies** a basis, never writes one for the fallback it just
applied. The only writer in the tree is `he:3519-3521`, which emits
`"condition_anchor"` or `"curated_finding_specific"` — and it is in the
branch that **routed successfully**, precisely where the fabrication
does *not* occur. On the PALB2 path, `he:3452-3469` `continue`s before
reaching `:3519`, so `qaly_basis` is **never set at all**.

Result: a fabricated `0.5` and a curated figure arrive at
`report/payload.py:894` and `:250` **byte-identical** — empty basis, and
`qaly_explicit=True` on both. `finding_provenance.audit` (`:88`) and
`enforce_no_overclaim` (`:117`) cannot detect it.

## Minimal invariant

The existing refusal vehicles are right in kind —
`refusal_sentinel(ground, pathway_id)`
(`double_counting.py:488`), and `EconomicIdentity.__post_init__`
(`:544-558`) already enforces the hard part, that a refusal must be
total and a sentinel-bearing pathway must be
`AggregationRole.NON_AGGREGATABLE`.

**Caveat: `EFFECT_NOT_ESTABLISHED` (`double_counting.py:475`) names the
wrong thing here.** The PALB2 effect *is* established (`rrr = 0.40`,
Antoniou et al. 2014, `gene_anchors.py:87`); what is missing is the
**health-state valuation**. Add a `UTILITY_NOT_ESTABLISHED` ground, or
refuse on the existing structural rule.

> **A QALY may never be defaulted.** `voi.py:334` must read the source
> value or refuse the pathway — `float(f["qaly_gain"])` when
> `f.get("qaly_gain") is not None`, otherwise route the finding to
> `unvalued_findings` with a refusal sentinel and
> `AggregationRole.NON_AGGREGATABLE`. Corollaries: (i) `voi.py:344` must
> use the **same** predicate as `:334`, so `qaly_explicit` can never be
> `True` for a value the source did not state; (ii) a measured `0.0`
> must survive as `0.0` all the way to `dqaly`; (iii) `resolve_tier`
> must take a `qaly_basis` argument and every QALY producer must write
> one. Then delete the now-double-covered defaults at `voi.py:1276` and
> keep `"qaly"` in `_REQUIRED_COI_FIELDS` — which will, for the first
> time, be a guard that can fire.

## Acceptance tests + mutations

- **B6a the measured zero must survive.** One record `gene="PALB2"`,
  `qaly_gain=0.0`, `not_valued_reason=""`. Assert `dqaly == 0.0` **and**
  `qaly_explicit is False`, or the finding is in `unvalued_findings`
  with a refusal ground and contributes nothing. Today `dqaly ==
  0.05656`, `qaly_explicit is True`, `$5,655.79` in the total.
  *Mutation:* restore `or 0.5` at `voi.py:334`.
- **B6b absent must not become a number.** Same record with `qaly_gain`
  omitted. Assert refusal, and that `voi_expost_point` equals the value
  computed without it. *Mutation:* restore the `or 0.5`.
- **B6c the fabrication must not override the registry anchor.** Route
  the `qaly_gain=0.0` record through `voi.py:1795-1796`. Assert the
  `_ee.Finding` at `:1700-1717` has `qaly_override is None`.
  *Mutation:* restore `:344`'s predicate while leaving `:334`'s `or`.
- **B6d the guard must be able to fire — the decisive one.** Assert
  `_finding_nmb` raises naming `qaly` for a dict omitting it, AND that
  `_collect` can emit such a dict. *Mutation:* **delete `"qaly"` from
  `_REQUIRED_COI_FIELDS` at `voi.py:1215`.** Today this breaks **zero
  tests**; after the repair it must break B6d.

---

# Where this repository's own register and comments contradict the source

`econ/portfolio_closure.py:692-729` (`NON_D15_RELEASE_BLOCKERS`).

**Correct:** `voi.py:334` verbatim including the quoted expression
(`portfolio_closure.py:699-702`); `he:4358` and `he:4373-4379` verbatim;
`engine.py:406-439` the correct span; `_COI_ROUTES:2635`/`:2636` routing
ischemic-stroke and hypertension-polygenic to one `CAD` anchor;
`voi.py:1481` and the flat-sum characterization, with all named
collisions confirmed against `gene_anchors.py:70-164`;
`report/renderers.py:3318`.

**Drifted:** `portfolio_closure.py:714` cites `pipeline.py:1717` for the
VOI call. **It is now `pipeline.py:1751-1762`** (call expression at
`:1755`).

**The register under-describes its own blocker — three material
omissions:**

1. It names only `voi.py:334` and calls it *"substituting 0.5 QALY for a
   missing one"*. **It misses that the `or` also converts a MEASURED
   `0.0` into `0.5`** — the reachable production case (`he:3465`) and
   the one that matters.
2. It misses the `qaly_explicit` corruption entirely — `:344`'s
   `is not None` vs `:334`'s `or`, and the `qaly_override` at `:1715`
   that carries the fabrication onto the pooled path. The register's
   framing suggests one arithmetic path is affected; two are.
3. It misses that `"qaly"` in `_REQUIRED_COI_FIELDS` (`voi.py:1215`) is
   a dead guard entry, and that `voi.py:1276`'s defaults are
   unreachable-but-latent.

**Comment-vs-source contradictions in the source itself:**

- `engine.py:376-381` states matching is *"against an explicit
  VOCABULARY rather than a regex for gene-shaped words"* because a shape
  pattern *"could collapse two genuinely independent findings and
  under-count."* **That is exactly what the vocabulary does** — three
  distinct HLA drug-avoidance decisions collapse to `HLA`,
  under-counting by $667, because `"HLA"` is itself in the vocabulary as
  a bare 3-letter token (`engine.py:389`).
- `engine.py:398-403` says the topic list is kept *"to phrases whose
  duplication has actually been observed here"* and that over-collapsing
  *"would hide a genuine second benefit."* Probed: `"myopathy"`
  collapses SLCO1B1 statin myopathy with RYR1 malignant hyperthermia,
  and `"autoimmune"` collapses PTPN22 thyroid autoimmunity with HLA-DQ
  celiac — four independent conditions into two keys.
- `he:4347-4349` says the vocabulary is built to match *"the gene
  symbols THIS module actually emits."* Its HLA entries are
  **unreachable by the matcher**.
- `voi.py:1714-1715` says *"Only a QALY figure the source actually
  stated may override the registry's anchor."* False for `qaly_gain =
  0.0`: the source stated `0.0` and the override applied is `0.5`.
- `voi.py:1234-1237` says the guard *"exists so a future code path
  cannot reintroduce silent defaulting."* The defaulting is reintroduced
  **upstream** of it at `voi.py:334`, and the guard's own `qaly` entry is
  consequently unable to fire.
