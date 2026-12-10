# Large-value audit (§19–§25)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-23. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

**Date:** 2026-09-23. **Tool:** `python3 -m tools.econ_large_values`, a
broad synthetic profile run through every producer, with each visible
canonical value ranked by absolute size. This is a QA list, not a ranking of
good pathways. Inputs are synthetic.

## What changed in this pass

| Row | Figure before | Source it cited | What the source is | Now |
|---|---|---|---|---|
| NAT2 slow acetylator | 35,000 USD / 0.60 QALY / NPV 33,082, to ~40% of people | Garcia-Closas 2005, Lancet, PMID 16112301 | case-control association (OR 1.4 for bladder cancer) | REFUSED (source-genre mismatch) |
| PON1 Q192R | 15,000 / 0.30 | "Costa 2013 Annu Rev" (actually Toxicology, PMID 22884923) | review | REFUSED |
| GSTT1 null | 6,000 / 0.10 | Economopoulos & Sergentanis 2010 (e.g. PMID 21150818) | association meta-analyses | REFUSED |
| IL28B | 50,000 | Ge 2009, Nature, PMID 19684573 | GWAS of interferon response | REFUSED |
| Exercise response | 12,000 | "Bouchard 2011 MSSE" (actually J Appl Physiol, PMID 21183627) | genomic association of training response | REFUSED |
| Chronotype | 6,000 | Jones 2019, Nat Commun, PMID 30696823 | GWAS | REFUSED |
| HLA-B*58:01, A*31:01, B*15:02 | 45,000 / 35,000 / 60,000 | see `hla_source_audit.md` | nonexistent or mismatched | ACTIONABLE_BUT_UNVALUED |

The three detox rows alone put 343,265,000 USD of modeled savings into the
payer projection of a synthetic profile. That projection now reads "not
valued". None of these figures reached the personal headline; each was
visible, labeled as an expected cost offset it was not.

## Ranked list after this pass (top individual-arm values)

Column 3 reads H = headline-eligible, B = bookable, A = additive; "-" means
no. Every row below is UNRESOLVED, not bookable and not additive.

```
      45,000  UNRESOLVED   ---  EXPECTED_COS Elevated inflammatory-bowel-disease polygenic risk   curated    | 
      40,000  UNRESOLVED   ---  EXPECTED_COS Elevated rheumatoid-arthritis polygenic risk         curated    | 
      35,000  UNRESOLVED   ---  EXPECTED_COS Elevated major-depression polygenic risk             curated    | 
      30,000  UNRESOLVED   ---  EXPECTED_COS Elevated obesity-tendency polygenic risk             curated    | 
      25,000  UNRESOLVED   ---  EXPECTED_COS Elevated asthma polygenic risk                       curated    | 
      20,000  UNRESOLVED   ---  EXPECTED_COS MTHFR 677TT — methylfolate supplementation           curated    | 
      15,000  UNRESOLVED   ---  EXPECTED_COS HbS — HbS sickle-cell trait — anesthesia/altitude aw curated    | Tsaras et al. (2009) Am J Med — sickle trait complications
       8,000  UNRESOLVED   ---  EXPECTED_COS MTHFR 1298CC — methylation support                   curated    | 
       6,553  UNRESOLVED   ---  NMB          benefit:pooled:net_monetary_benefit                             | inherits the unresolved comparator and attribution of its ΔQ
       5,850  UNRESOLVED   ---  EXPECTED_COS Elevated breast-cancer polygenic risk                registry   | 
       5,760  UNRESOLVED   ---  EXPECTED_COS MR: elevated exposure → Breast Cancer (RR 1.40)      curated    | 
       5,100  UNRESOLVED   ---  EXPECTED_COS MR: elevated exposure → T2D (RR 1.40)                curated    | 
       5,100  UNRESOLVED   ---  EXPECTED_COS Elevated type-2-diabetes polygenic risk              registry   | 
      -4,292  UNRESOLVED   ---  ΔCost        benefit:pooled:incremental_cost                                 | comparator identified and not transferable as published: POP
```

## Still open: flat per-carrier constants

The rows still at the top are flat constants from curated tables, applied to
every carrier of a common state:

- the polygenic panels for IBD, RA, depression, obesity and asthma, which have
  no condition anchor
- MTHFR 677TT and 1298CC
- the HbS trait
- the Mendelian-randomization rows

They are visible and UNRESOLVED, and none can reach a headline. But their
canonical label, EXPECTED_COST_OFFSET, describes an exposure-weighted
expectation that a flat constant is not. Each needs the same adjudication
as HLA and NAT2: resolve the citation, find the source's estimand, and
refuse or restructure. That is recorded in `open_blockers.md` as
FLAT_PER_CARRIER_CONSTANTS_LABELED_AS_EXPECTED_VALUES.

## The figures the brief listed

| Figure (user's run) | Reproduced synthetically | State now |
|---|---|---|
| NAT2 35,000 cost offset / 33,082 NPV | yes | REFUSED |
| PALB2 5,850 / 1,088, comparator mismatch | 5,850 is the breast-cancer condition anchor | UNRESOLVED, visible, not bookable |
| CYP2C19/clopidogrel 204 / −55, comparator mismatch | yes | UNRESOLVED, visible, not bookable |
| Warfarin 64 / −89, no usual-care arm | PGx tree with a model-default p_rx | UNRESOLVED, visible, not bookable |
| Tacrolimus | REFUSED (effect measured null) | unchanged |
| PREVENT ASCVD | REFUSED (three unevidenced chain links) | unchanged |
