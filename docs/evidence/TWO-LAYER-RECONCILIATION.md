# Two-layer reconciliation — all 36 rows

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

The two layers answer different questions and are never
collapsed. `disposition` is what the engine DOES with a
pathway; `qualification` is how strongly the evidence SUPPORTS
the result. A row may be refused in one and unresolved in the
other without contradiction.

## Totals, side by side

| Disposition layer | n | | Qualification layer | n |
|---|---|---|---|---|
| evidence_gap | 23 | | unresolved | 33 |
| conditional | 8 | | refused | 7 |
| scenario_model | 3 | |  |  |
| refused_or_error | 3 | |  |  |
| not_economically_applicable | 2 | |  |  |
| reproductive_only | 1 | |  |  |

Both total 40. Canonical identities 40/40, legacy identities 0.

## Decisions

- comparator: {'UNESTABLISHED': 29, 'QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM': 6, 'NOT_APPLICABLE': 2, 'REFUSED_BY_PATHWAY_LOGIC': 3}
- attribution: {'UNESTABLISHED': 35, 'NOT_APPLICABLE': 2, 'REFUTED': 3}
- binding dimension: {'comparator': 26, 'identity': 13, 'clinical_state': 1}

## Rows

| id | qty | pathway | disposition | qualification | binding | comparator | attribution | gates | terminal |
|---|---|---|---|---|---|---|---|---|---|
| F01 | EXPECTED_COST_OFFSET | `benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine` | conditional | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | VALIDATED_CONDITIONAL |
| F02 | NPV_BENEFIT_MINUS_SPEND | `benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine` | conditional | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | VALIDATED_CONDITIONAL |
| F03 | EXPECTED_COST_OFFSET | `benefit:pgx:clopidogrel` | evidence_gap | unresolved | comparator | QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F04 | NPV_BENEFIT_MINUS_SPEND | `benefit:pgx:clopidogrel` | evidence_gap | unresolved | comparator | QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F05 | EXPECTED_COST_OFFSET | `benefit:pgx:irinotecan_dosing` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F06 | NPV_BENEFIT_MINUS_SPEND | `benefit:pgx:irinotecan_dosing` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F07 | EXPECTED_COST_OFFSET | `benefit:pgx:abacavir` | conditional | unresolved | comparator | QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM | ESTABLISHED | 4/6 | VALIDATED_SCENARIO |
| F08 | NPV_BENEFIT_MINUS_SPEND | `benefit:pgx:abacavir` | conditional | unresolved | comparator | QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM | ESTABLISHED | 4/6 | VALIDATED_SCENARIO |
| F09 | EXPECTED_COST_OFFSET | `benefit:monogenic:ldlr` | evidence_gap | unresolved | comparator | UNESTABLISHED | REFUTED | 0/6 | VALIDATED_REFUSAL |
| F10 | NPV_BENEFIT_MINUS_SPEND | `benefit:monogenic:ldlr` | evidence_gap | unresolved | comparator | UNESTABLISHED | REFUTED | 0/6 | VALIDATED_REFUSAL |
| F11 | EXPECTED_COST_OFFSET | `benefit:monogenic:apob` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F12 | NPV_BENEFIT_MINUS_SPEND | `benefit:monogenic:apob` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F13 | EXPECTED_COST_OFFSET | `benefit:monogenic:pcsk9` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F14 | NPV_BENEFIT_MINUS_SPEND | `benefit:monogenic:pcsk9` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F15 | EXPECTED_COST_OFFSET | `benefit:monogenic:brca1` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F16 | NPV_BENEFIT_MINUS_SPEND | `benefit:monogenic:brca1` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F17 | EXPECTED_COST_OFFSET | `benefit:monogenic:brca2` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F18 | NPV_BENEFIT_MINUS_SPEND | `benefit:monogenic:brca2` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F19 | EXPECTED_COST_OFFSET | `benefit:pgx:codeine_tramadol_analgesia` | evidence_gap | refused | identity | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F20 | NPV_BENEFIT_MINUS_SPEND | `benefit:pgx:codeine_tramadol_analgesia` | evidence_gap | refused | identity | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F21 | EXPECTED_COST_OFFSET | `benefit:pgx:tacrolimus_dosing` | evidence_gap | refused | identity | UNESTABLISHED | REFUTED | 0/6 | VALIDATED_REFUSAL |
| F22 | NPV_BENEFIT_MINUS_SPEND | `benefit:pgx:tacrolimus_dosing` | evidence_gap | refused | identity | UNESTABLISHED | REFUTED | 0/6 | VALIDATED_REFUSAL |
| F23 | EXPECTED_COST_OFFSET | `benefit:pgx:warfarin_dosing` | evidence_gap | unresolved | comparator | UNESTABLISHED | PARTIAL | 0/6 | VALIDATED_REFUSAL |
| F24 | NPV_BENEFIT_MINUS_SPEND | `benefit:pgx:warfarin_dosing` | evidence_gap | unresolved | comparator | UNESTABLISHED | PARTIAL | 0/6 | VALIDATED_REFUSAL |
| F25 | EXPECTED_COST_OFFSET | `benefit:pgx:tricyclic_dosing` | conditional | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | VALIDATED_CONDITIONAL |
| F26 | NPV_BENEFIT_MINUS_SPEND | `benefit:pgx:tricyclic_dosing` | conditional | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | VALIDATED_CONDITIONAL |
| F27 | EXPECTED_COST_OFFSET | `benefit:pgx:thiopurines_azathioprine_6_mercaptopurine` | conditional | unresolved | comparator | QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM | PARTIAL | 1/6 | EVIDENCE_GAP |
| F28 | NPV_BENEFIT_MINUS_SPEND | `benefit:pgx:thiopurines_azathioprine_6_mercaptopurine` | conditional | unresolved | comparator | QUANTITY_INCREMENTAL_AGAINST_A_DIFFERENT_ARM | PARTIAL | 1/6 | EVIDENCE_GAP |
| F29 | EXPECTED_COST_OFFSET | `benefit:pgx:simvastatin_myopathy_avoidance` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | VALIDATED_REFUSAL |
| F30 | NPV_BENEFIT_MINUS_SPEND | `benefit:pgx:simvastatin_myopathy_avoidance` | evidence_gap | unresolved | comparator | UNESTABLISHED | UNESTABLISHED | 0/6 | VALIDATED_REFUSAL |
| F31 | ΔLY | `benefit:pooled:incremental_life_years` | evidence_gap | unresolved | identity | UNESTABLISHED | UNESTABLISHED | 0/6 | EVIDENCE_GAP |
| F32 | ΔQALY | `benefit:pooled:incremental_qaly` | scenario_model | unresolved | identity | UNESTABLISHED | UNESTABLISHED | 0/6 | VALIDATED_SCENARIO |
| F33 | ΔCost | `benefit:pooled:incremental_cost` | scenario_model | unresolved | identity | UNESTABLISHED | UNESTABLISHED | 0/6 | VALIDATED_SCENARIO |
| F34 | NMB | `benefit:pooled:net_monetary_benefit` | scenario_model | unresolved | identity | UNESTABLISHED | UNESTABLISHED | 0/6 | VALIDATED_SCENARIO |
| F35 | VOI | `benefit:meta:value_of_information` | not_economically_applicable | unresolved | identity | NOT_APPLICABLE | UNESTABLISHED | 0/6 | VALIDATED_NOT_APPLICABLE |
| F36 | ΔCost | `benefit:replace:testing` | not_economically_applicable | unresolved | clinical_state | NOT_APPLICABLE | UNESTABLISHED | 0/6 | VALIDATED_NOT_APPLICABLE |
| F37 | NMB | `benefit:reproductive:partner_screening` | reproductive_only | unresolved | identity | UNESTABLISHED | UNESTABLISHED | 0/6 | VALIDATED_REPRODUCTIVE |
| F38 | ΔQALY | `benefit:prevent:ascvd_primary_prevention` | refused_or_error | refused | identity | REFUSED_BY_PATHWAY_LOGIC | REFUTED | 0/6 | VALIDATED_REFUSAL |
| F39 | ΔCost | `benefit:prevent:ascvd_primary_prevention` | refused_or_error | refused | identity | REFUSED_BY_PATHWAY_LOGIC | REFUTED | 0/6 | VALIDATED_REFUSAL |
| F40 | NMB | `benefit:prevent:ascvd_primary_prevention` | refused_or_error | refused | identity | REFUSED_BY_PATHWAY_LOGIC | REFUTED | 0/6 | VALIDATED_REFUSAL |
