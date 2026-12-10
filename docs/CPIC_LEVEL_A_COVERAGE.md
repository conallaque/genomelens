# CPIC level A gene-drug pairs and what the engine does with each

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Generated from `data/cpic_cc0/level_a_pairs.json` (96 pairs; CPIC database, CC0 1.0 Universal, accessed 2026-11-24) and the engine's registries by `econ/pathways/pgx/cpic_level_a.py`. Do not edit by hand.

Engine state: **declared_decision** = a finding for the pair is booked under a decision with an identity; **findings_row_only** = an HLA row reports the allele with no decision; **not_declared** = neither. No pair has primary credit: a guideline recommendation is not an economic result.

| State | Pairs |
|---|---|
| declared_decision | 18 |
| findings_row_only | 4 |
| not_declared | 74 |

| Gene | Drug | Engine state | Decision | Evidence (CPIC's terms) |
|---|---|---|---|---|
| ABCG2 | rosuvastatin | not_declared |  | CPIC level A; ClinPGx 1A; guideline: SLCO1B1, ABCG2, CYP2C9, and Statins (PMID 35152405) |
| CACNA1S | desflurane | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| CACNA1S | enflurane | not_declared |  | CPIC level A; ClinPGx 1A; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| CACNA1S | halothane | not_declared |  | CPIC level A; ClinPGx 1A; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| CACNA1S | isoflurane | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| CACNA1S | methoxyflurane | not_declared |  | CPIC level A; ClinPGx 1A; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| CACNA1S | sevoflurane | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| CACNA1S | succinylcholine | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| CFTR | ivacaftor | not_declared |  | CPIC level A; ClinPGx 1A; testing: testing required; guideline: CFTR and Ivacaftor (PMID 24598717) |
| CYP2B6 | efavirenz | not_declared |  | CPIC level A; ClinPGx 1A; testing: informative pgx; guideline: CYP2B6 and efavirenz (PMID 31006110) |
| CYP2C19 | amitriptyline | not_declared |  | CPIC level A; ClinPGx 1A; guideline: CYP2D6, CYP2C19 and Tricyclic Antidepressants (PMID 23486447, 27997040) |
| CYP2C19 | citalopram | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2D6, CYP2C19, CYP2B6, SLC6A4, HTR2A and Serotonin Reuptake Inhibitor Antidepressants (PMID 25974703, 37032427) |
| CYP2C19 | clopidogrel | declared_decision | `benefit:pgx:clopidogrel` | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2C19 and Clopidogrel (PMID 21716271, 23698643, 35034351) |
| CYP2C19 | escitalopram | not_declared |  | CPIC level A; ClinPGx 1A; testing: informative pgx; guideline: CYP2D6, CYP2C19, CYP2B6, SLC6A4, HTR2A and Serotonin Reuptake Inhibitor Antidepressants (PMID 25974703, 37032427) |
| CYP2C19 | lansoprazole | not_declared |  | CPIC level A; ClinPGx 1A; testing: informative pgx; guideline: CYP2C19 and Proton Pump Inhibitors (PMID 32770672) |
| CYP2C19 | omeprazole | not_declared |  | CPIC level A; ClinPGx 1A; testing: informative pgx; guideline: CYP2C19 and Proton Pump Inhibitors (PMID 32770672) |
| CYP2C19 | pantoprazole | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2C19 and Proton Pump Inhibitors (PMID 32770672) |
| CYP2C19 | sertraline | not_declared |  | CPIC level A; ClinPGx 1A; guideline: CYP2D6, CYP2C19, CYP2B6, SLC6A4, HTR2A and Serotonin Reuptake Inhibitor Antidepressants (PMID 25974703, 37032427) |
| CYP2C19 | voriconazole | not_declared |  | CPIC level A; ClinPGx 1A; testing: informative pgx; guideline: CYP2C19 and Voriconazole (PMID 27981572) |
| CYP2C9 | celecoxib | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2C9 and NSAIDs (PMID 32189324) |
| CYP2C9 | flurbiprofen | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2C9 and NSAIDs (PMID 32189324) |
| CYP2C9 | fluvastatin | not_declared |  | CPIC level A; ClinPGx 1A; guideline: SLCO1B1, ABCG2, CYP2C9, and Statins (PMID 35152405) |
| CYP2C9 | fosphenytoin | not_declared |  | CPIC level A; testing: actionable pgx; guideline: CYP2C9, HLA-B and Phenytoin (PMID 25099164, 32779747) |
| CYP2C9 | ibuprofen | not_declared |  | CPIC level A; ClinPGx 1A; guideline: CYP2C9 and NSAIDs (PMID 32189324) |
| CYP2C9 | lornoxicam | not_declared |  | CPIC level A; ClinPGx 1A; guideline: CYP2C9 and NSAIDs (PMID 32189324) |
| CYP2C9 | meloxicam | not_declared |  | CPIC level A; ClinPGx 1A; testing: informative pgx; guideline: CYP2C9 and NSAIDs (PMID 32189324) |
| CYP2C9 | phenytoin | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2C9, HLA-B and Phenytoin (PMID 25099164, 32779747) |
| CYP2C9 | piroxicam | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2C9 and NSAIDs (PMID 32189324) |
| CYP2C9 | siponimod | not_declared |  | CPIC level A (provisional); ClinPGx 1A; testing: testing required; no guideline listed in CPIC's table (no PMID listed) |
| CYP2C9 | tenoxicam | not_declared |  | CPIC level A; ClinPGx 1A; guideline: CYP2C9 and NSAIDs (PMID 32189324) |
| CYP2C9 | warfarin | declared_decision | `benefit:pgx:warfarin_dosing` | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2C9, VKORC1, CYP4F2 and Warfarin (PMID 21900891, 28198005) |
| CYP2D6 | amitriptyline | declared_decision | `benefit:pgx:tricyclic_dosing` | CPIC level A; ClinPGx 1A; testing: informative pgx; guideline: CYP2D6, CYP2C19 and Tricyclic Antidepressants (PMID 23486447, 27997040) |
| CYP2D6 | atomoxetine | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2D6 and Atomoxetine (PMID 30801677) |
| CYP2D6 | codeine | declared_decision | `benefit:pgx:codeine_tramadol_analgesia` | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2D6, OPRM1, COMT, and Opioids (PMID 22205192, 24458010, 33387367) |
| CYP2D6 | nortriptyline | declared_decision | `benefit:pgx:tricyclic_dosing` | CPIC level A; ClinPGx 1A; testing: informative pgx; guideline: CYP2D6, CYP2C19 and Tricyclic Antidepressants (PMID 23486447, 27997040) |
| CYP2D6 | ondansetron | not_declared |  | CPIC level A; ClinPGx 1A; testing: no clinical pgx; guideline: CYP2D6 and Ondansetron and Tropisetron (PMID 28002639, 41979467) |
| CYP2D6 | paroxetine | not_declared |  | CPIC level A; ClinPGx 1A; guideline: CYP2D6, CYP2C19, CYP2B6, SLC6A4, HTR2A and Serotonin Reuptake Inhibitor Antidepressants (PMID 25974703, 37032427) |
| CYP2D6 | pitolisant | not_declared |  | CPIC level A (provisional); testing: actionable pgx; no guideline listed in CPIC's table (no PMID listed) |
| CYP2D6 | tamoxifen | not_declared |  | CPIC level A; ClinPGx 1A; testing: informative pgx; guideline: CYP2D6 and Tamoxifen (PMID 29385237) |
| CYP2D6 | tramadol | declared_decision | `benefit:pgx:codeine_tramadol_analgesia` | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2D6, OPRM1, COMT, and Opioids (PMID 33387367) |
| CYP2D6 | tropisetron | not_declared |  | CPIC level A; ClinPGx 1A; guideline: CYP2D6 and Ondansetron and Tropisetron (PMID 28002639, 41979467) |
| CYP2D6 | vortioxetine | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2D6, CYP2C19, CYP2B6, SLC6A4, HTR2A and Serotonin Reuptake Inhibitor Antidepressants (PMID 37032427) |
| CYP3A5 | tacrolimus | declared_decision | `benefit:pgx:tacrolimus_dosing` | CPIC level A; ClinPGx 1A; guideline: CYP3A5 and Tacrolimus (PMID 25801146) |
| CYP4F2 | warfarin | not_declared |  | CPIC level A; ClinPGx 1A; guideline: CYP2C9, VKORC1, CYP4F2 and Warfarin (PMID 21900891, 28198005) |
| DPYD | capecitabine | declared_decision | `benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine` | CPIC level A; ClinPGx 1A; testing: testing required; guideline: DPYD and Fluoropyrimidines (PMID 23988873, 29152729) |
| DPYD | fluorouracil | declared_decision | `benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine` | CPIC level A; ClinPGx 1A; testing: testing required; guideline: DPYD and Fluoropyrimidines (PMID 23988873, 29152729) |
| G6PD | dapsone | not_declared |  | CPIC level A; ClinPGx level 4 (the weakest annotation); testing: actionable pgx; guideline: G6PD (PMID 36049896) |
| G6PD | methylene blue | not_declared |  | CPIC level A; ClinPGx level 3 (a weaker annotation than CPIC level A suggests); testing: actionable pgx; guideline: G6PD (PMID 36049896) |
| G6PD | nitrofurantoin | not_declared |  | CPIC level A; ClinPGx level 3 (a weaker annotation than CPIC level A suggests); testing: actionable pgx; guideline: G6PD (PMID 36049896) |
| G6PD | pegloticase | not_declared |  | CPIC level A; ClinPGx level 3 (a weaker annotation than CPIC level A suggests); testing: testing required; guideline: G6PD (PMID 36049896) |
| G6PD | primaquine | not_declared |  | CPIC level A; ClinPGx level 3 (a weaker annotation than CPIC level A suggests); testing: testing required; guideline: G6PD (PMID 36049896) |
| G6PD | rasburicase | not_declared |  | CPIC level A; ClinPGx 1A; testing: testing required; guideline: G6PD (PMID 24787449, 36049896) |
| G6PD | tafenoquine | not_declared |  | CPIC level A; testing: testing required; guideline: G6PD (PMID 36049896) |
| G6PD | toluidine blue | not_declared |  | CPIC level A; guideline: G6PD (PMID 36049896) |
| HLA-A | carbamazepine | findings_row_only |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: HLA-A, HLA-B and Carbamazepine and Oxcarbazepine (PMID 23695185, 29392710) |
| HLA-B | abacavir | declared_decision | `benefit:pgx:abacavir` | CPIC level A; ClinPGx 1A; testing: testing required; guideline: HLA-B and Abacavir (PMID 24561393, 22378157) |
| HLA-B | allopurinol | declared_decision | `benefit:pgx:allopurinol` | CPIC level A; ClinPGx 1A; testing: testing recommended; guideline: HLA-B and Allopurinol (PMID 23232549, 26094938) |
| HLA-B | carbamazepine | findings_row_only |  | CPIC level A; ClinPGx 1A; testing: testing required; guideline: HLA-A, HLA-B and Carbamazepine and Oxcarbazepine (PMID 23695185, 29392710) |
| HLA-B | fosphenytoin | findings_row_only |  | CPIC level A; testing: actionable pgx; guideline: CYP2C9, HLA-B and Phenytoin (PMID 25099164, 32779747) |
| HLA-B | oxcarbazepine | not_declared |  | CPIC level A; ClinPGx 1A; testing: testing recommended; guideline: HLA-A, HLA-B and Carbamazepine and Oxcarbazepine (PMID 29392710) |
| HLA-B | phenytoin | findings_row_only |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2C9, HLA-B and Phenytoin (PMID 25099164, 32779747) |
| MT-RNR1 | amikacin | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: MT-RNR1 and Aminoglycosides (PMID 34032273) |
| MT-RNR1 | dibekacin | not_declared |  | CPIC level A; guideline: MT-RNR1 and Aminoglycosides (PMID 34032273) |
| MT-RNR1 | gentamicin | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: MT-RNR1 and Aminoglycosides (PMID 34032273) |
| MT-RNR1 | kanamycin | not_declared |  | CPIC level A; ClinPGx 1A; guideline: MT-RNR1 and Aminoglycosides (PMID 34032273) |
| MT-RNR1 | neomycin | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: MT-RNR1 and Aminoglycosides (PMID 34032273) |
| MT-RNR1 | netilmicin | not_declared |  | CPIC level A; guideline: MT-RNR1 and Aminoglycosides (PMID 34032273) |
| MT-RNR1 | paromomycin | not_declared |  | CPIC level A; guideline: MT-RNR1 and Aminoglycosides (PMID 34032273) |
| MT-RNR1 | plazomicin | not_declared |  | CPIC level A; testing: actionable pgx; guideline: MT-RNR1 and Aminoglycosides (PMID 34032273) |
| MT-RNR1 | ribostamycin | not_declared |  | CPIC level A; guideline: MT-RNR1 and Aminoglycosides (PMID 34032273) |
| MT-RNR1 | streptomycin | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: MT-RNR1 and Aminoglycosides (PMID 34032273) |
| MT-RNR1 | tobramycin | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: MT-RNR1 and Aminoglycosides (PMID 34032273) |
| NAT2 | hydralazine | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: NAT2 and Hydralazine (no PMID listed) |
| NUDT15 | azathioprine | declared_decision | `benefit:pgx:thiopurines_azathioprine_6_mercaptopurine` | CPIC level A; ClinPGx 1A; testing: testing recommended; guideline: TPMT, NUDT15 and Thiopurines (PMID 21270794, 23422873, 30447069, 41618934) |
| NUDT15 | mercaptopurine | declared_decision | `benefit:pgx:thiopurines_azathioprine_6_mercaptopurine` | CPIC level A; ClinPGx 1A; testing: testing recommended; guideline: TPMT, NUDT15 and Thiopurines (PMID 21270794, 23422873, 30447069, 41618934) |
| NUDT15 | thioguanine | not_declared |  | CPIC level A; ClinPGx level 3 (a weaker annotation than CPIC level A suggests); testing: testing recommended; guideline: TPMT, NUDT15 and Thiopurines (PMID 21270794, 23422873, 30447069, 41618934) |
| RYR1 | desflurane | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| RYR1 | enflurane | not_declared |  | CPIC level A; ClinPGx 1A; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| RYR1 | halothane | not_declared |  | CPIC level A; ClinPGx 1A; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| RYR1 | isoflurane | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| RYR1 | methoxyflurane | not_declared |  | CPIC level A; ClinPGx 1A; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| RYR1 | sevoflurane | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| RYR1 | succinylcholine | not_declared |  | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: RYR1, CACNA1S and Volatile anesthetic agents and Succinylcholine (PMID 30499100) |
| SLCO1B1 | atorvastatin | not_declared |  | CPIC level A; ClinPGx 1A; guideline: SLCO1B1, ABCG2, CYP2C9, and Statins (PMID 35152405) |
| SLCO1B1 | fluvastatin | not_declared |  | CPIC level A; ClinPGx 1A; guideline: SLCO1B1, ABCG2, CYP2C9, and Statins (PMID 35152405) |
| SLCO1B1 | lovastatin | not_declared |  | CPIC level A; ClinPGx 1A; guideline: SLCO1B1, ABCG2, CYP2C9, and Statins (PMID 35152405) |
| SLCO1B1 | pitavastatin | not_declared |  | CPIC level A; ClinPGx 1A; guideline: SLCO1B1, ABCG2, CYP2C9, and Statins (PMID 35152405) |
| SLCO1B1 | pravastatin | not_declared |  | CPIC level A; ClinPGx 1A; guideline: SLCO1B1, ABCG2, CYP2C9, and Statins (PMID 35152405) |
| SLCO1B1 | rosuvastatin | not_declared |  | CPIC level A; ClinPGx 1A; testing: informative pgx; guideline: SLCO1B1, ABCG2, CYP2C9, and Statins (PMID 35152405) |
| SLCO1B1 | simvastatin | declared_decision | `benefit:pgx:simvastatin_myopathy_avoidance` | CPIC level A; ClinPGx 1A; guideline: SLCO1B1, ABCG2, CYP2C9, and Statins (PMID 22617227, 24918167, 35152405) |
| TPMT | azathioprine | declared_decision | `benefit:pgx:thiopurines_azathioprine_6_mercaptopurine` | CPIC level A; ClinPGx 1A; testing: testing recommended; guideline: TPMT, NUDT15 and Thiopurines (PMID 21270794, 23422873, 30447069, 41618934) |
| TPMT | mercaptopurine | declared_decision | `benefit:pgx:thiopurines_azathioprine_6_mercaptopurine` | CPIC level A; ClinPGx 1A; testing: testing recommended; guideline: TPMT, NUDT15 and Thiopurines (PMID 21270794, 23422873, 30447069, 41618934) |
| TPMT | thioguanine | not_declared |  | CPIC level A; ClinPGx 1A; testing: testing recommended; guideline: TPMT, NUDT15 and Thiopurines (PMID 21270794, 23422873, 30447069, 41618934) |
| UGT1A1 | atazanavir | not_declared |  | CPIC level A; ClinPGx 1A; guideline: UGT1A1 and Atazanavir (PMID 26417955) |
| UGT1A1 | irinotecan | declared_decision | `benefit:pgx:irinotecan_dosing` | CPIC level A (provisional); ClinPGx 1A; testing: testing recommended; no guideline listed in CPIC's table (no PMID listed) |
| VKORC1 | warfarin | declared_decision | `benefit:pgx:warfarin_dosing` | CPIC level A; ClinPGx 1A; testing: actionable pgx; guideline: CYP2C9, VKORC1, CYP4F2 and Warfarin (PMID 21900891, 28198005) |
