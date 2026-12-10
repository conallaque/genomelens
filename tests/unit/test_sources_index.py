# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""How `tools/dev/sources_index.py` finds a source and audits the name cited beside a PMID."""
from tools.dev import sources_index as S


def _kinds(text):
    return {(k, key) for k, key, _s, _e in S._from_text(text)}


def test_pmids_are_found_labeled_listed_linked_and_keyed():
    found = _kinds('Haque 2016, PMID 27533158; PMIDs 40240435, 36789890 and 31481654; '
                   'https://pubmed.ncbi.nlm.nih.gov/23830354/ "pmid": "24871971"')
    assert {("pmid", p) for p in ("27533158", "40240435", "36789890", "31481654", "23830354", "24871971")} <= found


def test_a_year_after_a_pmid_is_not_read_as_another_pmid():
    assert ("pmid", "2024") not in _kinds("Smith et al., PMID 12345678, 2024 price year")


def test_dois_codes_and_datasets_are_found():
    found = _kinds("doi:10.1001/jama.2016.11139. CPT 81443 on the CLFS; MS-DRG 007; NHANES 2011-2014")
    assert ("doi", "10.1001/jama.2016.11139") in found and ("cpt", "81443") in found and ("drg", "007") in found
    assert ("dataset", "NHANES") in found and ("dataset", "CMS Clinical Laboratory Fee Schedule") in found


def test_the_audit_flags_a_name_that_is_not_an_author_and_passes_one_that_is():
    rec = {"authors": ["Haque IS", "Lazarin GA"], "journal": "JAMA", "year": "2016"}
    assert S.audit_one("expanded panels (Haque 2016, JAMA, PMID ", rec) is None
    assert S.audit_one("expanded panels (Bouzemane 2024, PMID ", rec)[0] == "Bouzemane 2024"
    assert "dates it 2016" in S.audit_one("(Haque 2019, PMID ", rec)[1]
    assert S.audit_one("(Haque 2017, PMID ", rec) is None                       # within a year: print vs online


def test_journal_words_places_and_spellings_are_not_mistaken_for_authors():
    rec = {"authors": ["König J", "Kranz B"], "journal": "Clin J Am Soc Nephrol", "year": "2017"}
    journals = S.journal_words({"x": rec})
    assert S.audit_one("(Koenig 2017, PMID ", rec, journals) is None           # an umlaut spelled out
    assert S.audit_one("(Nephrol 2017, PMID ", rec, journals) is None          # a journal word, not a name
    assert S.audit_one("(Japan 2017, PMID ", rec, journals) is None            # a place
    assert S.audit_one("cost; see Smith 2010; PMID ", rec, journals) is None   # a name from the previous citation
