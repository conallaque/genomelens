# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""American English on every page (project, 2026-10-23): British clinical spellings that arrive inside text quoted from an outside
record (a ClinVar condition name) are respelled in the page's visible text, and nowhere else."""
from report.reader_text import american_visible, reader_text


def test_clinvar_condition_label_is_respelled():
    t = "<td>Retinal disorder|Paediatric disorders|Monogenic hearing loss</td>"
    assert american_visible(t) == "<td>Retinal disorder|Pediatric disorders|Monogenic hearing loss</td>"


def test_the_clinical_words_the_ontologies_spell_the_british_way():
    for a, b in (("Leukaemia", "Leukemia"), ("hypoglycaemia", "hypoglycemia"), ("haemoglobin", "hemoglobin"), ("Haemochromatosis", "Hemochromatosis"),
                 ("anaemia", "anemia"), ("anaesthesia", "anesthesia"), ("oedema", "edema"), ("Oedema", "Edema"), ("oesophageal", "esophageal"),
                 ("oestrogen", "estrogen"), ("foetal", "fetal"), ("faecal", "fecal"), ("aetiology", "etiology"), ("gynaecology", "gynecology"),
                 ("diarrhoea", "diarrhea"), ("dyspnoea", "dyspnea"), ("apnoea", "apnea"), ("Apnoea", "Apnea"), ("Coeliac", "Celiac"), ("tumours", "tumors"), ("paediatrician", "pediatrician")):
        assert american_visible(f"<p>{a}</p>") == f"<p>{b}</p>", a


def test_a_genus_name_and_american_text_are_left_alone():
    t = "<p>Haemophilus influenzae; hemoglobin; pediatric; the heme group</p>"
    assert american_visible(t) == t


def test_markup_links_scripts_styles_and_comments_are_untouched():
    t = ('<a href="https://example.org/paediatric" title="paediatric">paediatric</a><script>var paediatric = 1</script>'
         '<style>.haem { color: red }</style><!-- paediatric -->')
    out = american_visible(t)
    assert out == ('<a href="https://example.org/paediatric" title="paediatric">pediatric</a><script>var paediatric = 1</script>'
                   '<style>.haem { color: red }</style><!-- paediatric -->')


def test_idempotent_and_part_of_the_write_boundary():
    t = "<p>Paediatric disorders; Leukaemia</p>"
    once = reader_text(t)
    assert once == "<p>Pediatric disorders; Leukemia</p>"
    assert reader_text(once) == once
    assert reader_text("") == ""
