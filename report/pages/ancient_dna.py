# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ancient-DNA page (`ancient_dna.html`): a for-fun comparison of a genome with Viking-age Scandinavians and with
Iron Age people from places linked to Celtic speech.

Layer: L3 presentation. Renders the result of `ancestry.ancient_dna.analyze_ancient_dna` and nothing else; runs in
production: pipeline stage 27 writes the page, and since 2026-10-30 (project) the main report shows its family-line part
in an Ancient DNA section after Deep Ancestry (`render_ancient_dna_section`). A novelty page: counts,
frequencies and published findings beside the genome's own calls, with no score, price or health claim. Every
personal genotype says where it came from (the BAM's reads, a VCF record, a gVCF reference block, the callable-region
file, or nowhere). Markers with a medical meaning (MC1R red-hair alleles, HFE C282Y) appear as population history
only, with a pointer to where the main report covers them. Charts are in `report/pages/ancient_dna_charts.py`.
"""
from __future__ import annotations

from report.components.html import _esc
from report.pages import ancient_dna_charts as ch

SOURCES = (
    ("Margaryan A, et al. Population genomics of the Viking world. Nature 2020;585:390-396 (preprint bioRxiv "
     "10.1101/703405).", "https://doi.org/10.1038/s41586-020-2688-8"),
    ("Krzewińska M, et al. Genomic and strontium isotope variation reveal immigration patterns in a Viking Age "
     "town. Curr Biol 2018;28:2730-2738.", "https://doi.org/10.1016/j.cub.2018.06.053"),
    ("Rodríguez-Varela R, et al. The genetic history of Scandinavia from the Roman Iron Age to the present. "
     "Cell 2023;186:32-46.", "https://doi.org/10.1016/j.cell.2022.11.024"),
    ("Ebenesersdóttir SS, et al. Ancient genomes from Iceland reveal the making of a human population. "
     "Science 2018;360:1028-1032.", "https://doi.org/10.1126/science.aar2625"),
    ("Speidel L, et al. High-resolution genomic history of early medieval Europe. Nature 2025;637:118-126.",
     "https://doi.org/10.1038/s41586-024-08275-2"),
    ("Hedenstierna-Jonson C, et al. A female Viking warrior confirmed by genomics. Am J Phys Anthropol "
     "2017;164:853-860.", "https://doi.org/10.1002/ajpa.23308"),
    ("Mathieson I, et al. Genome-wide patterns of selection in 230 ancient Eurasians. Nature 2015;528:499-503.",
     "https://doi.org/10.1038/nature16152"),
    ("Irving-Pease EK, et al. The selection landscape and genetic legacy of ancient Eurasians. Nature "
     "2024;625:312-320.", "https://doi.org/10.1038/s41586-023-06705-1"),
    ("Ju D, Mathieson I. The evolution of skin pigmentation-associated variation in West Eurasia. PNAS "
     "2021;118:e2009227118.", "https://doi.org/10.1073/pnas.2009227118"),
    ("Buckley MT, et al. Selection in Europeans on fatty acid desaturases associated with dietary changes. "
     "Mol Biol Evol 2017;34:1307-1318.", "https://doi.org/10.1093/molbev/msx103"),
    ("Klunk J, et al. Evolution of immune genes is associated with the Black Death. Nature 2022;611:312-319.",
     "https://doi.org/10.1038/s41586-022-05349-x"),
    ("Barton AR, et al. Insufficient evidence for natural selection associated with the Black Death. bioRxiv 2023.",
     "https://doi.org/10.1101/2023.03.14.532615"),
    ("Vilgalys TP, Klunk J, et al. Reply to Barton et al.: signatures of natural selection during the Black Death. "
     "bioRxiv 2023.", "https://doi.org/10.1101/2023.04.06.535944"),
    ("Enattah NS, et al. Identification of a variant associated with adult-type hypolactasia. Nat Genet "
     "2002;30:233-237.", "https://doi.org/10.1038/ng826"),
    ("Eiberg H, et al. Blue eye color in humans may be caused by a perfectly associated founder mutation in a "
     "regulatory element located within the HERC2 gene inhibiting OCA2 expression. Hum Genet 2008;123:177-187.",
     "https://doi.org/10.1007/s00439-007-0460-x"),
    ("Lamason RL, et al. SLC24A5, a putative cation exchanger, affects pigmentation in zebrafish and humans. "
     "Science 2005;310:1782-1786.", "https://doi.org/10.1126/science.1116238"),
    ("Graf J, et al. Single nucleotide polymorphisms in the MATP gene are associated with normal human "
     "pigmentation variation. Hum Mutat 2005;25:278-284.", "https://doi.org/10.1002/humu.20143"),
    ("Han J, et al. A genome-wide association study identifies novel alleles associated with hair color and skin "
     "pigmentation. PLoS Genet 2008;4:e1000074.", "https://doi.org/10.1371/journal.pgen.1000074"),
    ("Praetorius C, et al. A polymorphism in IRF4 affects human pigmentation through a tyrosinase-dependent "
     "MITF/TFAP2A pathway. Cell 2013;155:1022-1033.", "https://doi.org/10.1016/j.cell.2013.10.022"),
    ("Sulem P, et al. Genetic determinants of hair, eye and skin pigmentation in Europeans. Nat Genet "
     "2007;39:1443-1452.", "https://doi.org/10.1038/ng.2007.13"),
    ("Guenther CA, et al. A molecular basis for classic blond hair color in Europeans. Nat Genet 2014;46:748-752.",
     "https://doi.org/10.1038/ng.2991"),
    ("Duffy DL, et al. Interactive effects of MC1R and OCA2 on melanoma risk phenotypes. Hum Mol Genet "
     "2004;13:447-461.", "https://doi.org/10.1093/hmg/ddh043"),
    ("Patterson N, et al. Large-scale migration into Britain during the Middle to Late Bronze Age. Nature "
     "2022;601:588-594.", "https://doi.org/10.1038/s41586-021-04287-4"),
    ("Cassidy LM, et al. Continental influx and pervasive matrilocality in Iron Age Britain. Nature "
     "2025;637:1136-1142.", "https://doi.org/10.1038/s41586-024-08409-6"),
    ("Morez A, et al. Imputed genomes and haplotype-based analyses of the Picts of early medieval Scotland reveal "
     "fine-scale relatedness between Iron Age, early medieval and the modern people of the UK. PLoS Genet "
     "2023;19:e1010360.", "https://doi.org/10.1371/journal.pgen.1010360"),
    ("Cassidy LM, et al. Neolithic and Bronze Age migration to Ireland and establishment of the insular Atlantic "
     "genome. PNAS 2016;113:368-373.", "https://doi.org/10.1073/pnas.1518445113"),
    ("Fischer C-E, et al. Origin and mobility of Iron Age Gaulish groups in present-day France revealed through "
     "archaeogenomics. iScience 2022;25:104094.", "https://doi.org/10.1016/j.isci.2022.104094"),
    ("Olalde I, et al. The genomic history of the Iberian Peninsula over the past 8000 years. Science "
     "2019;363:1230-1234.", "https://doi.org/10.1126/science.aav4040"),
    ("Gretzinger J, et al. Evidence for dynastic succession among early Celtic elites in Central Europe. Nat Hum "
     "Behav 2024;8:1467-1480.", "https://doi.org/10.1038/s41562-024-01888-7"),
    ("Schiffels S, et al. Iron Age and Anglo-Saxon genomes from East England reveal British migration history. "
     "Nat Commun 2016;7:10408.", "https://doi.org/10.1038/ncomms10408"),
    ("Martiniano R, et al. Genomic signals of migration and continuity in Britain before the Anglo-Saxons. Nat "
     "Commun 2016;7:10326.", "https://doi.org/10.1038/ncomms10326"),
    ("Leslie S, et al. The fine-scale genetic structure of the British population. Nature 2015;519:309-314.",
     "https://doi.org/10.1038/nature14230"),
    ("Gilbert E, et al. The Irish DNA Atlas: revealing fine-scale population structure and history within "
     "Ireland. Sci Rep 2017;7:17199.", "https://doi.org/10.1038/s41598-017-17124-4"),
    ("Byrne RP, et al. Insular Celtic population structure and genomic footprints of migration. PLoS Genet "
     "2018;14:e1007152.", "https://doi.org/10.1371/journal.pgen.1007152"),
    ("Moore LT, et al. A Y-chromosome signature of hegemony in Gaelic Ireland. Am J Hum Genet 2006;78:334-338.",
     "https://doi.org/10.1086/500055"),
    ("Sims LM, et al. Sub-populations within the major European and African derived haplogroups R1b3 and E3a are "
     "differentiated by previously phylogenetically undefined Y-SNPs. Hum Mutat 2007;28:97.",
     "https://doi.org/10.1002/humu.9469"),
    ("Solé-Morata N, et al. Analysis of the R1b-DF27 haplogroup shows that a large fraction of Iberian "
     "Y-chromosome lineages originated recently in situ. Sci Rep 2017;7:7341.",
     "https://doi.org/10.1038/s41598-017-07710-x"),
    ("Akbari A, et al. Ancient DNA reveals pervasive directional selection across West Eurasia. Nature "
     "2026;654:419-428.", "https://doi.org/10.1038/s41586-026-10358-1"),
    ("Merryweather-Clarke AT, et al. J Med Genet 1997;34:275-278 (C282Y frequencies worldwide).",
     "https://doi.org/10.1136/jmg.34.4.275"),
    ("Byrnes V, et al. Genetic hemochromatosis, a Celtic disease: is it now time for population screening? Genet "
     "Test 2001;5:127-130.", "https://doi.org/10.1089/109065701753145583"),
    ("Morgan MD, et al. Nat Commun 2018;9:5271 (hair color genetics in UK Biobank).",
     "https://doi.org/10.1038/s41467-018-07691-z"),
    ("Raimondi S, et al. MC1R variants, melanoma and red hair color phenotype: a meta-analysis. Int J Cancer "
     "2008;122:2753-2760.", "https://doi.org/10.1002/ijc.23396"),
    ("Mallick S, et al. The Allen Ancient DNA Resource (AADR): a curated compendium of ancient human genomes. "
     "Sci Data 2024;11:182. Data: AADR v66.p1, Harvard Dataverse doi:10.7910/DVN/FFIDCW (CC0 1.0).",
     "https://doi.org/10.1038/s41597-024-03031-7"),
    ("1000 Genomes Project Consortium. A global reference for human genetic variation. Nature 2015;526:68-74. "
     "Frequencies via Ensembl REST release 116.", "https://doi.org/10.1038/nature15393"),
    ("gnomAD genomes, non-Finnish European allele frequencies, via Ensembl REST release 116.",
     "https://gnomad.broadinstitute.org/"),
)

VIKING_FINDINGS = (
    ("Vikings were not one people",
     "Viking-age Scandinavians already carried ancestry from outside Scandinavia: gene flow came in from the south "
     "and the east during the Viking period (Margaryan 2020). British-Irish ancestry was widespread in Scandinavia "
     "from the Viking period on, while eastern Baltic ancestry was concentrated on Gotland and in central Sweden "
     "(Rodríguez-Varela 2023), and a large share of Viking-age people carried ancestry related to central Europe "
     "that is not seen in the early Iron Age (Speidel 2025)."),
    ("Three overseas streams",
     "Danish-like ancestry shows up most in England, Swedish-like ancestry in the Baltic, and Norwegian-like "
     "ancestry in Ireland, Iceland and Greenland (Margaryan 2020). This page cannot place anyone in one of these "
     "streams: they are shown as history, not as a result."),
    ("Viking burials, non-Scandinavian people",
     "Some people buried with Scandinavian-style grave goods in Orkney had little Scandinavian ancestry; the "
     "authors suggest they may be the first published Pictish genomes (Margaryan 2020)."),
    ("A warrior grave at Birka belonged to a woman",
     "Genome data confirmed that the person in the richly furnished warrior grave Bj 581 at Birka, Sweden, was "
     "female (Hedenstierna-Jonson 2017)."),
    ("Towns were melting pots",
     "The residents of Sigtuna, Sweden (10th to 12th century) were genetically very diverse, and their strontium "
     "isotopes point to both local and non-local origins (Krzewińska 2018)."),
    ("Iceland's founders",
     "Ancient Icelanders were a mix of Norse, Gaelic and admixed individuals, and they were closer to those source "
     "populations than present-day Icelanders are, after 1,100 years of genetic drift (Ebenesersdóttir 2018)."),
    ("Milk came late",
     "The lactase-persistence allele was absent or rare in Bronze Age Scandinavians and rose mostly during the Iron "
     "Age (Margaryan 2020); in the Scandinavian trajectories above it is missing from every Mesolithic, Neolithic "
     "and Bronze Age read and present in about 3 of 8 Iron Age reads."),
    ("No single Viking look",
     "Large-effect pigmentation variants had about the same frequencies in Viking-age people as in present-day "
     "Scandinavians, with plenty of variation between individuals: there was no one Viking appearance "
     "(Margaryan 2020)."),
)

CELTIC_FINDINGS: tuple[tuple[str, str], ...] = (
    ("A Bronze Age migration reshaped southern Britain",
     "Between about 1300 and 800 BC, people with more early-farmer ancestry, best matched in France, settled in "
     "southern Britain; by the Iron Age they account for about half of the ancestry of southern Britons, while "
     "Scotland was barely touched. The authors see this as one plausible route for early Celtic languages "
     "(Patterson 2022). A 2025 study estimates more continuity with the Early Bronze Age, about three quarters "
     "on average (Cassidy 2025)."),
    ("Milk came early to Britain",
     "The lactase-persistence allele reached about half of Iron Age Britons, when it was still at about 7% in "
     "central Europe and 9% in Iberia: selection for it acted roughly a thousand years earlier in Britain "
     "(Patterson 2022). The same people give the rise in the trajectories on this page, from 14% before 800 BC to "
     "about half in the Iron Age."),
    ("Women stayed, men married in",
     "At Winterborne Kingston in Dorset, a burial ground of the Durotriges (about 100 BC to AD 100), 24 of 34 "
     "relatives shared one rare maternal line, a branch of mtDNA U5b1, and every burial outside the family was a "
     "man. Very low maternal diversity at other Iron Age sites suggests the custom was common across Britain "
     "(Cassidy 2025)."),
    ("Power passed to the sister's son",
     "The chiefs of two great Hallstatt burial mounds in south-west Germany, Hochdorf and Asperg-Grafenbühl "
     "(6th to 5th century BC), were close relatives sharing a maternal line, most likely a man and his sister's son "
     "(Gretzinger 2024)."),
    ("The Picts were local",
     "Two Pictish genomes from the 5th and 6th centuries AD cluster with Iron Age and Roman-period Britons rather "
     "than with any incoming group, and share most DNA with people in western Scotland, Wales, Northern Ireland "
     "and Northumbria today. Varied maternal lines at Lundin Links argue against a matrilineal society there "
     "(Morez 2023)."),
    ("Gaul without a break",
     "Iron Age Gauls descend mostly from the Bronze Age people of France: the La Tène culture spread without a "
     "large influx of people. Northern France was genetically close to Iron Age England, and southern France to "
     "Iberia (Fischer 2022)."),
    ("Language did not follow ancestry",
     "In Iron Age Spain, Celtiberian speakers and speakers of non-Indo-European Iberian alike gained central "
     "European ancestry, so ancestry did not track the language people spoke (Olalde 2019)."),
    ("Ireland's genome is 4,000 years old",
     "Three Bronze Age men from Rathlin Island (about 2000 to 1500 BC) already carried L21, the paternal line most "
     "common in Ireland today, and their genomes most resemble present-day Irish, Scottish and Welsh people "
     "(Cassidy 2016). No Iron Age genome from Ireland has been published yet."),
    ("Where these paternal lines are common today",
     "R1b-L21 is carried by about 43% of men in Wales and western England and about 14% in central and eastern "
     "England (Patterson 2022), and Ireland has the highest frequency anywhere (Cassidy 2016). R1b-DF27 is carried "
     "by about 40% of men across Iberia and up to 70% of Basques (Solé-Morata 2017). These are present-day shares, "
     "not ancestry: a lineage is one line among thousands."),
    ("No single Celtic population today",
     "In the People of the British Isles study, the non-Saxon parts of the UK did not form one \"Celtic\" group: "
     "Cornwall, Wales, Scotland and Northern Ireland are genetically distinct from each other, and Cornwall sits "
     "closer to Devon than to Wales (Leslie 2015). Ireland itself shows fine regional structure (Gilbert 2017; "
     "Byrne 2018)."),
    ("Folklore: M222 and Niall of the Nine Hostages",
     "A 2006 study found a Y-chromosome type common in north-west Ireland and linked it to surnames that claim "
     "descent from the early medieval Uí Néill dynasty; the type was later tied to the marker M222 (Moore 2006; "
     "Sims 2007). The authors call the founder, Niall of the Nine Hostages, possibly mythological, and the "
     "\"millions of descendants\" often quoted is a rough extrapolation. None of the 508 Iron Age people here "
     "carries M222, though the set has no Iron Age genome from Ireland, where it is most common. Treat the king as "
     "legend, not as a genetic result."),
)

NOT_A_TEST = (
    "In sources of the time, \"Viking\" meant something like a pirate or sea raider: an activity and a way of "
    "life, not an ancestry (Margaryan 2020). \"Celtic\" is a family of languages, and the cultures linked to them "
    "spread by contact as well as by movement; no genetic marker belongs to Celtic speakers, and today's people of "
    "the UK do not form one Celtic genetic group (Leslie 2015).",
    "Every lineage and allele on this page is carried today by millions of people across Europe and beyond. None "
    "of them is specific to Vikings or Celts, and each lineage is far older than the Iron Age.",
    "A Y-DNA or mtDNA lineage follows a single line of ancestors. About 40 generations separate us from the Viking "
    "Age and about 80 from the Iron Age, and a family tree that deep has more ancestor slots than there have ever "
    "been people, so the same ancestors fill many of them and nobody's ancestry can be read from one line.",
    "The comparison sets are the people whose remains happened to survive and be sequenced: 259 from Viking-age "
    "Scandinavia and 508 from Iron Age sites, most of them in southern Britain. They are samples, not \"the "
    "Vikings\" or \"the Celts\".",
)

#: The light colors the page's classes use. The page sets them on `:root`; the main report's section sets them on its
#: own element, so they reach nothing else in the report (which has no dark mode).
_CSS_COLORS = """--page:#f9f9f7;--surface:#fcfcfb;--ink:#0b0b0b;--ink-2:#52514e;--muted:#6b6964;
--grid:#e1e0d9;--axis:#c3c2b7;--ring:rgba(11,11,11,.10);--series-1:#2a78d6;--series-2:#eb6834;--other:#c3c2b7;--link:#1f6bc4;
--accent-wash:rgba(42,120,214,.08);--banner:#fff7e6;--banner-ink:#5c4400;--flag:#b03a2e"""

#: The page's `vk-` class rules: they style nothing but elements carrying those classes, so the main report can use
#: them too. The page's own rules for `body`, the headings and links stay in `_CSS`.
_CSS_CLASSES = """.vk-sub{color:var(--ink-2);margin:0 0 16px}
.vk-banner{background:var(--banner);color:var(--banner-ink);border-radius:10px;padding:12px 16px;font-weight:600}
.vk-card{background:var(--surface);border:1px solid var(--ring);border-radius:12px;padding:16px 18px;margin:12px 0}
.vk-call{font-size:1.5em;font-weight:650;margin:2px 0}
.vk-muted{color:var(--muted);font-size:.88em}
.vk-note{color:var(--ink-2)}
.vk-flag{color:var(--flag);font-weight:600}
table.vk{border-collapse:collapse;width:100%;min-width:560px;font-size:.9em}
table.vk th,table.vk td{border-bottom:1px solid var(--grid);padding:6px 8px;text-align:left;vertical-align:top}
table.vk th{color:var(--ink-2);font-weight:600}
table.vk td.num{font-variant-numeric:tabular-nums}
.vk-tablewrap{overflow-x:auto;margin-top:10px}
.vk-facts{display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:12px}
.vk-facts .vk-card{margin:0}
.vk-facts h3{margin:0 0 6px}
.vk-tag{display:inline-block;background:var(--accent-wash);color:var(--ink);border-radius:999px;padding:1px 9px;
font-size:.8em;margin-left:6px}
ul.vk-list li{margin:6px 0}
.vk-two{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:12px}
.vk-two .vk-card{margin:0}
.vk-path{display:flex;flex-wrap:wrap;gap:6px;margin:8px 0}
.vk-step{border:1px solid var(--ring);border-radius:999px;padding:1px 10px;font-size:.88em;background:var(--surface)}
.vk-step.mixed,.vk-step.unread{border-style:dashed;color:var(--ink-2)}
.vk-folk{border-left:3px solid var(--axis);padding:4px 0 4px 12px;margin:10px 0}
details.vk-numbers{margin-top:10px}details.vk-numbers summary{cursor:pointer;color:var(--ink-2)}
"""
_CSS_PRINT = "@media print{.vk-banner{border:1px solid #c3c2b7}}\n"

_CSS = """
<style>
:root{color-scheme:light;""" + _CSS_COLORS + """}
@media (prefers-color-scheme:dark){:root:where(:not([data-theme="light"])){color-scheme:dark;--page:#0d0d0d;
--surface:#1a1a19;--ink:#f0efec;--ink-2:#c3c2b7;--muted:#898781;--grid:#2c2c2a;--axis:#383835;
--ring:rgba(255,255,255,.10);--series-1:#3987e5;--series-2:#d95926;--link:#6aaeff;--other:#52514e;--accent-wash:rgba(57,135,229,.12);
--banner:#2b2410;--banner-ink:#f3d58a;--flag:#e66767}}
:root[data-theme="dark"]{color-scheme:dark;--page:#0d0d0d;--surface:#1a1a19;--ink:#f0efec;--ink-2:#c3c2b7;
--muted:#898781;--grid:#2c2c2a;--axis:#383835;--ring:rgba(255,255,255,.10);--series-1:#3987e5;--series-2:#d95926;--link:#6aaeff;
--other:#52514e;--accent-wash:rgba(57,135,229,.12);--banner:#2b2410;--banner-ink:#f3d58a;--flag:#e66767}
body{margin:0;background:var(--page);color:var(--ink);font:15px/1.55 system-ui,-apple-system,"Segoe UI",sans-serif}
.vk-wrap{max-width:960px;margin:0 auto;padding:28px 16px 40px}
h1{font-size:1.9em;margin:0 0 4px;letter-spacing:-.01em}
h2{font-size:1.25em;margin:34px 0 10px}
h3{font-size:1.02em;margin:16px 0 6px}
""" + _CSS_CLASSES + """a{color:var(--link,var(--series-1));overflow-wrap:anywhere}
""" + _CSS_PRINT + ch.CSS + "</style>"

#: The main report's Ancient DNA section: the page's classes, with its colors set on the section alone. Marked
#: `data-section-only`, so a page built from the main report (the consolidated economics page) leaves it out.
_SECTION_CSS = ('<style data-section-only="ancient-dna">.vk-embed{' + _CSS_COLORS + "}\n"
                + _CSS_CLASSES + _CSS_PRINT + ch.CSS + "</style>")

_SOURCE_TEXT = {"reads": "BAM reads", "vcf_record": "VCF record", "chip_record": "chip genotype",
                "vcf_reference_block": "gVCF reference block (homozygous reference)",
                "callable_mask_reference": "reference: inside the callable-region file, no variant called",
                "not_read": "not read"}
_SUPPORT_TEXT = {"mixed": "its markers disagree", "unread": "no marker readable; passed on the way down"}


def _counts(by_group: dict, labels: dict) -> str:
    return "; ".join(f"{labels.get(g, g)} {n} of {total}" for g, (n, total) in by_group.items() if total)


def _reads_banner(reads: dict) -> str:
    if not reads.get("attached"):
        return ('<div class="vk-card vk-note"><strong>No alignment given.</strong> Every genotype below comes from '
                'the variant file. Run with <code>--bam</code> and the page reads trait markers, the Y chromosome and '
                'the mitochondrial panel straight from the reads, including reference genotypes a variant-only VCF '
                'never lists.</div>')
    identity = reads.get("identity")
    caveat = ("" if identity in (None, "match") else
              f' The identity check between the BAM and the VCF was <strong>{_esc(identity)}</strong>, so read-based '
              f'calls carry that caveat.')
    return ('<div class="vk-card vk-note"><strong>Alignment attached.</strong> Trait markers, Y-chromosome branches '
            'below the main report\'s call and the mitochondrial panel are read from the BAM where it has enough '
            f'confidently placed reads (mapping quality 50 or more); each call says where it came from.{caveat}</div>')


def _reference_html(panels: dict) -> str:
    v, c = panels["viking"]["reference"], panels["celtic"]["reference"]
    countries = ", ".join(f"{g} ({v['people'].get(g, 0)})" for g in v["groups"])
    vlo, vhi = v["dates_ce"]
    groups = ", ".join(f"{c['labels'].get(g, g)} ({c['people'].get(g, 0)})" for g in c["groups"] if c["people"].get(g))
    clo, chi = c["dates_ce"]
    return ('<h2>Who you are being compared with</h2><div class="vk-two">'
            f'<div class="vk-card"><h3>Viking-age Scandinavia</h3>{v["n_individuals"]} people excavated at Viking-age '
            f'sites in {_esc(countries)}, dated about {_esc(ch._year(vlo))} to {_esc(ch._year(vhi))}, with genomes '
            'published by Margaryan et al. (2020), Krzewińska et al. (2018) and Rodríguez-Varela et al. (2023).</div>'
            f'<div class="vk-card"><h3>Celtic-speaking Iron Age Europe</h3>{c["n_individuals"]} people from Iron Age '
            f'sites in places and cultures linked to Celtic speech: {_esc(groups)}, dated about {_esc(ch._year(clo))} '
            f'to {_esc(ch._year(chi))}. Most are from southern Britain. The resource holds no Iron Age genomes from '
            'Ireland, and only two Picts.</div></div>'
            '<p class="vk-note">Both sets come from the Allen Ancient DNA Resource. Each comparison shows how common '
            'your lineage or allele was among these people. It does not show whether you descend from them. The '
            'allele trajectories also use earlier and later people from Scandinavia and from Britain and Ireland.</p>')


def _y_head(y: dict) -> str:
    if y["status"] != "compared":
        return (f'<div class="vk-muted">Your Y-DNA lineage</div><div class="vk-call">Not compared</div>'
                f'<p class="vk-note">{_esc(y.get("note", ""))}</p>')
    deep = y.get("deep")
    name = y.get("clade_name") or y["lineage"]
    call = f"{y['lineage']}-{name}" if name and name != y["lineage"] else y["lineage"]
    conf = f", {y['confidence']} confidence" if y.get("confidence") else ""
    head = (f'<div class="vk-muted">Your Y-DNA lineage</div><div class="vk-call">{_esc(call)}</div>'
            f'<div class="vk-muted">Main report call {_esc(y["call"])}{_esc(conf)}; lineage marker '
            f'{_esc(y.get("defining_marker") or "-")}'
            f'{"; branch " + _esc(y["clade"]) + " in the published tree" if y.get("clade") else ""}.</div>')
    if deep:
        steps = "".join(
            f'<span class="vk-step {s["support"]}" title="{_esc(s["clade"])}: {s["derived"]} marker(s) derived, '
            f'{s["ancestral"]} ancestral">{_esc(s["name"] or s["clade"])}'
            f'{" (" + _SUPPORT_TEXT[s["support"]] + ")" if s["support"] in _SUPPORT_TEXT else ""}</span>'
            for s in y["path"])
        kept = len(deep.get("confirmed_path") or [])
        head += (f'<p class="vk-note">Read from the BAM below the main report&rsquo;s call ({_esc(y["start_name"])}): '
                 f'{deep["positions_read"]:,} chrY positions read, {deep["bases_from_reads"]:,} with enough reads. '
                 f'Each step is a branch whose markers the reads show derived; a dashed step is one the walk passed '
                 f'through because a branch below it reads derived.</p><div class="vk-path">{steps}</div>')
        if deep.get("beyond"):
            head += ('<p class="vk-muted">The last step shown has a single derived marker against more ancestral '
                     'ones, so the comparison stops at the branch above it.</p>' if kept else "")
        if deep.get("budget_reached"):
            head += '<p class="vk-muted">The walk stopped at its read budget, so a deeper branch is not ruled out.</p>'
    else:
        head += ('<p class="vk-note">From the main report&rsquo;s Y-DNA call. With <code>--bam</code>, this page can '
                 'follow the branch further down using the reads.</p>')
    if "M222" in y.get("folklore", []):
        head += ('<div class="vk-folk"><span class="vk-tag">Folklore</span> Your branch includes M222, the lineage a '
                 '2006 study linked to Irish surnames that claim descent from the Uí Néill dynasty and its legendary '
                 'founder, Niall of the Nine Hostages. The surname pattern is a genetic finding; the link to a '
                 'particular king is legend, not something DNA can show.</div>')
    return head


def _ladder_html(panels: dict, h: str = "h3") -> str:
    v, c = panels["viking"]["paternal"].get("ladder") or [], panels["celtic"]["paternal"].get("ladder") or []
    if not v and not c:
        return ""
    by = {r["clade"]: r for r in c}
    rows = "".join(
        f'<tr><td><strong>{_esc(r["marker"] or r["clade"])}</strong><div class="vk-muted">{_esc(r["clade"])}</div>'
        f'</td><td class="num">{r["n"]} of {r["of"]}</td>'
        f'<td class="num">{by[r["clade"]]["n"] if r["clade"] in by else "-"} of '
        f'{by[r["clade"]]["of"] if r["clade"] in by else "-"}</td></tr>' for r in v)
    return (f'<{h}>Your branch, step by step</{h}><div class="vk-tablewrap"><table class="vk"><thead><tr>'
            '<th>Branch</th><th>Viking-age men</th><th>Celtic-speaking Iron Age men</th></tr></thead>'
            f'<tbody>{rows}</tbody></table></div><p class="vk-muted">Each count is the men whose call reaches the '
            'branch, out of the men whose calls go past the branch above it (so it is known which side of that split '
            'they fall on). Many ancient calls stop early because low-coverage genomes miss the deeper markers.</p>')


def _shared_html(men: list[dict], who: str, h: str = "h3") -> str:
    if not men:
        return ""
    rows = "".join(f'<tr><td>{_esc(m["shared_name"] or m["shared"])}</td><td>{_esc(m["call"])}</td>'
                   f'<td>{_esc(m["locality"])}, {_esc(m["group"] if m["group"] != m["country"] else m["country"])}'
                   f'</td><td>{_esc(m["date"])}</td></tr>' for m in men)
    return (f'<{h}>{_esc(who)} on your deepest shared branch</{h}><div class="vk-tablewrap"><table class="vk">'
            '<thead><tr><th>Shared branch</th><th>Y call</th><th>Where</th><th>Date</th></tr></thead>'
            f'<tbody>{rows}</tbody></table></div>')


def _paternal_html(result: dict, level: int = 2) -> str:
    """The father's-line block, headed at `level` (2 on the page, 3 in the main report); its cards use the next."""
    hb, hc = f"h{level}", f"h{level + 1}"
    y, panels = result["you"]["y"], result["panels"]
    mine = {y["lineage"]} if y["status"] == "compared" else set()
    cols = []
    for key, who, tone in (("viking", "Viking-age men", "s1"), ("celtic", "Celtic-speaking Iron Age men", "s2")):
        p = panels[key]["paternal"]
        chart = ch.bars(ch.fold(p["distribution"], 6, mine), mine, p["n_classified"], "men", y.get("lineage") or "",
                        tone)
        text = ""
        if p.get("status") == "compared":
            text = (f'<p><strong>{p["n"]} of {p["n_classified"]} ({ch.pct(p["share"])})</strong> carried '
                    f'{_esc(y["lineage"])}. '
                    f'{_esc(_counts(p["by_group"], panels[key]["reference"]["labels"]))}.</p>')
        cols.append(f'<div class="vk-card"><{hc}>{_esc(who)}</{hc}>{text}<div class="vk-muted">Y-DNA lineages of '
                    f'{p["n_classified"]} men (of {p["n_males"]} men in the set; the others had no usable lineage '
                    f'call).</div>{chart}</div>')
    shared = (_shared_html(panels["viking"]["paternal"].get("shared_men", []), "Viking-age men", hc) +
              _shared_html(panels["celtic"]["paternal"].get("shared_men", []), "Iron Age men", hc))
    note = ('<p class="vk-muted">A shared branch means a common paternal ancestor somewhere above both men, usually '
            'long before either lived; it is not a family relationship.</p>' if shared else "")
    return (f'<{hb}>Father&rsquo;s line: Y-DNA</{hb}><div class="vk-card">{_y_head(y)}</div>'
            f'<div class="vk-two">{"".join(cols)}</div>'
            f'<div class="vk-card">{_ladder_html(panels, hc)}{shared}{note}</div>' if y["status"] == "compared" else
            f'<{hb}>Father&rsquo;s line: Y-DNA</{hb}><div class="vk-card">{_y_head(y)}</div>'
            f'<div class="vk-two">{"".join(cols)}</div>')


def _maternal_html(result: dict, level: int = 2) -> str:
    """The mother's-line block, headed at `level` (2 on the page, 3 in the main report); its cards use the next."""
    hb, hc = f"h{level}", f"h{level + 1}"
    m, panels = result["you"]["mt"], result["panels"]
    if m["status"] == "compared":
        if m.get("source") == "reads":
            src = f"read from the BAM at {m.get('reads_positions')} of the 20 panel positions"
            if m.get("file_call") and m["file_call"] != m["call"]:
                src += f"; the variant file alone gave {m['file_call']}"
        else:
            src = "from the variant file"
        deeper = (f" The branches below {m['lineage']} could not be tested, so the comparison stays at "
                  f"{m['lineage']}." if m.get("under_resolved") else "")
        full = m.get("full_call") or {}
        if full.get("haplogroup"):
            tree = (full.get("tree") or "").replace("phylotree-rcrs@", "PhyloTree ")
            finer = (f'This engine places the maternal line with a 20-position panel. The read scan named the whole-genome '
                     f'haplogroup from the same BAM: {_esc(full["haplogroup"])} ({_esc(", ".join(x for x in (full.get("tool"), tree) if x))}). '
                     f'The comparison below stays at {_esc(m["lineage"])}, the panel&rsquo;s call.')
        else:
            finer = ('This engine places the maternal line with a 20-position panel. A BAM holds the whole mitochondrial '
                     'sequence, so a full haplogroup (for example H1a1) needs only a published mitochondrial tree; that call '
                     'is not made here yet.')
        shown = m.get("reported") or m["lineage"]          # the whole-genome call where stage 6 chose it (2026-11-12)
        at = f" (compared at {m['lineage']})" if m.get("reported") else ""
        head = (f'<div class="vk-muted">Your mtDNA lineage{_esc(at)}</div><div class="vk-call">{_esc(shown)}</div>'
                f'<div class="vk-muted">Panel call {_esc(m["call"])}, {_esc(m.get("confidence") or "unstated")} confidence, '
                f'{_esc(src)}.{_esc(deeper)}</div><p class="vk-muted">{finer}</p>') if m.get("reported") else (
                f'<div class="vk-muted">Your mtDNA lineage</div><div class="vk-call">{_esc(shown)}</div>'
                f'<div class="vk-muted">Call {_esc(m["call"])}, {_esc(m.get("confidence") or "unstated")} confidence, '
                f'{_esc(src)}.{_esc(deeper)}</div><p class="vk-muted">{finer}</p>')
    else:
        head = (f'<div class="vk-muted">Your mtDNA lineage</div><div class="vk-call">Not compared</div>'
                f'<p class="vk-note">{_esc(m.get("note", ""))}</p>')
    cols = []
    for key, who, tone in (("viking", "Viking-age people", "s1"), ("celtic", "Celtic-speaking Iron Age people", "s2")):
        p = panels[key]["maternal"]
        members = set(p.get("members") or [])
        chart = ch.bars(ch.fold(p["distribution"], 7, members), members, p["n_classified"], "people",
                        m.get("lineage") or "", tone)
        text = ""
        if p.get("status") == "compared":
            inc = (f" (counting {', '.join(sorted(members - {m['lineage']}))} as part of {m['lineage']})"
                   if members - {m["lineage"]} else "")
            subs = ", ".join(f"{s['label']} ({s['n']})" for s in p.get("subclades", [])[:8])
            text = (f'<p><strong>{p["n"]} of {p["n_classified"]} ({ch.pct(p["share"])})</strong> belonged to '
                    f'{_esc(m["lineage"])}{_esc(inc)}. '
                    f'{_esc(_counts(p["by_group"], panels[key]["reference"]["labels"]))}.</p>'
                    f'<p class="vk-note">Within {_esc(m["lineage"])}: {_esc(subs)}.</p>')
        cols.append(f'<div class="vk-card"><{hc}>{_esc(who)}</{hc}>{text}<div class="vk-muted">mtDNA lineages of '
                    f'{p["n_classified"]} people (of {p["n_individuals"]}).</div>{chart}</div>')
    return (f'<{hb}>Mother&rsquo;s line: mtDNA</{hb}><div class="vk-card">{head}</div>'
            f'<div class="vk-two">{"".join(cols)}</div>')


def _call_text(mk: dict) -> str:
    c = mk["call"]
    if c.get("copies") is None:
        return f'<span class="vk-muted">{_esc(_SOURCE_TEXT["not_read"])}: {_esc(c.get("why", ""))}</span>'
    n = c["copies"]
    head = f'{_esc(c["genotype"])}: {n} cop{"y" if n == 1 else "ies"} of {_esc(mk["effect_allele"])}'
    if c["source"] == "reads":
        counts = c["reads"]["counts"]
        detail = (f'BAM reads ({c["reads"]["depth"]}: {mk["effect_allele"]} {counts.get(mk["effect_allele"], 0)}, '
                  f'{mk["other_allele"]} {counts.get(mk["other_allele"], 0)})')
        if c.get("conflict"):
            detail += (f'; <span class="vk-flag">the variant file says {_esc(c.get("file_genotype"))}, so check this '
                       'site</span>')
        elif c.get("file_copies") is not None:
            detail += "; the variant file agrees"
        return f'{head}<div class="vk-muted">{detail}</div>'
    label = _SOURCE_TEXT.get(c["source"], c["source"])
    if c.get("reads") is not None:
        label = f"variant file only ({label}); reads not used: {c['reads'].get('why', '')}"
    elif c.get("why"):
        label += f" ({c['why']})"
    return f'{head}<div class="vk-muted">{_esc(label)}</div>'


def _freq_cell(f: dict | None) -> str:
    if not f or f.get("freq") is None:
        return '<td class="num">-</td>'
    lo, hi = f["ci95"]
    return (f'<td class="num">{ch.pct(f["freq"])}<div class="vk-muted">{ch.pct(lo)} to {ch.pct(hi)}, '
            f'{f["n"]} reads</div></td>')


def _marker_table(markers: list[dict], personal: bool = True) -> str:
    rows = []
    for mk in markers:
        a = mk.get("ancient") or {}
        pd = " / ".join(ch.pct(mk["present_day"][k]) for k in ch.PRESENT_DAY_SHORT)
        mine = f'<td>{_call_text(mk)}</td>' if personal else ""
        rows.append(f'<tr><td><strong>{_esc(mk["trait"])}</strong><div class="vk-muted">{_esc(mk["gene"])} '
                    f'{_esc(mk["rsid"])}, allele {_esc(mk["effect_allele"])}</div></td>{mine}'
                    f'{_freq_cell(a.get("viking"))}{_freq_cell(a.get("britain_ia"))}'
                    f'{_freq_cell(a.get("continent_ia"))}<td class="num">{pd}</td></tr>')
    head = ("<tr><th>Trait (marker)</th>" + ("<th>Your genome</th>" if personal else "") +
            "<th>Viking Age</th><th>Iron Age Britain</th><th>Iron Age continent</th>"
            f"<th>Present day ({' / '.join(ch.PRESENT_DAY_SHORT.values())})</th></tr>")
    return (f'<div class="vk-tablewrap"><table class="vk"><thead>{head}</thead><tbody>{"".join(rows)}</tbody>'
            '</table></div><p class="vk-muted">Iron Age continent: Gaul, Celtiberians, Hallstatt and La Tène pooled. '
            'Ancient columns are shares of reads with a 95% interval.</p>')


def _evidence_list(markers: list[dict]) -> str:
    return "<ul class=\"vk-list\">" + "".join(
        f'<li><strong>{_esc(mk["gene"])} {_esc(mk["rsid"])}:</strong> {_esc(mk["evidence"])} '
        f'<span class="vk-muted">({_esc(mk["sources"])})</span></li>' for mk in markers) + "</ul>"


def _traits_html(markers: list[dict]) -> str:
    traits = [m for m in markers if m["category"] == "trait"]
    return ('<h2>Famous trait genes, then and now</h2><div class="vk-card">'
            '<p class="vk-note">Variants that ancient-DNA studies have followed through time, read from your genome. '
            'Most low-coverage ancient genomes give one sequencing read per person at a site, so each ancient '
            'frequency is the share of those reads that carried the allele; early-period samples are small, and '
            'ancient-DNA damage and reference bias can nudge single reads. Carrying an allele is not a prediction of '
            'how anyone looks or what they can digest: other genes and the environment matter too.</p>'
            f'{ch.then_now(traits)}{_marker_table(traits)}'
            '<h3>Through time: Scandinavia and Britain and Ireland</h3>'
            f'{ch.trajectories(traits)}<h3>What the studies found</h3>{_evidence_list(traits)}</div>')


def _medical_html(markers: list[dict]) -> str:
    medical = [m for m in markers if m["category"] == "medical"]
    if not medical:
        return ""
    off_panel = [m for m in medical if not m["on_1240k"]]
    today = {m["rsid"]: ", ".join(f"{s} {ch.pct(m['present_day'][k])}" for k, s in ch.PRESENT_DAY_SHORT.items())
             for m in off_panel}
    missing = "".join(f'<p class="vk-note">{_esc(m["trait"])} ({_esc(m["rsid"])}) is not on the capture panel most '
                      'ancient genomes were sequenced with, so it has no ancient frequency here; today it is at '
                      f'{_esc(today[m["rsid"]])}.</p>' for m in off_panel)
    return ('<h2>Red hair and the &ldquo;Celtic curse&rdquo;: population history only</h2><div class="vk-card">'
            '<p class="vk-note"><strong>These markers have medical meaning, so this page never reads them from your '
            'genome.</strong> The MC1R red-hair alleles are also associated with a higher risk of melanoma, and HFE '
            'C282Y is the main hemochromatosis (iron overload) allele, nicknamed the &ldquo;Celtic curse&rdquo; '
            'because it is most common in Ireland and north-west Europe. The main report covers your own MC1R result '
            'in its traits section (&ldquo;Hair color / skin (MC1R)&rdquo;) and HFE in its &ldquo;HFE '
            'hemochromatosis&rdquo; section; questions about either belong with a doctor, not with this page.</p>'
            '<p class="vk-note">The &ldquo;Celtic curse&rdquo; is older than any Celtic-speaking society: a Bronze '
            'Age man buried on Rathlin Island about 2000 BC carried C282Y (Cassidy 2016), and across West Eurasia the '
            'allele was favored by selection between about 5,000 and 2,000 years ago (Akbari 2026). Neither a Celtic '
            'nor a Viking origin is supported. Today it is on about 1 in 10 Irish chromosomes (Byrnes 2001; '
            'Merryweather-Clarke 1997). About 1 in 22 white British UK Biobank participants report natural red hair '
            '(Morgan 2018).</p>'
            f'{_marker_table([m for m in medical if m["on_1240k"]], personal=False)}{missing}'
            f'{ch.trajectories([m for m in medical if m["on_1240k"]], h="h3")}{_evidence_list(medical)}</div>')


def _history_html(markers: list[dict]) -> str:
    history = [m for m in markers if m["category"] == "history"]
    if not history:
        return ""
    return ('<h2>Selection signals through time</h2><div class="vk-card">'
            '<p class="vk-note">Genes near diet and immunity where ancient-DNA studies report changes over time. They '
            'are shown as population history only: this page does not read them from your genome, and nothing here '
            'says anything about anyone\'s health.</p>'
            f'{ch.trajectories(history, h="h3")}{_evidence_list(history)}</div>')


def _facts(title: str, findings) -> str:
    cards = "".join(
        f'<div class="vk-card"><h3>{_esc(h)}</h3><div class="vk-note">{_esc(t)}</div></div>' for h, t in findings)
    return f'<h2>{_esc(title)}</h2><div class="vk-facts">{cards}</div>' if cards else ""


def _method_html(result: dict) -> str:
    v, c = result["panels"]["viking"]["reference"], result["panels"]["celtic"]["reference"]
    pubs = lambda ref: "; ".join(f"{k} ({n})" for k, n in ref["publications"].items())   # noqa: E731
    sources = "".join(f'<li>{_esc(t)} <a href="{_esc(u)}" rel="noopener">{_esc(u)}</a></li>' for t, u in SOURCES)
    return ('<h2>How this page was made</h2><div class="vk-card"><ul class="vk-list">'
            '<li><strong>Viking-age set:</strong> Allen Ancient DNA Resource v66.p1 (CC0 1.0). Rows from Denmark, '
            'Norway and Sweden in groups labeled Viking, dated 650 to 1100 CE, with the resource&rsquo;s quality '
            'assessment &ldquo;Pass&rdquo;; one row per person, and one of each close-relative pair dropped. '
            f'Publications: {_esc(pubs(v))}.</li>'
            '<li><strong>Celtic-speaking Iron Age set:</strong> the same resource and rules, for Iron Age rows from '
            'Britain, France (Gaul) and Celtiberian Spain, rows of the Hallstatt and La Tène cultures in central '
            f'Europe, and early medieval Picts. Publications, as the resource abbreviates them (Fischer et al. 2022 '
            f'appears as FisherPruvostiScience2022): {_esc(pubs(c))}.</li>'
            '<li><strong>Through time:</strong> the resource&rsquo;s other rows from Scandinavia and from Britain, '
            'Ireland and the Isle of Man with a &ldquo;Pass&rdquo; assessment, grouped by date.</li>'
            '<li><strong>Lineages:</strong> Y-DNA calls as the resource gives them (a curator&rsquo;s call where it '
            'has one, otherwise the deeper of its automatic terminal-marker and ISOGG calls placed on the '
            'engine&rsquo;s published tree), and mtDNA calls as curated in the resource. Branches are compared by '
            'their published ISOGG names.</li>'
            '<li><strong>Your genotypes:</strong> from the BAM when one is given (confidently placed reads, a depth '
            'minimum and allele-fraction bands for each genotype), otherwise from the variant file; each call is '
            'labeled with its source.</li>'
            '<li><strong>Present day:</strong> 1000 Genomes has no Scandinavian or Irish population. CEU (Utah '
            'residents of north-west European ancestry) and GBR (England and Scotland) are the closest groups, FIN is '
            'Finnish (a Uralic-speaking population), IBS is Spanish, and gnomAD non-Finnish Europeans is a broad '
            'European average.</li>'
            '<li><strong>Not included:</strong> no score of any kind, no ancestry percentage and no health '
            'interpretation. This page is never used by the economic analysis.</li>'
            f'</ul><div class="vk-muted"><strong>Sources</strong></div><ul class="vk-list vk-muted">{sources}</ul>'
            '<div class="vk-muted">Data files: data/ancient_dna/ (viking_people.tsv, celtic_people.tsv, markers.tsv, '
            'timeline.tsv, scandinavia_periods.tsv, britain_periods.tsv, y_names.tsv). Research notes: '
            'docs/research/ancient_dna/README.md.</div></div>')


def render_ancient_dna_html(result: dict, file_label: str = "") -> str:
    """The whole `ancient_dna.html` document for one genome."""
    title = "Ancient DNA, Just for Fun" + (f" | {file_label}" if file_label else "")
    head = (f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" '
            f'content="width=device-width,initial-scale=1"><title>{_esc(title)}</title>{_CSS}</head><body>')
    if not result or not result.get("available"):
        reason = (result or {}).get("reason", "the comparison could not be made")
        return (f'{head}<div class="vk-wrap"><h1>Ancient DNA, Just for Fun</h1><p class="vk-note">The ancient-DNA '
                f'comparison is not available: {_esc(reason)}.</p></div></body></html>')
    caveats = "".join(f"<li>{_esc(t)}</li>" for t in NOT_A_TEST)
    return (
        f'{head}<div class="vk-wrap" id="ancient-dna">'
        '<h1>Ancient DNA, Just for Fun</h1>'
        '<p class="vk-sub">How your family lines and some famous trait genes compare with people buried in '
        'Viking-age Scandinavia and at Iron Age sites linked to Celtic speech, and how those genes changed over '
        '10,000 years.</p>'
        f'<div class="vk-banner" role="note">{_esc(result["disclaimer"])}</div>'
        f'{_reads_banner(result.get("reads") or {})}{_reference_html(result["panels"])}'
        f'{_paternal_html(result)}{_maternal_html(result)}'
        f'{_traits_html(result["markers"])}{_medical_html(result["markers"])}{_history_html(result["markers"])}'
        f'{_facts("What the Viking-age genomes showed", VIKING_FINDINGS)}'
        f'{_facts("What the Celtic-speaking Iron Age genomes showed", CELTIC_FINDINGS)}'
        f'<h2>Why this is not a Viking or Celtic test</h2><div class="vk-card"><ul class="vk-list">{caveats}</ul></div>'
        f'{_method_html(result)}'
        '</div></body></html>')


def render_ancient_dna_section(result: dict | None) -> str:
    """The main report's Ancient DNA section, placed after Deep Ancestry: the father's and mother's lines against the
    Viking-age and Celtic-speaking Iron Age sets, with the page's disclaimer and caveats. The trait genes, the history
    notes and the method stay on `ancient_dna.html`, so nothing here reads a marker with a medical meaning. Empty
    when the comparison was not made."""
    if not result or not result.get("available"):
        return ""
    caveats = "".join(f"<li>{_esc(t)}</li>" for t in NOT_A_TEST)
    return (
        f'<section class="ancient-dna-section vk-embed" id="ancient-dna" style="margin:8px 0">{_SECTION_CSS}'
        '<h2 style="font-size:1.35em;border-bottom:2px solid #e3e8ee;padding-bottom:4px;color:#12467a">'
        'Ancient DNA: Viking Age and Celtic Iron Age</h2>'
        '<p class="vk-sub">Just for fun: how your father&rsquo;s and mother&rsquo;s lines compare with people buried in '
        'Viking-age Scandinavia and at Iron Age sites linked to Celtic speech. This compares your Y-DNA and mtDNA '
        'lineages only, a different method from the ancient-population affinity in Deep Ancestry above.</p>'
        # the page's disclaimer, said of this section rather than of the page
        f'<div class="vk-banner" role="note">{_esc(result["disclaimer"].replace("This page", "This section", 1))}'
        '</div>'
        f'{_paternal_html(result, 3)}{_maternal_html(result, 3)}'
        f'<h3>Why this is not a Viking or Celtic test</h3><div class="vk-card"><ul class="vk-list">{caveats}</ul></div>'
        '<p class="vk-note">The trait genes, how they changed over 10,000 years, and the method are on the separate '
        'ancient-DNA page (ancient_dna.html), saved in the same folder as this report.</p></section>')
