# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The reference panel for the principal-component model (`ancestry/pc_panel.py`, X1): its file, its position tables per build, and a person's genotypes at its SNPs. A SYNTHETIC PANEL, NOT REAL PEOPLE."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from ancestry import pc_panel as P


def _panel(n=60, m=400, seed=2) -> P.PcPanel:
    rng = np.random.default_rng(seed)
    freq = rng.uniform(0.1, 0.9, m)
    ref = rng.choice(list("AC"), m)
    alt = np.where(ref == "A", "G", "T")                                # never a complementary pair
    g = rng.binomial(2, freq, size=(n, m)).astype(np.int8)
    pos38 = np.arange(1000, 1000 + 10 * m, 10, dtype=np.int32)
    pos37 = np.where(np.arange(m) % 7 == 0, 0, pos38 - 503).astype(np.int32)   # every seventh SNP has no GRCh37 position
    return P.PcPanel(meta={"build": "test"}, chrom=np.full(m, 1, dtype=np.int8), pos37=pos37, pos38=pos38, ref=ref, alt=alt, rsid=np.array([f"rs{i}" for i in range(m)]),
                     alt_freq=freq.astype(np.float32), genotypes=g, samples=np.array([f"S{i}" for i in range(n)]), superpop=np.repeat(["EUR", "AFR"], n // 2),
                     pop=np.repeat(["GBR", "YRI"], n // 2), prs={"rsid": np.array(["rs1", "rs2"]), "genotypes": np.zeros((n, 2), dtype=np.int8)})


def test_a_panel_written_and_read_back_is_the_same_panel_and_its_decomposition_is_recomputed(tmp_path):
    p = _panel()
    path = tmp_path / "panel.npz"
    P.save(p, path)
    q = P.load(path)
    assert q is not None and q.n_snps == p.n_snps and q.n_samples == p.n_samples and q.meta == {"build": "test"}
    assert np.array_equal(q.genotypes, p.genotypes) and sorted(q.prs) == ["genotypes", "rsid"]
    assert np.allclose(q.model(5).ref_pcs, p.model(5).ref_pcs), "the same matrix gives the same decomposition"


def test_no_file_means_no_panel(tmp_path):
    assert P.load(tmp_path / "absent.npz") is None


def test_the_position_table_is_the_builds_own_and_leaves_out_a_snp_with_no_position_in_it():
    p = _panel(m=70)
    assert len(p.position_table("grch38")) == 70
    t37 = p.position_table("hg19")
    assert len(t37) == 70 - 10 and (t37["pos"] == p.pos37[t37["index"]]).all() and 0 not in set(t37["index"] % 7)


@pytest.mark.parametrize("genotype, expected", [("AG", 1.0), ("GG", 2.0), ("AA", 0.0), ("GA", 1.0), ("A/G", 1.0), ("A|G", 1.0), ("--", np.nan), ("", np.nan), (None, np.nan),
                                                ("AT", np.nan), ("TC", 1.0), ("CC", 2.0), ("TT", 0.0), ("AC", np.nan)])
def test_alt_counts_from_a_genotype_with_a_strand_flip_where_the_letters_are_the_complements(genotype, expected):
    got = P.alt_count(genotype, "A", "G")
    assert (np.isnan(got) and np.isnan(expected)) or got == expected


def test_a_person_is_read_by_chromosome_and_position_in_the_files_own_build_and_unread_snps_stay_missing():
    p = _panel(m=70)
    rows = [{"chrom": "1", "pos": int(p.pos38[1]), "genotype": p.ref[1] + p.alt[1]},                    # a het
            {"chrom": "chr1", "pos": int(p.pos38[2]), "genotype": p.alt[2] * 2},                      # a chr prefix and a hom alt
            {"chrom": "1", "pos": int(p.pos38[3]), "genotype": "--"},                                 # a no-call
            {"chrom": "2", "pos": int(p.pos38[4]), "genotype": p.ref[4] * 2},                         # another chromosome: no match
            {"chrom": "1", "pos": 999_999, "genotype": "AA"}]                                         # not a panel position
    frame = pd.DataFrame(rows, index=[f"r{i}" for i in range(5)])
    d = P.dosage_from_frame(p, frame, "grch38")
    assert d[1] == 1.0 and d[2] == 2.0 and np.isnan(d[3]) and np.isnan(d[4]) and np.isnan(d[0])
    assert int((~np.isnan(d)).sum()) == 2, "only the SNPs the person was read at"
    # the same rows read as GRCh37 positions land nowhere: a position of the other build names another site
    assert int((~np.isnan(P.dosage_from_frame(p, frame, "grch37"))).sum()) == 0


def test_a_file_on_the_other_strand_is_read_through_its_complement_and_a_genotype_that_fits_neither_is_left_unread():
    p = _panel(m=70)
    comp = str.maketrans("ACGT", "TGCA")
    frame = pd.DataFrame([{"chrom": "1", "pos": int(p.pos38[10]), "genotype": (p.ref[10] + p.alt[10]).translate(comp)},
                          {"chrom": "1", "pos": int(p.pos38[11]), "genotype": "AC"}])
    d = P.dosage_from_frame(p, frame, "grch38")
    assert d[10] == 1.0 and np.isnan(d[11])


def test_a_reference_block_row_is_a_read_of_homozygous_reference_only_where_its_base_is_the_panels_reference_allele():
    p = _panel(m=70)
    frame = pd.DataFrame([{"chrom": "1", "pos": int(p.pos38[20]), "genotype": None, "source": "wgs_refblock", "ref_base": p.ref[20]},
                          {"chrom": "1", "pos": int(p.pos38[21]), "genotype": None, "source": "wgs_refblock", "ref_base": "T" if p.ref[21] != "T" else "A"},
                          {"chrom": "1", "pos": int(p.pos38[22]), "genotype": None, "source": "wgs_refblock", "ref_base": None}])
    d = P.dosage_from_frame(p, frame, "grch38")
    assert d[20] == 0.0 and np.isnan(d[21]) and np.isnan(d[22])


def test_a_frame_without_positions_reads_nothing():
    p = _panel(m=70)
    assert np.isnan(P.dosage_from_frame(p, pd.DataFrame({"genotype": ["AG"]}), "grch38")).all()
    assert np.isnan(P.dosage_from_frame(p, pd.DataFrame(), "grch38")).all()
