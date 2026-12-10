# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One person's coordinates from the program's genotype frame (`ancestry/pc_projection.py`, X1). A SYNTHETIC PANEL AND PEOPLE, NOT REAL ONES."""
from __future__ import annotations

import numpy as np
import pandas as pd

from ancestry import pc_model as M
from ancestry import pc_panel as P
from ancestry import pc_projection as PP


def _world(n=120, m=1500, seed=11):
    rng = np.random.default_rng(seed)
    anc = rng.uniform(0.15, 0.85, m)
    pops = {"EUR": rng.beta(anc * 19, (1 - anc) * 19), "AFR": rng.beta(anc * 19, (1 - anc) * 19)}
    g = np.vstack([rng.binomial(2, pops["EUR"], (n // 2, m)), rng.binomial(2, pops["AFR"], (n // 2, m))]).astype(np.int8)
    freq = np.clip(g.mean(axis=0) / 2, 0.06, 0.94)
    ref = rng.choice(list("AC"), m)
    alt = np.where(ref == "A", "G", "T")
    pos38 = np.arange(10_000, 10_000 + 20 * m, 20, dtype=np.int32)
    panel = P.PcPanel(meta={"shrinkage": [1.0, 0.9, 0.8, 0.7]}, chrom=np.full(m, 1, dtype=np.int8), pos37=(pos38 - 503).astype(np.int32), pos38=pos38, ref=ref, alt=alt, rsid=np.array([""] * m),
                      alt_freq=freq.astype(np.float32), genotypes=g, samples=np.array([f"S{i}" for i in range(n)]), superpop=np.repeat(["EUR", "AFR"], n // 2), pop=np.repeat(["GBR", "YRI"], n // 2))
    person = rng.binomial(2, pops["AFR"]).astype(float)
    return panel, person


def _frame(panel, dos, build="grch38", keep=1.0, seed=0):
    rng = np.random.default_rng(seed)
    pos = panel.pos38 if build == "grch38" else panel.pos37
    rows = []
    for i in range(panel.n_snps):
        if np.isnan(dos[i]) or rng.random() > keep:
            continue
        a = [panel.ref[i], panel.alt[i]]
        rows.append({"chrom": "1", "pos": int(pos[i]), "genotype": "".join(sorted([a[0]] * (2 - int(dos[i])) + [a[1]] * int(dos[i])))})
    df = pd.DataFrame(rows)
    df.attrs["build"] = build
    return df


def test_a_frame_gives_the_same_coordinates_as_projecting_its_dosages_directly(monkeypatch):
    panel, dos = _world()
    monkeypatch.setattr(P, "load", lambda path=None: panel)
    got = PP.person_pcs(_frame(panel, dos), 3)
    want = M.project(panel.model(), dos, 3, unshrink=True)
    assert got.available and np.allclose(got.pcs, want.pcs) and got.n_used == want.n_used == panel.n_snps
    assert got.as_dict()["n_snps_read"] == panel.n_snps and len(got.as_dict()["pcs"]) == 3


def test_the_build_of_the_frame_decides_which_positions_are_read_and_an_unknown_build_tries_both(monkeypatch):
    panel, dos = _world()
    monkeypatch.setattr(P, "load", lambda path=None: panel)
    f38 = _frame(panel, dos, "grch38")
    r38 = PP.person_pcs(f38, 3)
    assert r38.available and r38.build == "grch38" and r38.n_used == panel.n_snps and r38.n_pcs == 3
    f37 = _frame(panel, dos, "grch37")
    r37 = PP.person_pcs(f37, 3)
    assert r37.available and r37.build == "grch37" and np.allclose(r37.pcs, r38.pcs)
    f37.attrs.pop("build")
    assert PP.person_pcs(f37, 3).build == "grch37", "no build recorded: both are tried and the one that reads more is used"


def test_a_person_with_some_snps_unread_lands_near_the_one_with_all(monkeypatch):
    panel, dos = _world()
    monkeypatch.setattr(P, "load", lambda path=None: panel)
    full = PP.person_pcs(_frame(panel, dos), 3)
    part = PP.person_pcs(_frame(panel, dos, keep=0.4, seed=2), 3)
    assert part.available and 0.3 < part.n_used / part.n_panel < 0.5
    spread = panel.model().ref_pcs[:, :3].std(axis=0)
    assert abs(part.pcs[0] - full.pcs[0]) < 0.15 * spread[0], "the component that separates the two populations is read almost as well from 40% of the SNPs"


def test_the_shrinkage_stored_in_the_panel_is_divided_out():
    panel, dos = _world()
    m = panel.model()
    assert m.shrinkage is not None and list(np.round(m.shrinkage[:4], 2)) == [1.0, 0.9, 0.8, 0.7]


def test_no_panel_and_too_few_snps_are_answered_with_a_reason(monkeypatch, tmp_path):
    panel, dos = _world()
    monkeypatch.setattr(P, "load", lambda path=None: None)
    r = PP.person_pcs(_frame(panel, dos), 3)
    assert not r.available and "not installed" in r.reason
    monkeypatch.setattr(P, "load", lambda path=None: panel)
    sparse = PP.person_pcs(_frame(panel, dos, keep=0.01, seed=5), 3)
    assert not sparse.available and "needs at least" in sparse.reason and sparse.n_used > 0
    empty = PP.person_pcs(pd.DataFrame({"genotype": ["AG"]}), 3)
    assert not empty.available and "none of the reference panel's SNPs" in empty.reason


def test_the_answer_is_kept_for_the_same_frame(monkeypatch):
    panel, dos = _world()
    calls = []
    monkeypatch.setattr(P, "load", lambda path=None: calls.append(1) or panel)
    f = _frame(panel, dos)
    a, b = PP.person_pcs(f, 3), PP.person_pcs(f, 3)
    assert a is b and len(calls) == 1
    assert PP.person_pcs(f, 4) is not a, "another setting is another answer"
