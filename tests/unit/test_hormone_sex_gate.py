# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A sex stratum the registry states must be a gate, not a footnote.

Every registry entry declares the sex in which its effect was measured,
and until this test existed nothing consulted that field. The stakes are
specific: Ruth 2020 puts the cross-sex genetic correlation for
testosterone at 0.001, so applying a male-derived testosterone effect to a
female genome is not a weaker inference, it is an unrelated one. SHBG at
0.83 is the single exception, and it is an exception per phenotype rather
than per variant, which is why the stratum is stored per registry row.
"""
from __future__ import annotations

import pytest

from wellness.hormone_genetics import HORMONE_VARIANTS
from wellness.hormone_reconciliation import (INSUFFICIENT_EVIDENCE,
                                             SEX_NOT_APPLICABLE, reconcile)


def _finding(**kw) -> dict:
    base = dict(rsid="rsX", gene="G", trait="total testosterone (ng/dl)",
                status="interpreted", effect_allele_dose=1,
                expected_direction="higher", tier="B", studied_sex="male")
    base.update(kw)
    return base


@pytest.mark.parametrize("sex", ["female", "F", "f"])
def test_a_male_only_effect_is_refused_for_a_female_subject(sex) -> None:
    r = reconcile(_finding(), {}, subject_sex=sex)
    assert r["state"] == INSUFFICIENT_EVIDENCE
    assert r["refused_on"] == SEX_NOT_APPLICABLE
    assert "does not transfer" in r["reason"]


@pytest.mark.parametrize("sex", ["male", "M", "m"])
def test_a_male_only_effect_applies_to_a_male_subject(sex) -> None:
    r = reconcile(_finding(), {}, subject_sex=sex)
    assert r.get("refused_on") != SEX_NOT_APPLICABLE


def test_unknown_sex_refuses_a_sex_specific_effect() -> None:
    """Fail closed. An unrecorded sex is not permission to assume one."""
    r = reconcile(_finding(), {}, subject_sex=None)
    assert r["state"] == INSUFFICIENT_EVIDENCE
    assert r["refused_on"] == SEX_NOT_APPLICABLE
    assert "not recorded" in r["reason"]


@pytest.mark.parametrize("sex", ["male", "female", None])
def test_a_both_sexes_effect_is_never_gated(sex) -> None:
    r = reconcile(_finding(studied_sex="both"), {}, subject_sex=sex)
    assert r.get("refused_on") != SEX_NOT_APPLICABLE


def test_a_finding_without_a_stratum_is_not_gated() -> None:
    """Backward compatibility: callers that supply no stratum are not
    silently blocked."""
    f = _finding()
    del f["studied_sex"]
    assert reconcile(f, {}).get("refused_on") != SEX_NOT_APPLICABLE


def test_every_registry_entry_declares_a_usable_stratum() -> None:
    for v in HORMONE_VARIANTS:
        assert v.studied_sex in ("male", "female", "both"), (
            f"{v.rsid} ({v.trait}) declares studied_sex "
            f"{v.studied_sex!r}, which the gate cannot act on"
        )


def test_the_gate_fires_on_the_real_registry() -> None:
    """The male-only testosterone rows must refuse for a female subject."""
    male_only = [v for v in HORMONE_VARIANTS if v.studied_sex == "male"]
    assert male_only, "registry has no sex-specific entries to test"
    for v in male_only:
        f = _finding(rsid=v.rsid, trait=v.trait, studied_sex=v.studied_sex)
        r = reconcile(f, {}, subject_sex="female")
        assert r["refused_on"] == SEX_NOT_APPLICABLE, v.rsid
