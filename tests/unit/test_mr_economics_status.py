# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economics reads Mendelian-randomization findings by the status the producer actually gives them.

SYNTHETIC GENOTYPES -- NOT A REAL PERSON. Both MR paths compared with "computed"; `analyze_mr` emits "ok", so no MR
finding ever reached the economics (found 2026-11-12). The rows that now arrive carry the MR refusal (no dollar figure,
no QALY), which `test_flat_constants_refused_at_producers.py` checks.
"""
from __future__ import annotations

import inspect

from econ.totals import health_economics as he
from risk import mendelian_randomization as mr


def test_the_status_the_economics_expects_is_the_one_the_producer_emits():
    src = inspect.getsource(mr.analyze_mr)
    assert f'"status": "{he._MR_STATUS_COMPUTED}"' in src
    assert '"computed"' not in src


def test_no_mr_path_compares_with_the_old_token():
    src = inspect.getsource(he)
    assert 'get("status") != "computed"' not in src
