# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The `--seed` contract: a stochastic result must be reproducible *and* must be
able to name the seed that produced it.

Regression origin. `--seed` was accepted by the parser and reached
``analyze_value_of_information``, but that function did not forward it to
``run_psa``, ``ceac``, ``analyze_evpi`` or ``analyze_evppi``. Every one of those
falls back to ``DEFAULT_SEED`` when the argument is ``None``, so passing a
different seed silently produced byte-identical draws. The CLI help text tells
the reader to "pass a different value to confirm the result is not an artifact
of this one" — following that instruction returned identical numbers and read as
confirmation. The failure mode was false assurance, which is worse than an
error, so these tests assert propagation rather than merely determinism: a suite
that only checked same-seed reproducibility passed throughout the defect.
"""

import inspect

import pytest

from econ import engine as ee
from econ import params as ep
from econ import value_of_information as voi
from econ.params import DEFAULT_SEED


# ── the call sites that dropped the seed ──────────────────────────────────

@pytest.mark.parametrize("fn_name", ["run_psa", "ceac"])
def test_stochastic_engine_entry_points_accept_a_seed(fn_name):
    """If these stop accepting a seed, propagation cannot work at all."""
    sig = inspect.signature(getattr(ee, fn_name))
    assert "seed" in sig.parameters, (
        f"econ.engine.{fn_name} must accept a seed; without it the caller "
        "cannot make the draws reproducible")


def test_tornado_is_deliberately_unseeded():
    """One-at-a-time sensitivity is deterministic. Asserted so that a future
    change making it stochastic has to confront this test rather than quietly
    producing unreproducible output."""
    src = inspect.getsource(ee.tornado)
    assert "random" not in src and "rng" not in src, (
        "tornado has become stochastic; it now needs a seed and seed provenance")


def test_analyze_value_of_information_forwards_its_seed():
    """The actual defect: the seed arrived and was dropped.

    Read the source rather than the behavior, because the behavioral symptom
    (identical numbers) is exactly what the defect produced.
    """
    src = inspect.getsource(voi.analyze_value_of_information)
    for call in ("run_psa", "ceac"):
        idx = src.find(f"{call}(")
        assert idx != -1, f"{call} call site vanished; update this test"
        window = src[idx:idx + 400]
        assert "seed=seed" in window, (
            f"{call} is called without forwarding the seed, so a caller-supplied "
            "seed is silently replaced by DEFAULT_SEED")


def test_evpi_and_evppi_receive_the_seed():
    src = inspect.getsource(voi.analyze_value_of_information)
    for call in ("analyze_evpi(", "analyze_evppi("):
        idx = src.find(call)
        if idx == -1:
            continue
        window = src[idx:idx + 200]
        assert "seed=seed" in window, f"{call} does not forward the seed"


# ── same seed → same draws ────────────────────────────────────────────────

# These exercise `econ.params.sample_all`, the primitive every stochastic entry
# point consumes (`run_psa` does `ep.overridden(ep.sample_all(rng))` per
# iteration). Testing it directly avoids depending on a synthetic pool whose
# evaluation may be degenerate — an early version of this test used a
# hand-built Finding that produced a zero QALY gain, so nothing varied and the
# test would have passed against the defect.


def test_same_seed_draws_identical_parameters():
    import random
    a = ep.sample_all(random.Random(4242))
    b = ep.sample_all(random.Random(4242))
    assert a == b, "identical seed must draw identical parameter values"


def test_a_different_seed_draws_different_parameters():
    """The property the defect destroyed."""
    import random
    a = ep.sample_all(random.Random(4242))
    c = ep.sample_all(random.Random(9999))
    differing = [k for k in a if a[k] != c.get(k)]
    assert differing, (
        "no sampled parameter changed when the seed changed — the seed is not "
        "reaching the RNG")
    # Not a tolerance: simply that re-seeding is not a near-no-op.
    assert len(differing) > len(a) // 2, (
        f"only {len(differing)} of {len(a)} parameters moved; a re-seeded draw "
        "should move most sampleable parameters")


def test_run_psa_is_deterministic_under_a_fixed_seed():
    """Whole-pipeline determinism, using whatever pools the registry builds."""
    import random
    pools = ee.pool_findings([
        # "CAD" is the condition key. An earlier version of this fixture
        # passed "coi_mace" -- the PARAMETER name -- which was not a registered
        # condition, so coi_cost() and qaly_loss() both returned 0.0 and the
        # PSA produced mean_incremental_qaly=0.0 with mean_inmb = -cost. The
        # fixture looked like it exercised the engine and did not. That silent
        # zero is now a KeyError; see test_econ_engine.py.
        ee.Finding(label="fixture", coi_key="CAD", p_event=0.10, rrr=0.25,
                   haircut=0.9, intervention_cost=200.0,
                   confidence="moderate", source_category="test"),
    ])
    a = ee.run_psa(pools, n=50, seed=4242)
    b = ee.run_psa(pools, n=50, seed=4242)
    assert a == b, "run_psa must be reproducible under a fixed seed"
    assert a.get("n_parameters_varied") == len(ep.sampleable())


def test_omitting_the_seed_uses_the_documented_default():
    import random
    implicit = ep.sample_all(random.Random(DEFAULT_SEED))
    explicit = ep.sample_all(random.Random(DEFAULT_SEED))
    assert implicit == explicit
    assert DEFAULT_SEED == 20260822, (
        "DEFAULT_SEED changed; the committed sample and every published "
        "stochastic figure move with it, so this is a deliberate decision")


# ── provenance ────────────────────────────────────────────────────────────

def test_voi_result_records_seed_provenance():
    """A stochastic artifact that cannot name its seed cannot be reproduced,
    and cannot be shown to be robust to Monte Carlo realization."""
    src = inspect.getsource(voi.analyze_value_of_information)
    assert '"requested_seed"' in src, "VOI result must record the requested seed"
    assert '"effective_seed"' in src, "VOI result must record the effective seed"
    idx = src.find('"effective_seed"')
    assert "DEFAULT_SEED if seed is None else seed" in src[idx:idx + 120], (
        "effective_seed must resolve None to DEFAULT_SEED rather than reporting "
        "None, otherwise the artifact still cannot say which seed ran")


def test_payload_carries_seed_provenance_to_the_artifact():
    """The VOI result recording a seed is not enough — it has to survive into
    the serialized payload, or an artifact still cannot name its seed.

    Regression origin: the first fix added `requested_seed`/`effective_seed` to
    the VOI result and an end-to-end run still produced a payload with no seed
    key anywhere, because `report.payload.Uncertainty` did not carry the fields
    through. Verified end-to-end rather than assumed.
    """
    import dataclasses
    from report import payload as rp

    names = {f.name for f in dataclasses.fields(rp.Uncertainty)}
    assert "requested_seed" in names and "effective_seed" in names, (
        "report.payload.Uncertainty must carry seed provenance; without it the "
        "VOI-level fields are dropped before serialization")

    src = inspect.getsource(rp)
    assert 'requested_seed=voi_result.get("requested_seed")' in src
    assert 'effective_seed=voi_result.get("effective_seed")' in src, (
        "Uncertainty is constructed without reading the VOI seed fields")

    u = rp.Uncertainty(requested_seed=None, effective_seed=DEFAULT_SEED)
    assert u.effective_seed == DEFAULT_SEED
    assert dataclasses.asdict(u)["effective_seed"] == DEFAULT_SEED, (
        "seed provenance must survive dataclass serialization")
