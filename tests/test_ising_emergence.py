"""Testes do experimento isolado de emergência de comportamento coletivo."""

import math

import pytest

from experiments.physics_emergence.ising import K_CRITICAL_EXACT, simulate


def test_exact_critical_coupling_reference_is_known():
    assert K_CRITICAL_EXACT == pytest.approx(0.4406867935, abs=1e-10)


def test_simulation_is_reproducible_and_returns_finite_observables():
    kwargs = {
        "size": 8,
        "coupling": 0.44,
        "burn_in": 10,
        "samples": 20,
        "seed": 7,
        "replicas": 3,
        "sample_every": 2,
    }
    first = simulate(**kwargs)
    second = simulate(**kwargs)

    assert first == second
    assert first["size"] == 8
    assert first["replicas"] == 3
    assert first["samples_per_replica"] == 20
    for key in (
        "mean_abs_m",
        "chi_abs",
        "chi_connected",
        "binder_U4",
        "energy_per_spin",
        "specific_heat_over_kB",
    ):
        assert math.isfinite(first[key])
        assert math.isfinite(first[f"{key}_se"])
    assert 0.0 <= first["mean_abs_m"] <= 1.0
    assert -2.0 <= first["energy_per_spin"] <= 2.0
    assert first["mean_abs_m_se"] >= 0.0


def test_simulation_rejects_odd_lattice_size():
    with pytest.raises(ValueError, match="par"):
        simulate(size=7, coupling=0.44, burn_in=1, samples=2, seed=1)


def test_simulation_rejects_single_replica():
    with pytest.raises(ValueError, match="replicas"):
        simulate(
            size=8,
            coupling=0.44,
            burn_in=1,
            samples=2,
            seed=1,
            replicas=1,
        )
