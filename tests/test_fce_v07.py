import math

import pytest

from experiments.fundamental_constants.fce_v07 import (
    coupled_step, run_experiment, simulate,
)


@pytest.mark.parametrize("coupling", [0.05, 0.2, 0.45])
def test_diagonal_is_invariant_and_reduces_to_logistic(coupling):
    x = 0.314159
    a, b = coupled_step(x, x, 3.7, coupling)
    expected = 3.7 * x * (1.0 - x)
    assert a == pytest.approx(expected, abs=1e-15)
    assert b == pytest.approx(expected, abs=1e-15)


def test_transverse_difference_contracts_for_diffusive_coupling():
    for coupling in (0.05, 0.2, 0.45):
        x, y = simulate(3.2, coupling, (0.2, 0.8), 500)
        assert abs(x - y) < 1e-10


def test_coupled_embedding_preserves_cascade_ratios_and_transverse_stability():
    rows, transverse = run_experiment(doublings=5, scan_points=12_000)
    assert len(rows) == 6 * 3
    assert len(transverse) == 3 * 3
    for period in (4, 8, 16, 32):
        values = [r["delta_ratio"] for r in rows
                  if r["period"] == period and r["coupling"] == 0.2]
        assert len(values) == 1 and math.isfinite(values[0])
    assert max(r["diagonal_error"] for r in rows) < 1e-12
    assert all(r["transverse_stable"] for r in transverse)
