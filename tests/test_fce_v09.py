"""Testes do detector de bifurcações flip do mapa de Hénon."""

import numpy as np
import pytest

from experiments.fundamental_constants.fce_v09 import (
    B_PARAMETER,
    flip_residual,
    jacobian,
    monodromy_matrix,
    solve_flip,
    step,
)


def test_henon_jacobian_has_constant_determinant() -> None:
    for state in (np.asarray((0.1, 0.2)), np.asarray((-0.7, 0.4))):
        assert np.linalg.det(jacobian(state, 1.1, 0.3)) == pytest.approx(-0.3)


def test_first_flip_matches_fixed_point_condition_without_hardcoding_it() -> None:
    result = solve_flip(1)
    assert result["a_flip"] == pytest.approx(0.3675, abs=1e-10)
    assert result["critical_real"] == pytest.approx(-1.0, abs=1e-9)
    assert result["secondary_real"] == pytest.approx(B_PARAMETER, abs=1e-9)


@pytest.mark.parametrize(("period", "expected_a"), [
    (2, 0.9125),
    (4, 1.0258554),
    (8, 1.0511257),
])
def test_flip_solver_finds_minimal_period_cycles(period: int, expected_a: float) -> None:
    result = solve_flip(period)
    assert result["a_flip"] == pytest.approx(expected_a, abs=2e-5)
    assert result["minimum_period_verified"] is True
    assert result["closure_error"] < 2e-7
    assert result["critical_real"] == pytest.approx(-1.0, abs=2e-5)
    assert result["determinant_relative_error"] < 2e-5


@pytest.mark.parametrize(("period", "expected_a"), [
    (16, 1.0565637582),
    (32, 1.0577308396),
    (64, 1.0579808932),
])
def test_high_period_flip_solutions_are_closed_and_minimal(
    period: int, expected_a: float
) -> None:
    result = solve_flip(period)
    assert result["a_flip"] == pytest.approx(expected_a, abs=3e-6)
    assert result["minimum_period_verified"] is True
    assert result["closure_error"] < 2e-7
    assert result["critical_real"] == pytest.approx(-1.0, abs=2e-5)
    assert result["determinant_numerically_checked"] is (period <= 16)


def test_monodromy_determinant_obeys_exact_jacobian_product_identity() -> None:
    result = solve_flip(4)
    start = np.asarray((result["x0"], result["y0"]))
    matrix, end = monodromy_matrix(start, result["a_flip"], B_PARAMETER, 4)
    assert np.linalg.norm(end - start) < 2e-7
    assert np.linalg.det(matrix) == pytest.approx(B_PARAMETER ** 4, rel=2e-5)


def test_flip_residual_is_small_at_reported_solution() -> None:
    result = solve_flip(2)
    vector = np.asarray((result["x0"], result["y0"], result["a_flip"]))
    assert np.linalg.norm(flip_residual(vector, 2, B_PARAMETER)) < 2e-7


def test_step_preserves_henon_definition() -> None:
    state = np.asarray((0.25, -0.1))
    np.testing.assert_allclose(step(state, 1.2, 0.3), (0.825, 0.075))
