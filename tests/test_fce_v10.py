"""Testes de robustez da cascata de Hénon para diferentes dissipações."""

import numpy as np
import pytest

from experiments.fundamental_constants.fce_v10 import (
    B_VALUES,
    PERIODS,
    analyze,
    solve_flip_for_b,
)


@pytest.mark.parametrize("b", B_VALUES)
def test_fixed_point_flip_for_each_dissipation(b: float) -> None:
    result = solve_flip_for_b(1, b)
    expected = 3.0 * (1.0 - b) ** 2 / 4.0
    assert result["a_flip"] == pytest.approx(expected, abs=2e-10)
    assert result["critical_real"] == pytest.approx(-1.0, abs=2e-8)
    assert result["secondary_real"] == pytest.approx(b, abs=2e-8)


@pytest.mark.parametrize(("b", "period", "expected_a"), [
    (0.1, 2, 1.1125),
    (0.2, 4, 1.116120808988),
    (0.3, 8, 1.051125662035),
    (0.4, 16, 0.989919667900),
])
def test_flip_solver_recovers_cycles_across_dissipation(
    b: float, period: int, expected_a: float
) -> None:
    result = solve_flip_for_b(period, b)
    assert result["a_flip"] == pytest.approx(expected_a, abs=3e-6)
    assert result["minimum_period_verified"] is True
    assert result["closure_error"] < 2e-7
    assert result["critical_real"] == pytest.approx(-1.0, abs=2e-5)


def test_highest_period_is_still_a_minimal_period_cycle() -> None:
    result = solve_flip_for_b(32, 0.2)
    assert result["minimum_period_verified"] is True
    assert result["determinant_numerically_checked"] is False
    assert result["closure_error"] < 2e-7


@pytest.fixture(scope="module")
def analyzed_results():
    return analyze()


def test_analyze_compares_same_period_levels_across_all_b_values(analyzed_results) -> None:
    transitions, ratios, summaries = analyzed_results
    assert len(transitions) == len(B_VALUES) * len(PERIODS)
    assert len(ratios) == len(B_VALUES) * (len(PERIODS) - 2)
    assert len(summaries) == 4
    assert all(row["b_count"] == len(B_VALUES) for row in summaries)
    assert all(row["mean_delta"] > 4.5 for row in summaries)


def test_late_finite_scale_ratios_are_less_sensitive_to_b(analyzed_results) -> None:
    _, _, summaries = analyzed_results
    early, middle, late = summaries[0], summaries[2], summaries[3]
    assert late["relative_range_percent"] < early["relative_range_percent"]
    assert late["relative_range_percent"] < 0.2
    assert middle["relative_range_percent"] < 1.0
