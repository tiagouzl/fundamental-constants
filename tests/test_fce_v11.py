"""Testes da continuação numérica da cascata de Hénon em b."""

import pytest

from experiments.fundamental_constants.fce_v11 import (
    B_VALUES, PERIODS, analyze, continue_one,
)


def test_fixed_point_branch_is_continued_and_matches_closed_form() -> None:
    rows = continue_one(1)
    assert len(rows) == len(B_VALUES)
    for row in rows:
        expected = 3.0 * (1.0 - row["b"]) ** 2 / 4.0
        assert row["a_flip"] == pytest.approx(expected, abs=2e-9)
        assert row["closure_error"] < 3e-7
        assert row["flip_condition_error"] < 3e-6


def test_continuation_recovers_anchor_and_both_sides_for_period_32() -> None:
    rows = continue_one(32)
    assert len(rows) == len(B_VALUES)
    anchor = next(row for row in rows if row["b"] == 0.3)
    assert anchor["a_flip"] == pytest.approx(1.057730839594, abs=3e-6)
    assert all(row["minimum_period_verified"] for row in rows)
    assert all(row["residual_norm"] < 3e-7 for row in rows)


@pytest.fixture(scope="module")
def analyzed():
    return analyze(periods=PERIODS[:-1])


def test_full_continuation_grid_has_all_periods_and_ratios(analyzed) -> None:
    transitions, ratios = analyzed
    assert len(transitions) == len(B_VALUES) * len(PERIODS[:-1])
    assert len(ratios) == len(B_VALUES) * (len(PERIODS[:-1]) - 2)
    assert {row["period"] for row in transitions} == set(PERIODS[:-1])
    assert all(row["delta_estimate"] > 4.5 for row in ratios if row["from_period"] >= 4)


def test_late_ratios_vary_smoothly_over_dissipation_grid(analyzed) -> None:
    _, ratios = analyzed
    late = [row["delta_estimate"] for row in ratios if row["from_period"] == 8]
    assert len(late) == len(B_VALUES)
    relative_range = 100.0 * (max(late) - min(late)) / (sum(late) / len(late))
    assert relative_range < 0.2
