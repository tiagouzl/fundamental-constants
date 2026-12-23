"""Testes da cascata sob deformação cúbica suave."""
import pytest

from experiments.fundamental_constants.fce_v17 import baseline, solve


@pytest.mark.parametrize("c", (-0.001, 0.001))
@pytest.mark.parametrize("period", (32, 64, 128))
@pytest.mark.parametrize("segments", (8, 16))
def test_cubic_deformation_preserves_valid_flip(c: float, period: int, segments: int) -> None:
    row = solve(period, c, segments, baseline())
    assert row["max_multiple_shooting_residual"] < 2e-7
    assert row["closure_error_direct"] < 2e-7
    assert row["flip_residual_mp"] < 2e-7
    assert row["minimum_period_verified"]
