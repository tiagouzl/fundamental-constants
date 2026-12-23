"""Validação independente de p=128 com multiple shooting."""
import pytest

from experiments.fundamental_constants.fce_v13 import solve_multiple_shooting


@pytest.mark.parametrize("b", (0.1, 0.2, 0.3, 0.4))
@pytest.mark.parametrize("segments", (4, 8, 16))
def test_period_128_multiple_shooting_agrees_with_v12(b: float, segments: int) -> None:
    row = solve_multiple_shooting(b, segments)
    assert row["a_absolute_difference"] < 2e-7
    assert row["multiple_shooting_residual"] < 2e-8
    assert row["closure_error_direct"] < 2e-7
    assert row["flip_residual_mp"] < 2e-8
    assert row["minimum_period_verified"]
