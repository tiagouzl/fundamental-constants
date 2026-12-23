"""Testes do resgate da órbita p=256 em b=0.35."""
import pytest

from experiments.fundamental_constants.fce_v16 import solve


@pytest.mark.parametrize("segments", (8, 16))
def test_period_256_b035_is_recovered(segments: int) -> None:
    row = solve(segments)
    assert row["multiple_shooting_residual"] < 2e-8
    assert row["closure_error_direct"] < 2e-7
    assert row["flip_residual_mp"] < 2e-8
    assert row["minimum_period_verified"]
