"""Tentativa reprodutível de localização da bifurcação p=256."""
import pytest

from experiments.fundamental_constants.fce_v14 import solve


@pytest.mark.parametrize("segments", (8, 16, 32))
def test_period_256_multiple_shooting_is_stable_across_segmentations(segments: int) -> None:
    row = solve(segments)
    assert row["a_flip"] == pytest.approx(1.05804592305691, abs=2e-8)
    assert row["multiple_shooting_residual"] < 2e-8
    assert row["closure_error_direct"] < 2e-7
    assert row["flip_residual_mp"] < 2e-8
    assert row["minimum_period_verified"]
