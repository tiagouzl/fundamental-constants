"""Testes de robustez p=256 em múltiplos valores de dissipação."""
import pytest

from experiments.fundamental_constants.fce_v15 import reference_rows, solve


@pytest.mark.parametrize("b", (0.1, 0.2, 0.3, 0.4))
def test_period_256_multiple_shooting_at_representative_dissipation(b: float) -> None:
    row = solve(b, 8, reference_rows())
    assert row["multiple_shooting_residual"] < 2e-8
    assert row["closure_error_direct"] < 2e-7
    assert row["flip_residual_mp"] < 2e-8
    assert row["minimum_period_verified"]
