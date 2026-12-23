"""Testes de continuação pseudo-arclength e Floquet em precisão estendida."""

import numpy as np
import pytest

from experiments.fundamental_constants.fce_v12 import (
    anchor_for, continue_branch, residual_mp,
)


def test_high_precision_flip_residual_at_period_64_anchor() -> None:
    q = anchor_for(64)
    residual = residual_mp(q, 64)
    assert np.linalg.norm(residual) < 2e-8
    assert q[3] == pytest.approx(0.3)


def test_period_64_continues_through_the_former_failure_point() -> None:
    rows = continue_branch(64, -1, targets=(0.29,))
    assert len(rows) == 1
    row = rows[0]
    assert row["b"] == pytest.approx(0.29)
    assert row["a_flip"] == pytest.approx(1.06600037, abs=2e-6)
    assert row["flip_residual_mp"] < 2e-8
    assert row["closure_error"] < 2e-7
    assert row["minimum_period_verified"]


def test_period_128_anchor_and_branch_are_numerically_valid() -> None:
    anchor = anchor_for(128)
    assert np.linalg.norm(residual_mp(anchor, 128)) < 2e-8
    row = continue_branch(128, 1, targets=(0.31,))[0]
    assert row["b"] == pytest.approx(0.31)
    assert row["a_flip"] == pytest.approx(1.05025773, abs=2e-6)
    assert row["flip_residual_mp"] < 2e-8
    assert row["closure_error"] < 2e-7
    assert row["minimum_period_verified"]
