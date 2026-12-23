"""Testes dos ciclos p256 sob deformação cúbica (FCE v1.9)."""
import csv
from pathlib import Path

import pytest

BASE = Path("experiments/fundamental_constants")


def test_v19_p256_outputs_are_numerically_valid() -> None:
    transitions = BASE / "transitions_v19_p256_c_extremes.csv"
    summary = BASE / "summary_v19_p256_c_extremes.csv"
    if not transitions.exists() or not summary.exists():
        pytest.skip("execute python -m experiments.fundamental_constants.fce_v19 para gerar os dados")
    with transitions.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    with summary.open(newline="", encoding="utf-8") as handle:
        aggregates = list(csv.DictReader(handle))
    assert len(rows) == 2 * len(aggregates)
    assert all(row["minimum_period_verified"] == "True" for row in rows)
    assert all(float(row["closure_error_direct"]) < 2e-7 for row in rows)
    assert all(float(row["flip_residual_mp"]) < 2e-7 for row in rows)
    assert all(float(row["multiple_shooting_residual"]) < 2e-7 for row in rows)
    assert all(float(row["seed_error_p128"]) > 1e-5 for row in rows)
    assert all(float(row["seed_error_p256"]) < 2e-3 for row in rows)
    assert all(float(row["a64"]) < float(row["a128"]) < float(row["a_flip"]) for row in rows)
    assert all(float(row["delta_64_128_256"]) > 0 for row in rows)
    assert all(float(row["segment_spread"]) < 2e-7 for row in aggregates)
    assert {float(row["cubic_perturbation"]) for row in aggregates} == {-0.01, 0.01}


def test_v19_failures_are_explicit_when_any_branch_stops() -> None:
    path = BASE / "failures_v19_p256_c_extremes.csv"
    if not path.exists():
        pytest.skip("execute FCE v1.9 primeiro")
    with path.open(newline="", encoding="utf-8") as handle:
        failures = list(csv.DictReader(handle))
    assert all(row["failure"] and row["failure_type"] for row in failures)
    assert all(float(row["cubic_perturbation"]) in {-0.01, 0.01} for row in failures)
