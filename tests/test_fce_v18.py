"""Testes da continuação em amplitude da deformação cúbica (FCE v1.8)."""
import csv
from pathlib import Path

import pytest

BASE = Path("experiments/fundamental_constants")


def test_v18_outputs_have_complete_amplitude_sweeps() -> None:
    transitions = BASE / "transitions_v18_cubic_amplitude.csv"
    summary = BASE / "summary_v18_cubic_amplitude.csv"
    if not transitions.exists() or not summary.exists():
        pytest.skip("execute python -m experiments.fundamental_constants.fce_v18 para gerar os dados")
    with transitions.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    with summary.open(newline="", encoding="utf-8") as handle:
        aggregates = list(csv.DictReader(handle))
    assert rows
    assert all(row["minimum_period_verified"] == "True" for row in rows)
    assert all(float(row["closure_error_direct"]) < 2e-7 for row in rows)
    assert all(float(row["flip_residual_mp"]) < 2e-7 for row in rows)
    assert all(float(row["max_multiple_shooting_residual"]) < 2e-7 for row in rows)
    assert all(row["continuation_from_previous_c"] == "True" for row in rows)
    for aggregate in aggregates:
        assert float(aggregate["a32"]) < float(aggregate["a64"]) < float(aggregate["a128"])
        assert float(aggregate["finite_delta"]) > 0
        assert aggregate["all_segmentations_agree"] == "True"


def test_v18_has_both_deformation_directions_when_complete() -> None:
    path = BASE / "summary_v18_cubic_amplitude.csv"
    if not path.exists():
        pytest.skip("execute FCE v1.8 primeiro")
    with path.open(newline="", encoding="utf-8") as handle:
        values = {float(row["cubic_perturbation"]) for row in csv.DictReader(handle)}
    assert any(value < 0 for value in values)
    assert any(value > 0 for value in values)
