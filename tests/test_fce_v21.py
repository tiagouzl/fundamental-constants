"""Testes dos dados e invariantes numéricos da FCE v2.1 (p512)."""
import csv
from pathlib import Path

import pytest

BASE = Path("experiments/fundamental_constants")


def _read(name: str) -> list[dict[str, str]]:
    with (BASE / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_v21_has_three_complete_deformations_and_six_solutions() -> None:
    summary_path = BASE / "summary_v21_p512.csv"
    transitions_path = BASE / "transitions_v21_p512.csv"
    if not summary_path.exists() or not transitions_path.exists():
        pytest.skip("execute python -m experiments.fundamental_constants.fce_v21 primeiro")
    summary = _read(summary_path.name)
    transitions = _read(transitions_path.name)
    assert len(summary) == 3
    assert {float(row["cubic_perturbation"]) for row in summary} == {-0.01, 0.0, 0.01}
    assert len(transitions) == 6
    assert {int(row["period"]) for row in transitions} == {512}
    assert {int(row["segments"]) for row in transitions} == {8, 16}
    assert all(row["all_segmentations_agree"] == "True" for row in summary)
    assert all(float(row["a128"]) < float(row["a256"]) < float(row["a512"]) for row in summary)


def test_v21_solutions_verify_primitive_period_512_and_numerical_residuals() -> None:
    path = BASE / "transitions_v21_p512.csv"
    if not path.exists():
        pytest.skip("execute FCE v2.1 primeiro")
    rows = _read(path.name)
    assert len(rows) == 6
    assert all(row["minimum_period_verified"] == "True" for row in rows)
    assert all(float(row["return_distance_p256"]) > 1e-6 for row in rows)
    for key in ("multiple_shooting_residual", "multiple_shooting_residual_fast",
                "closure_error_direct", "flip_residual_mp"):
        assert all(float(row[key]) < 2e-7 for row in rows)
    for c in (-0.01, 0.0, 0.01):
        pair = [row for row in rows if float(row["cubic_perturbation"]) == c]
        assert len(pair) == 2
        assert abs(float(pair[0]["a_flip"]) - float(pair[1]["a_flip"])) < 2e-7


def test_v21_failure_log_is_empty() -> None:
    path = BASE / "failures_v21_p512.csv"
    if not path.exists():
        pytest.skip("execute FCE v2.1 primeiro")
    assert _read(path.name) == []
