"""Testes de integridade dos dados de continuação FCE v2.0."""
import csv
from pathlib import Path

import pytest

BASE = Path("experiments/fundamental_constants")


def _read(name: str) -> list[dict[str, str]]:
    with (BASE / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_v20_tracks_all_six_branches_over_full_c_interval() -> None:
    path = BASE / "summary_v20_p256_continuation.csv"
    if not path.exists():
        pytest.skip("execute python -m experiments.fundamental_constants.fce_v20 primeiro")
    rows = _read(path.name)
    assert len(rows) == 41
    assert float(rows[0]["cubic_perturbation"]) == pytest.approx(-0.01)
    assert float(rows[-1]["cubic_perturbation"]) == pytest.approx(0.01)
    assert all(float(row["a64"]) < float(row["a128"]) < float(row["a256"]) for row in rows)
    assert all(float(row["delta_64_128_256"]) > 0 for row in rows)
    assert all(row["all_branches_validated"] == "True" for row in rows)
    for period in (64, 128, 256):
        assert all(float(row[f"segment_spread_p{period}"]) < 2e-7 for row in rows)


def test_v20_individual_solutions_pass_numerical_checks() -> None:
    path = BASE / "transitions_v20_p256_continuation.csv"
    if not path.exists():
        pytest.skip("execute FCE v2.0 primeiro")
    rows = _read(path.name)
    assert len(rows) == 41 * 3 * 2
    assert {int(row["period"]) for row in rows} == {64, 128, 256}
    assert {int(row["segments"]) for row in rows} == {8, 16}
    assert all(row["minimum_period_verified"] == "True" for row in rows)
    for key in ("multiple_shooting_residual", "closure_error_direct", "flip_residual_mp"):
        assert all(float(row[key]) < 2e-7 for row in rows)
    assert {round(float(row["cubic_perturbation"]), 4) for row in rows} == {
        round(-0.01 + i * 0.0005, 4) for i in range(41)
    }


def test_v20_failures_file_is_empty_or_explicit() -> None:
    path = BASE / "failures_v20_p256_continuation.csv"
    if not path.exists():
        pytest.skip("execute FCE v2.0 primeiro")
    rows = _read(path.name)
    assert rows == []
