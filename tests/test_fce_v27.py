import csv
from pathlib import Path

BASE = Path("experiments/fundamental_constants")


def read(name):
    with (BASE / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_v27_covers_complete_independent_3x3_parameter_grid():
    rows = read("summary_v27_grid.csv")
    assert len(rows) == 9
    assert {float(row["b"]) for row in rows} == {0.28, 0.30, 0.32}
    assert {float(row["c"]) for row in rows} == {-0.002, 0.0, 0.002}
    assert all(row["all_periods_audited"] == "True" for row in rows)
    assert all(row["bifurcation_ordering_valid"] == "True" for row in rows)


def test_v27_has_27_validated_period_audits_and_no_failures():
    audits = read("audits_v27_grid.csv")
    assert len(audits) == 27
    assert {int(row["period"]) for row in audits} == {128, 256, 512}
    assert all(row["status"] == "validated" for row in audits)
    assert read("failures_v27_grid.csv") == []


def test_v27_independent_8_and_16_segment_solutions_agree():
    audits = read("audits_v27_grid.csv")
    assert max(float(row["segment_spread"]) for row in audits) < 2e-7
    assert max(float(row["closure_16seg"]) for row in audits) < 3e-7
    assert max(float(row["closure_8seg"]) for row in audits) < 3e-7
    assert max(float(row["flip_residual_mp_16seg"]) for row in audits) < 3e-7
    assert max(float(row["flip_residual_mp_8seg"]) for row in audits) < 3e-7
    assert all(row["minimum_period_16seg"] == "True" for row in audits)
    assert all(row["minimum_period_8seg"] == "True" for row in audits)


def test_v27_ratio_is_stable_over_the_full_grid():
    rows = read("summary_v27_grid.csv")
    ratios = [float(row["delta128_256_512"]) for row in rows]
    assert min(ratios) > 4.66917
    assert max(ratios) < 4.66920
    assert max(ratios) - min(ratios) < 5e-6
