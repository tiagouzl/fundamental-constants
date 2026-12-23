import csv
from pathlib import Path

BASE = Path("experiments/fundamental_constants")


def read(name):
    with (BASE / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_v30_p1024_covers_complete_3x3_parameter_grid():
    rows = read("summary_v30_p1024_grid.csv")
    assert len(rows) == 9
    assert {float(row["b"]) for row in rows} == {0.28, 0.30, 0.32}
    assert {float(row["c"]) for row in rows} == {-0.002, 0.0, 0.002}
    assert all(row["all_audits_valid"] == "True" for row in rows)


def test_v30_all_nine_period_1024_audits_pass():
    audits = read("audits_v30_p1024_grid.csv")
    assert len(audits) == 9
    assert all(row["status"] == "validated" for row in audits)
    assert read("failures_v30_p1024_grid.csv") == []
    assert all(float(row["minimum_divisor_return_16seg"]) > 1e-6 for row in audits)
    assert all(float(row["return_p512_16seg"]) > 1e-6 for row in audits)


def test_v30_8_and_16_segment_solutions_agree_and_close():
    audits = read("audits_v30_p1024_grid.csv")
    assert max(float(row["segment_spread"]) for row in audits) < 2e-7
    assert max(float(row["closure_error_16seg"]) for row in audits) < 3e-7
    assert max(float(row["shooting_residual_16seg"]) for row in audits) < 3e-7
    assert max(float(row["flip_residual_mp_16seg"]) for row in audits) < 3e-7


def test_v30_ratio_remains_stable_across_the_3x3_grid():
    rows = read("summary_v30_p1024_grid.csv")
    ratios = [float(row["delta256_512_1024"]) for row in rows]
    assert min(ratios) > 4.66918
    assert max(ratios) < 4.66921
    assert max(ratios) - min(ratios) < 5e-6
