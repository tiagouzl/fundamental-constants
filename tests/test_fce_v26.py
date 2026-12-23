import csv
from collections import Counter
from pathlib import Path

BASE = Path("experiments/fundamental_constants")


def read(name):
    with (BASE / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_v26_tracks_three_periods_across_b_only_path():
    rows = read("transitions_v26_b_only_pal.csv")
    assert len(rows) == 183
    assert Counter(int(row["period"]) for row in rows) == {128: 61, 256: 61, 512: 61}
    for period in (128, 256, 512):
        branch = [row for row in rows if int(row["period"]) == period]
        s = [float(row["s"]) for row in branch]
        assert min(s) <= -1.0 and max(s) >= 1.0
        assert all(float(row["corrector_residual"]) < 3e-7 for row in branch)
        assert all(float(row["closure_error"]) < 3e-7 for row in branch)
        assert all(float(row["flip_residual_mp"]) < 1e-7 for row in branch)
        assert all(row["minimum_period_verified"] == "True" for row in branch)


def test_v26_varies_only_b_and_keeps_c_zero():
    rows = read("summary_v26_b_only_pal.csv")
    assert len(rows) == 9
    assert all(abs(float(row["c"])) < 1e-12 for row in rows)
    assert abs(float(rows[0]["b"]) - 0.28) < 1e-12
    assert abs(float(rows[-1]["b"]) - 0.32) < 1e-12


def test_v26_nine_exact_ratios_are_stable():
    rows = read("summary_v26_b_only_pal.csv")
    exact = [float(row["delta128_256_512_exact_audit"]) for row in rows
             if row["delta128_256_512_exact_audit"]]
    assert len(exact) == 9
    assert max(exact) - min(exact) < 5e-6
    assert all(row["exact_fixed_parameter_audit_complete"] == "True" for row in rows)


def test_v26_all_audits_pass_and_continuation_has_no_failures():
    audits = read("audits_v26_b_only_pal.csv")
    assert len(audits) == 27
    assert all(row["status"] == "validated" for row in audits)
    assert all(float(row["segment_spread"]) < 2e-7 for row in audits)
    assert all(float(row["flip_residual_mp_16seg"]) < 2e-7 for row in audits)
    assert all(float(row["flip_residual_mp_8seg"]) < 2e-7 for row in audits)
    assert read("failures_v26_b_only_pal.csv") == []
