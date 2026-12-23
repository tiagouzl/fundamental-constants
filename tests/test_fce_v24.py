import csv
from collections import Counter
from pathlib import Path

BASE = Path("experiments/fundamental_constants")


def read(name):
    with (BASE / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_v24_tracks_three_periods_across_joint_bc_path():
    rows = read("transitions_v24_joint_bc_pal.csv")
    assert len(rows) == 183
    counts = Counter(int(row["period"]) for row in rows)
    assert counts == {128: 61, 256: 61, 512: 61}
    for period in (128, 256, 512):
        branch = [row for row in rows if int(row["period"]) == period]
        s = [float(row["s"]) for row in branch]
        assert min(s) <= -1.0 and max(s) >= 1.0
        assert all(float(row["corrector_residual"]) < 3e-7 for row in branch)
        assert all(float(row["closure_error"]) < 3e-7 for row in branch)
        assert all(float(row["flip_residual_mp"]) < 1e-7 for row in branch)
        assert all(row["minimum_period_verified"] == "True" for row in branch)


def test_v24_changes_b_and_c_together_on_declared_path():
    rows = read("summary_v24_joint_bc_pal.csv")
    assert len(rows) == 9
    assert abs(float(rows[0]["b"]) - 0.28) < 1e-12
    assert abs(float(rows[-1]["b"]) - 0.32) < 1e-12
    assert abs(float(rows[0]["c"]) + 0.002) < 1e-12
    assert abs(float(rows[-1]["c"]) - 0.002) < 1e-12
    assert all(abs(float(row["c"]) - 0.1 * (float(row["b"]) - 0.30)) < 1e-12 for row in rows)


def test_v24_eight_exact_ratios_are_stable_and_one_is_not_overclaimed():
    rows = read("summary_v24_joint_bc_pal.csv")
    exact = [float(row["delta128_256_512_exact_audit"]) for row in rows
             if row["delta128_256_512_exact_audit"]]
    assert len(exact) == 8
    assert max(exact) - min(exact) < 3e-6
    rejected = [row for row in rows if row["exact_fixed_parameter_audit_complete"] == "False"]
    assert len(rejected) == 1
    assert abs(float(rejected[0]["b"]) - 0.295) < 1e-12


def test_v24_audits_record_26_validations_and_one_rejection():
    audits = read("audits_v24_joint_bc_pal.csv")
    assert len(audits) == 27
    passed = [row for row in audits if row["status"] == "validated"]
    failed = [row for row in audits if row["status"] == "audit_failed"]
    assert len(passed) == 26
    assert len(failed) == 1
    assert int(failed[0]["period"]) == 512
    assert abs(float(failed[0]["s"]) + 0.25) < 1e-12
    assert all(float(row["segment_spread"]) < 2e-7 for row in passed)
    assert all(float(row["flip_residual_mp_16seg"]) < 2e-7 for row in passed)
    assert all(float(row["flip_residual_mp_8seg"]) < 2e-7 for row in passed)


def test_v24_continuation_failure_log_is_empty():
    assert read("failures_v24_joint_bc_pal.csv") == []
