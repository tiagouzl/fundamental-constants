import csv
from pathlib import Path

BASE = Path("experiments/fundamental_constants")


def read(name):
    with (BASE / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_v34_memory_perturbation_has_nine_validated_periodic_orbits():
    rows = read("audits_v34_memory.csv")
    assert len(rows) == 9
    assert {float(row["eta"]) for row in rows} == {-0.01, 0.0, 0.01}
    assert {int(row["period"]) for row in rows} == {128, 256, 512}
    for row in rows:
        assert row["status"] == "validated"
        assert float(row["closure_error"]) < 3e-7
        assert float(row["shooting_residual"]) < 3e-7
        assert float(row["flip_residual_mp"]) < 3e-7
        assert float(row["minimum_divisor_return"]) > 1e-6
        assert float(row["segment_spread"]) < 2e-7
        assert float(row["flip_residual_mp_8seg"]) < 3e-7


def test_v34_feigenbaum_ratio_is_stable_across_memory_sign():
    rows = read("summary_v34_memory.csv")
    assert len(rows) == 3
    deltas = [float(row["delta128_256_512"]) for row in rows]
    assert all(4.669 < value < 4.670 for value in deltas)
    assert max(deltas) - min(deltas) < 3e-7
    assert max(abs(value - 4.66920160910299) for value in deltas) < 3e-5


def test_v34_zero_memory_reproduces_base_map_thresholds():
    row = next(row for row in read("summary_v34_memory.csv") if float(row["eta"]) == 0.0)
    assert abs(float(row["a128"]) - 1.0580344521436582) < 1e-10
    assert abs(float(row["a256"]) - 1.058045923056874) < 1e-10
    assert abs(float(row["a512"]) - 1.0580483797858076) < 1e-10
