import csv
from pathlib import Path

BASE = Path("experiments/fundamental_constants")


def read(name):
    with (BASE / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_v29_period_1024_solution_is_independently_audited():
    rows = read("summary_v29_p1024.csv")
    assert len(rows) == 1
    row = rows[0]
    assert float(row["a1024"]) > float(row["a512"])
    assert float(row["delta256_512_1024"]) > 4.669 and float(row["delta256_512_1024"]) < 4.670
    assert float(row["seed_return_p512"]) > 1e-6
    audit = read("audits_v29_p1024.csv")[0]
    assert audit["status"] == "validated"
    assert float(audit["segment_spread"]) < 2e-7
    assert float(audit["minimum_divisor_return_16seg"]) > 1e-6
    assert float(audit["flip_residual_mp_16seg"]) < 3e-7


def test_v29_two_distinct_seed_fractions_recover_same_1024_orbit():
    primary = read("summary_v29_p1024.csv")[0]
    alternate = read("summary_v29_alt_p1024.csv")[0]
    assert float(primary["seed_fraction"]) == 0.10
    assert float(alternate["seed_fraction"]) == 0.05
    assert abs(float(primary["a1024"]) - float(alternate["a1024"])) < 1e-10
    assert abs(float(primary["delta256_512_1024"]) -
               float(alternate["delta256_512_1024"])) < 1e-5
    assert read("audits_v29_alt_p1024.csv")[0]["status"] == "validated"
