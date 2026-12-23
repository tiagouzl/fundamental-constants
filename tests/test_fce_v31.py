import csv
from pathlib import Path

BASE = Path("experiments/fundamental_constants")


def read(name):
    with (BASE / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_v31_period_2048_solution_passes_independent_audits():
    row = read("summary_v31_p2048.csv")[0]
    assert float(row["a2048"]) > float(row["a1024"])
    assert 4.669 < float(row["delta512_1024_2048"]) < 4.670
    assert float(row["seed_return_p1024"]) > 1e-6
    audit = read("audits_v31_p2048.csv")[0]
    assert audit["status"] == "validated"
    assert float(audit["segment_spread"]) < 2e-7
    assert float(audit["return_p1024_16seg"]) > 1e-6
    assert float(audit["flip_residual_mp_16seg"]) < 3e-7


def test_v31_two_seed_fractions_recover_same_2048_critical_parameter():
    primary = read("summary_v31_p2048.csv")[0]
    alternate = read("summary_v31_alt_p2048.csv")[0]
    assert float(primary["seed_fraction"]) == 0.05
    assert float(alternate["seed_fraction"]) == 0.025
    assert abs(float(primary["a2048"]) - float(alternate["a2048"])) < 1e-10
    assert abs(float(primary["delta512_1024_2048"]) -
               float(alternate["delta512_1024_2048"])) < 1e-5
    assert read("audits_v31_alt_p2048.csv")[0]["status"] == "validated"
