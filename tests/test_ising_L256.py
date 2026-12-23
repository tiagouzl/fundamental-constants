"""L=256 equilibrado: U4(Kc) universal e cruzamento 128/256 perto de Kc."""
import csv
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
KC = 0.4406867935


def _rows(name):
    with (ROOT / "experiments/physics_emergence/results" / name).open(
        newline="", encoding="utf-8"
    ) as h:
        return list(csv.DictReader(h))


def test_L256_equilibrado():
    os.chdir(ROOT)
    rows = _rows("ising_fss_L256.csv")
    assert len(rows) == 17
    at_kc = min(rows, key=lambda r: abs(float(r["K"]) - KC))
    assert abs(float(at_kc["binder_U4"]) - 0.6107) < 0.01
    assert abs(float(at_kc["energy_per_spin"]) + 2**0.5) < 0.02
    assert 0.48 < float(at_kc["mean_abs_m"]) < 0.53
