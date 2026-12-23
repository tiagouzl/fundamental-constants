"""FCE v4.3: periodo 2048 validado em eta=+-0.30 (CSVs gerados por fce_v43.py)."""
import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent / "experiments" / "fundamental_constants"
FEIGENBAUM = 4.66920160910299


def _rows(name):
    with (BASE / name).open(newline="", encoding="utf-8") as h:
        return list(csv.DictReader(h))


def test_auditorias_p2048_validadas():
    rows = _rows("audits_v43_p2048.csv")
    assert {r["eta"] for r in rows} == {"-0.3", "0.3"}
    for r in rows:
        assert r["status"] == "validated"
        assert int(r["period"]) == 2048
        assert float(r["flip_residual_mp"]) < 3e-7
        assert float(r["closure_error"]) < 3e-7
        assert float(r["shooting_residual"]) < 3e-7
        assert float(r["minimum_divisor_return"]) > 1e-6
        assert float(r["segment_spread"]) < 2e-7
        assert r["minimum_period_verified"] == "True"


def test_delta_p2048_mais_perto_de_feigenbaum_que_p1024():
    summary = {r["eta"]: r for r in _rows("summary_v43_p2048.csv")}
    prior = {r["eta"]: r for r in _rows("summary_v42_p1024.csv")}
    for eta in ("-0.3", "0.3"):
        delta = float(summary[eta]["delta512_1024_2048"])
        delta_prior = float(prior[eta]["delta256_512_1024"])
        assert abs(delta / FEIGENBAUM - 1) < 1e-6
        assert abs(delta - FEIGENBAUM) < abs(delta_prior - FEIGENBAUM)


def test_sem_falhas_v43():
    assert _rows("failures_v43_p2048.csv") == []
