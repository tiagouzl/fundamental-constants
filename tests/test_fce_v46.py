"""FCE v4.6: grade de c validada em p512/p1024/p2048, b=0.30, eta=+0.30."""
import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent / "experiments" / "fundamental_constants"
FEIGENBAUM = 4.66920160910299
CS = {"-0.04", "-0.02", "-0.01", "0.01", "0.02", "0.04"}


def _rows(name):
    with (BASE / name).open(newline="", encoding="utf-8") as h:
        return list(csv.DictReader(h))


def test_grade_c_validada_nos_tres_periodos():
    rows = _rows("audits_v46_c_grid.csv")
    assert len(rows) == 18
    assert {r["c"] for r in rows} == CS
    assert {int(r["period"]) for r in rows} == {512, 1024, 2048}
    for r in rows:
        assert r["status"] == "validated"
        assert float(r["flip_residual_mp"]) < 3e-7
        assert float(r["closure_error"]) < 3e-7
        assert float(r["shooting_residual"]) < 3e-7
        assert float(r["minimum_divisor_return"]) > 1e-6
        assert float(r["segment_spread"]) < 2e-7
        assert r["minimum_period_verified"] == "True"


def test_delta_uniforme_em_toda_a_grade_c():
    summary = _rows("summary_v46_c_grid.csv")
    assert {r["c"] for r in summary} == CS | {"0.0"}
    for r in summary:
        delta = float(r["delta512_1024_2048"])
        assert abs(delta / FEIGENBAUM - 1) < 1e-6


def test_sem_falhas_v46():
    assert _rows("failures_v46_c_grid.csv") == []
