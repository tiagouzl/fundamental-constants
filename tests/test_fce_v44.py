"""FCE v4.4: grade de eta intermediarios validada em p1024 e p2048."""
import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent / "experiments" / "fundamental_constants"
FEIGENBAUM = 4.66920160910299
ETAS = {"-0.2", "-0.1", "-0.05", "-0.02", "0.02", "0.05", "0.1", "0.2"}


def _rows(name):
    with (BASE / name).open(newline="", encoding="utf-8") as h:
        return list(csv.DictReader(h))


def test_grade_eta_validada_nos_dois_periodos():
    rows = _rows("audits_v44_eta_grid.csv")
    assert len(rows) == 16
    assert {r["eta"] for r in rows} == ETAS
    assert {int(r["period"]) for r in rows} == {1024, 2048}
    for r in rows:
        assert r["status"] == "validated"
        assert float(r["flip_residual_mp"]) < 3e-7
        assert float(r["closure_error"]) < 3e-7
        assert float(r["shooting_residual"]) < 3e-7
        assert float(r["minimum_divisor_return"]) > 1e-6
        assert float(r["segment_spread"]) < 2e-7
        assert r["minimum_period_verified"] == "True"


def test_delta_uniforme_em_toda_a_grade():
    summary = _rows("summary_v44_eta_grid.csv")
    assert {r["eta"] for r in summary} == ETAS
    for r in summary:
        d1 = float(r["delta256_512_1024"])
        d2 = float(r["delta512_1024_2048"])
        assert abs(d1 / FEIGENBAUM - 1) < 2e-6
        assert abs(d2 / FEIGENBAUM - 1) < 1e-6
        assert abs(d2 - FEIGENBAUM) < abs(d1 - FEIGENBAUM)


def test_sem_falhas_v44():
    assert _rows("failures_v44_eta_grid.csv") == []
