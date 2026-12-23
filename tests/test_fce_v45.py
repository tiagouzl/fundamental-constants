"""FCE v4.5: grade de b validada em p512/p1024/p2048 com eta=+0.30."""
import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent / "experiments" / "fundamental_constants"
FEIGENBAUM = 4.66920160910299
BS = {"0.25", "0.26", "0.27", "0.28", "0.29", "0.31", "0.32", "0.33", "0.34", "0.35"}


def _rows(name):
    with (BASE / name).open(newline="", encoding="utf-8") as h:
        return list(csv.DictReader(h))


def test_grade_b_validada_nos_tres_periodos():
    rows = _rows("audits_v45_b_grid.csv")
    assert len(rows) == 30
    assert {r["b"] for r in rows} == BS
    assert {int(r["period"]) for r in rows} == {512, 1024, 2048}
    for r in rows:
        assert r["status"] == "validated"
        assert float(r["flip_residual_mp"]) < 3e-7
        assert float(r["closure_error"]) < 3e-7
        assert float(r["shooting_residual"]) < 3e-7
        assert float(r["minimum_divisor_return"]) > 1e-6
        assert float(r["segment_spread"]) < 2e-7
        assert r["minimum_period_verified"] == "True"


def test_delta_uniforme_em_toda_a_grade_b():
    summary = _rows("summary_v45_b_grid.csv")
    assert {r["b"] for r in summary} == BS | {"0.3"}
    for r in summary:
        delta = float(r["delta512_1024_2048"])
        assert abs(delta / FEIGENBAUM - 1) < 1e-6


def test_sem_falhas_v45():
    assert _rows("failures_v45_b_grid.csv") == []
