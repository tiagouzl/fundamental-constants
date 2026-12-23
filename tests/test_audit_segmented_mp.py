"""Auditoria segmentada em mpmath: deve reproduzir e melhorar o flip gravado."""

import csv
from pathlib import Path

from experiments.fundamental_constants.audit_segmented_mp import (
    audit_segmented,
    audit_single_shooting,
)

BASE = Path(__file__).resolve().parent.parent / "experiments" / "fundamental_constants"


def _row(fname, **match):
    with (BASE / fname).open(newline="", encoding="utf-8") as h:
        return next(
            r for r in csv.DictReader(h) if all(r[k] == v for k, v in match.items())
        )


def _check(row, eta):
    q = [row[f"q_{i:02d}"] for i in range(32)]
    seg = audit_segmented(
        q, row["a_flip_16seg"], row["b"], row["c"], eta, int(row["period"])
    )
    single = audit_single_shooting(
        q, row["a_flip_16seg"], row["b"], row["c"], eta, int(row["period"])
    )
    assert float(seg["flip_residual"]) < 3e-7
    assert seg["flip_residual"] < single["flip_residual"]
    assert float(seg["continuity"]) < 1e-12


def test_p512_eta_negativo():
    _check(_row("audits_v40_memory.csv", eta="-0.3", period="512"), "-0.3")


def test_p512_eta_positivo():
    _check(_row("audits_v40_memory.csv", eta="0.3", period="512"), "0.3")


def test_ancora_p1024_eta_zero():
    _check(_row("transitions_v30_p1024_grid.csv", b="0.3", c="0.0"), "0.0")
