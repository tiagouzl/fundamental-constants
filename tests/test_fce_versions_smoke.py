"""Smoke tests de motor para os módulos fce_v*.py.

Até agora os módulos tinham apenas testes snapshot de CSV. Este arquivo:
1) importa todos os módulos fce_v*.py via importlib;
2) exercita um helper numérico puro barato de um subconjunto
   representativo das versões (v01–v10, v17, v24, v34, v45);
3) compara fce_v41.residual_numba com o residual em Python e reproduz o
   residual de shooting da fce_v46 a partir de uma linha do
   audits_v46_c_grid.csv.

Sem otimizações pesadas, sem burn-in: apenas iterações curtas.
"""
from __future__ import annotations

import csv
import importlib
from pathlib import Path

import numpy as np
import pytest

BASE = Path(__file__).resolve().parent.parent / "experiments" / "fundamental_constants"
PKG = "experiments.fundamental_constants"

FCE_MODULES = sorted(p.stem for p in BASE.glob("fce_v*.py"))


def _load(name: str):
    return importlib.import_module(f"{PKG}.{name}")


@pytest.mark.parametrize("name", FCE_MODULES)
def test_module_importa_sem_erro(name):
    module = _load(name)
    assert module.__name__ == f"{PKG}.{name}"


# ---------------------------------------------------------------- helpers
# Subconjunto representativo: um helper numérico puro por faixa de
# versões, escolhendo funções baratas (sem otimização/burn-in).


def _check_v01(m):
    assert m.quadratic_map(0.5, 3.0) == pytest.approx(0.75)


def _check_v03(m):
    assert m.classify_critical_order(3.5) == 4


def _check_v04(m):
    entries = m.families()
    assert len(entries) == 7
    assert all(callable(fn) and np.isfinite(fn(0.5)) for _, fn in entries)


def _check_v05(m):
    # em x=0.5 o deficit e nulo -> perfil = 1.0 exato
    assert m.transcendental_profile(0.5, 4) == pytest.approx(1.0)


def _check_v06(m):
    value = m.smooth_envelope(0.5, (1.0, 0.0, 1.0, 0.5, 0.3, 2.0))
    assert 0.0 < value <= 1.0


def _check_v07(m):
    x, y = m.coupled_step(0.5, 0.5, 3.0, 0.2)
    assert x == pytest.approx(0.75) and y == pytest.approx(0.75)


def _check_v08(m):
    case = m.CoupledCase("teste", 3.2, 0.03, 0.01)
    x, y = m.step(0.2, 0.7, 3.2, case)
    assert np.isfinite([x, y]).all()


def _check_v09(m):
    j = m.jacobian(np.asarray([0.5, 0.5]), 1.0, 0.3)
    assert j.shape == (2, 2) and j[0, 0] == pytest.approx(-1.0)


def _check_v10(m):
    assert m.proper_divisors(8) == (1, 2, 4)


def _check_v12(m):
    out = m.fixed_b_residual(np.asarray([0.5, 0.2, 1.05]), 2, 0.3)
    assert out.shape == (3,) and np.isfinite(out).all()


def _check_v17(m):
    out = m.iterate_c(np.asarray([0.0, 0.0]), 1.05, 0.3, 0.0, 16)
    assert out.shape == (2,) and np.isfinite(out).all()


def _check_v24(m):
    b, c = m.params(0.0)
    assert b == pytest.approx(0.30) and c == pytest.approx(0.0)


def _check_v34(m):
    q = np.asarray([0.1, 0.2, 0.05, 0.15, 0.12, 0.03, 0.07, 0.18, 1.05])
    out = m.residual(q, 4, 0.0, 4)
    assert out.shape == (9,) and np.isfinite(out).all()


def _check_v45(m):
    out = m.iterate_b(np.asarray([0.0, 0.0]), 1.05, 0.30, 16)
    assert out.shape == (2,) and np.isfinite(out).all()


CHECKS = {
    "fce_v01": _check_v01,
    "fce_v03": _check_v03,
    "fce_v04": _check_v04,
    "fce_v05": _check_v05,
    "fce_v06": _check_v06,
    "fce_v07": _check_v07,
    "fce_v08": _check_v08,
    "fce_v09": _check_v09,
    "fce_v10": _check_v10,
    "fce_v12": _check_v12,
    "fce_v17": _check_v17,
    "fce_v24": _check_v24,
    "fce_v34": _check_v34,
    "fce_v45": _check_v45,
}


@pytest.mark.parametrize("name", sorted(CHECKS))
def test_helper_numerico_puro(name):
    CHECKS[name](_load(name))


# ---------------------------------------------------------------- v41/v46


def test_fce_v41_residual_numba_concorda_com_residual_puro():
    m = _load("fce_v41")
    q = np.asarray([0.1, 0.2, 0.05, 0.15, 0.12, 0.03, 0.07, 0.18, 1.05])
    numba_out = m.residual_numba(q, 4, 0.0, 4, m.B, m.C)
    python_out = m.residual(q, 4, 0.0, 4)
    assert numba_out.shape == (2 * 4 + 1,)
    assert np.isfinite(numba_out).all()
    assert np.max(np.abs(numba_out - python_out)) < 1e-8


def test_fce_v46_residual_shooting_de_linha_do_audit():
    m46 = _load("fce_v46")
    m41 = _load("fce_v41")
    with (BASE / "audits_v46_c_grid.csv").open(newline="", encoding="utf-8") as h:
        row = next(
            r for r in csv.DictReader(h)
            if r["period"] == "512" and r["c"] == "-0.01"
        )
    period, segments = int(row["period"]), int(row["segments"])
    c, a = float(row["c"]), float(row["a_flip"])
    q = np.asarray([float(row[f"q_{i:02d}"]) for i in range(2 * segments)] + [a])
    # fechamento refeito com o iterador proprio da v46 (mesmo critério do CSV)
    closure = float(np.linalg.norm(m46.iterate_c(q[:2], a, c, period) - q[:2]))
    assert closure < 3e-7
    # residual de shooting: mesma função numba que a v46.metrics usa
    shoot = float(np.linalg.norm(
        m41.residual_numba(q, period, m46.ETA, segments, m46.B, c)
    ))
    assert shoot < 3e-7
    assert abs(shoot - float(row["shooting_residual"])) < 1e-9
