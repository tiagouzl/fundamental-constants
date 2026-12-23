"""Ising FSS: algoritmo de Wolff e resultados da grade L=16..128."""
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "experiments" / "physics_emergence"))

KC = 0.5 * np.log(1.0 + np.sqrt(2.0))


def _rows():
    path = ROOT / "experiments" / "physics_emergence" / "results" / "ising_fss.csv"
    with path.open(newline="", encoding="utf-8") as h:
        return list(csv.DictReader(h))


def test_wolff_observaveis_sao_consistentes():
    from ising_fss import wolff_run

    _m, abs_m, m2, m4, e = wolff_run(16, KC, 200, 200, 2, 12345)
    assert 0.4 < abs_m < 0.9
    assert m2 >= abs_m**2 - 1e-9
    assert m4 <= m2  # |m|<=1
    assert -2.0 < e < 0.0
    binder = 1.0 - m4 / (3.0 * m2**2)
    assert 0.4 < binder < 0.75


def test_grade_fss_cruzamentos_convergem_para_kc():
    rows = _rows()
    assert {int(r["size"]) for r in rows} == {16, 32, 64, 128}
    data = {}
    for r in rows:
        data.setdefault(int(r["size"]), []).append(r)
    for rows_l in data.values():
        rows_l.sort(key=lambda r: float(r["K"]))

    def crossing(l1, l2):
        ks = [float(r["K"]) for r in data[l1]]
        d = [
            float(a["binder_U4"]) - float(b["binder_U4"])
            for a, b in zip(data[l1], data[l2], strict=True)
        ]
        for i in range(len(ks) - 1):
            if d[i] * d[i + 1] < 0:
                return ks[i] - d[i] * (ks[i + 1] - ks[i]) / (d[i + 1] - d[i])
        return None

    kc_small = crossing(16, 32)
    kc_large = crossing(64, 128)
    assert kc_small is not None and kc_large is not None
    assert abs(kc_large - KC) < abs(kc_small - KC)
    assert abs(kc_large - KC) < 5e-4


def test_expoentes_proximos_da_teoria():
    rows = _rows()
    data = {}
    for r in rows:
        data.setdefault(int(r["size"]), []).append(r)
    sizes = sorted(data)
    ms = []
    for L in sizes:
        data[L].sort(key=lambda r: float(r["K"]))
        ks = np.array([float(r["K"]) for r in data[L]])
        ms.append(np.interp(KC, ks, [float(r["mean_abs_m"]) for r in data[L]]))
    beta_nu = -np.polyfit(np.log(sizes), np.log(ms), 1)[0]
    assert abs(beta_nu - 0.125) < 0.03
