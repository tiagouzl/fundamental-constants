"""Ising 2D: data collapse do finite-size scaling.

Hipotese de escala: perto de Kc, observaveis de tamanhos diferentes sao
funcoes universais da variavel escalada x=(K-Kc)*L^(1/nu):

    U4(L,K)        = f_U(x)
    |m|(L,K)       = L^(-beta/nu)  f_m(x)
    chi(L,K)       = L^(gamma/nu)  f_chi(x)

com nu=1, beta/nu=1/8, gamma/nu=7/4 para o Ising 2D. Este script mede
a qualidade do colapso: para parametros candidatos, interpola a curva
de cada tamanho numa grade comum de x e calcula o espalhamento RMS
entre tamanhos, normalizado pelo erro estatistico medio. Varre nu
(Binder), (nu, beta/nu) (magnetizacao) e (nu, gamma/nu) (chi) e
reporta os minimos, comparando com os valores teoricos e com o
espalhamento sem escala (nu -> infinito, sem reescala vertical).
"""

from __future__ import annotations

import csv
import itertools
from pathlib import Path

import numpy as np

KC = 0.5 * np.log(1.0 + np.sqrt(2.0))
RESULTS = Path("experiments/physics_emergence/results")


def load(name):
    data = {}
    with (RESULTS / name).open(newline="", encoding="utf-8") as h:
        for row in csv.DictReader(h):
            data.setdefault(int(row["size"]), []).append(row)
    for rows in data.values():
        rows.sort(key=lambda r: float(r["K"]))
    return data


def collapse_scatter(data, column, nu, y_exponent, x_range=(-1.5, 1.5)):
    """Espalhamento RMS entre curvas escaladas, em unidades do erro medio."""
    curves = []
    for L, rows in sorted(data.items()):
        ks = np.array([float(r["K"]) for r in rows])
        ys = np.array([float(r[column]) for r in rows]) * L**y_exponent
        errs = np.array([float(r[column + "_se"]) for r in rows]) * L**y_exponent
        xs = (ks - KC) * L ** (1.0 / nu)
        curves.append((xs, ys, errs))
    lo = max(x_range[0], max(c[0].min() for c in curves))
    hi = min(x_range[1], min(c[0].max() for c in curves))
    if hi <= lo:
        return np.inf
    grid = np.linspace(lo, hi, 41)
    interp = np.array([np.interp(grid, xs, ys) for xs, ys, _ in curves])
    err_mean = np.mean(
        [np.interp(grid, xs, errs) for xs, _, errs in curves]
    )
    scatter = np.sqrt(np.mean(np.var(interp, axis=0)))
    return scatter / max(err_mean, 1e-12)


def scan(data, column, y_exponent, nu_values, y_values=None):
    best = None
    for nu, y_exp in itertools.product(nu_values, y_values if y_values is not None else [y_exponent]):
        s = collapse_scatter(data, column, nu, y_exp)
        if best is None or s < best[0]:
            best = (s, nu, y_exp)
    return best


def main():
    data = load("ising_fss_fine.csv")
    print(f"tamanhos: {sorted(data)}, Kc={KC:.10f}")

    # Binder: so nu
    s_theory = collapse_scatter(data, "binder_U4", 1.0, 0.0)
    s_none = collapse_scatter(data, "binder_U4", 1e9, 0.0, x_range=(-0.004, 0.004))
    best = scan(data, "binder_U4", 0.0, np.linspace(0.7, 1.4, 141))
    print(
        f"Binder: espalhamento sem escala={s_none:.2f} sigma, "
        f"teoria (nu=1)={s_theory:.2f} sigma, "
        f"melhor nu={best[1]:.3f} com {best[0]:.2f} sigma"
    )

    # Magnetizacao: nu e beta/nu
    s_theory = collapse_scatter(data, "mean_abs_m", 1.0, 0.125)
    best = scan(
        data, "mean_abs_m", 0.125,
        np.linspace(0.8, 1.25, 91), np.linspace(0.05, 0.20, 61),
    )
    print(
        f"Magnetizacao: teoria (nu=1, beta/nu=0.125)={s_theory:.2f} sigma, "
        f"melhor nu={best[1]:.3f}, beta/nu={best[2]:.3f} com {best[0]:.2f} sigma"
    )

    # Suscetibilidade: nu e gamma/nu (y = chi * L^(-gamma/nu))
    s_theory = collapse_scatter(data, "chi_abs", 1.0, -1.75)
    best = scan(
        data, "chi_abs", -1.75,
        np.linspace(0.8, 1.25, 91), np.linspace(-2.0, -1.5, 101),
    )
    print(
        f"Suscetibilidade: teoria (nu=1, gamma/nu=1.75)={s_theory:.2f} sigma, "
        f"melhor nu={best[1]:.3f}, gamma/nu={-best[2]:.3f} com {best[0]:.2f} sigma"
    )

    # Cruzamentos e chi_max na grade fina
    sizes = sorted(data)
    for l1, l2 in itertools.pairwise(sizes):
        ks = [float(r["K"]) for r in data[l1]]
        d = [
            float(a["binder_U4"]) - float(b["binder_U4"])
            for a, b in zip(data[l1], data[l2], strict=True)
        ]
        for i in range(len(ks) - 1):
            if d[i] * d[i + 1] < 0:
                kc = ks[i] - d[i] * (ks[i + 1] - ks[i]) / (d[i + 1] - d[i])
                print(f"cruzamento {l1}/{l2}: Kc={kc:.6f} (desvio {kc - KC:+.6f})")
    chis = []
    for L in sizes:
        r = max(data[L], key=lambda r: float(r["chi_abs"]))
        chis.append(float(r["chi_abs"]))
        print(f"L={L}: chi_max={chis[-1]:.2f} em K={r['K']}")
    for i in range(len(sizes) - 1):
        g = np.log(chis[i + 1] / chis[i]) / np.log(sizes[i + 1] / sizes[i])
        print(f"gamma/nu par {sizes[i]}/{sizes[i + 1]}: {g:.4f}")


if __name__ == "__main__":
    main()
