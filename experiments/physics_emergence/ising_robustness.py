"""Ising 2D: auditoria de robustez estatistica do data collapse.

Usa os momentos por replica (ising_fss_replicas.csv, 16 replicas com
sementes independentes da rodada original) para:

1. Bootstrap sobre replicas: reamostra replicas com reposicao em cada
   (L,K), recalcula observaveis e reajusta os expoentes do colapso;
   reporta mediana e intervalo de 68% dos expoentes ajustados.
2. Leave-one-size-out: refaz o colapso retirando um tamanho de cada vez.
3. Fixo vs livre: compara o espalhamento do colapso com expoentes
   teoricos fixos contra expoentes livres, com penalidade tipo AIC
   (2 parametros livres a mais precisam reduzir o espalhamento de
   forma compativel).

A metrica de colapso e a de ising_collapse.collapse_scatter.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from experiments.physics_emergence.ising_collapse import collapse_scatter, scan

RESULTS = Path("experiments/physics_emergence/results")
THEORY = {
    "binder_U4": (1.0, 0.0),
    "mean_abs_m": (1.0, 0.125),
    "chi_abs": (1.0, -1.75),
}
SCANS = {
    "binder_U4": (np.linspace(0.8, 1.25, 46), None),
    "mean_abs_m": (np.linspace(0.8, 1.25, 46), np.linspace(0.05, 0.20, 31)),
    "chi_abs": (np.linspace(0.8, 1.25, 46), np.linspace(-2.0, -1.5, 51)),
}


def load_replicas():
    """{(L,K): array replicas x (abs_m, m2, m4)}"""
    groups = {}
    with (RESULTS / "ising_fss_replicas.csv").open(newline="", encoding="utf-8") as h:
        for row in csv.DictReader(h):
            key = (int(row["size"]), float(row["K"]))
            groups.setdefault(key, []).append(
                [float(row["abs_m"]), float(row["m2"]), float(row["m4"])]
            )
    return {k: np.asarray(v) for k, v in groups.items()}


def build_data(groups, rng=None, sizes=None):
    """Monta o formato de ising_collapse.load a partir das replicas.

    Com rng, reamostra replicas com reposicao (bootstrap).
    """
    data = {}
    for (L, K), arr in sorted(groups.items()):
        if sizes is not None and L not in sizes:
            continue
        if rng is not None:
            idx = rng.integers(0, len(arr), len(arr))
            sample = arr[idx]
        else:
            sample = arr
        abs_m = sample[:, 0]
        binder = 1.0 - sample[:, 2] / (3.0 * sample[:, 1] ** 2)
        chi = L * L * (sample[:, 1] - sample[:, 0] ** 2)
        row = {"size": L, "K": K}
        for name, vals in (
            ("mean_abs_m", abs_m), ("binder_U4", binder), ("chi_abs", chi),
        ):
            row[name] = float(vals.mean())
            row[name + "_se"] = float(vals.std(ddof=1) / np.sqrt(len(vals)))
        data.setdefault(L, []).append(row)
    for rows in data.values():
        rows.sort(key=lambda r: r["K"])
    return data


def fit(data, column):
    nu_values, y_values = SCANS[column]
    y0 = THEORY[column][1]
    return scan(data, column, y0, nu_values, y_values)


def main():
    groups = load_replicas()
    sizes = sorted({L for L, _ in groups})
    print(f"tamanhos {sizes}, replicas por ponto: "
          f"{len(next(iter(groups.values())))}")

    data = build_data(groups)
    print("\n== fixo (teoria) vs livre ==")
    for column, (nu_t, y_t) in THEORY.items():
        s_fixed = collapse_scatter(data, column, nu_t, y_t)
        s_free, nu_f, y_f = fit(data, column)
        n_free = 1 if column == "binder_U4" else 2
        # penalidade tipo AIC sobre o espalhamento ao quadrado
        aic_fixed = np.log(s_fixed**2)
        aic_free = np.log(s_free**2) + 2 * n_free / 41
        print(
            f"{column}: fixo={s_fixed:.2f} sigma, livre={s_free:.2f} sigma "
            f"(nu={nu_f:.3f}, y={y_f:.3f}); AIC fixo={aic_fixed:.3f} "
            f"livre={aic_free:.3f}"
        )

    print("\n== leave-one-size-out (espalhamento com expoentes teoricos) ==")
    for drop in sizes:
        sub = build_data(groups, sizes=[s for s in sizes if s != drop])
        parts = []
        for column, (nu_t, y_t) in THEORY.items():
            parts.append(f"{column}={collapse_scatter(sub, column, nu_t, y_t):.2f}")
        print(f"sem L={drop}: " + ", ".join(parts))

    print("\n== bootstrap sobre replicas (200 reamostragens) ==")
    rng = np.random.default_rng(20261223)
    fits = {column: [] for column in THEORY}
    for _ in range(200):
        boot = build_data(groups, rng=rng)
        for column in THEORY:
            _, nu_f, y_f = fit(boot, column)
            fits[column].append((nu_f, y_f))
    for column, vals in fits.items():
        arr = np.asarray(vals)
        for i, name in enumerate(("nu", "y")):
            if column == "binder_U4" and name == "y":
                continue
            med = np.median(arr[:, i])
            lo, hi = np.percentile(arr[:, i], [16, 84])
            print(f"{column} {name}: {med:.3f} [{lo:.3f}, {hi:.3f}]")


if __name__ == "__main__":
    main()
