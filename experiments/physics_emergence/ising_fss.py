"""Ising 2D: finite-size scaling com algoritmo de Wolff (cluster).

Modelo: spins s_i em {-1,+1}, rede quadrada periodica, H=-J soma_<ij> s_i s_j,
K=J/(k_B T). Kc exato (Onsager): 0.5*ln(1+sqrt(2)) = 0.4406867935...

O Metropolis dos experimentos iniciais sofre critical slowing down perto
de Kc, o que torna os cruzamentos do cumulante de Binder instaveis. O
algoritmo de Wolff vira clusters inteiros de spins alinhados com
probabilidade p=1-exp(-2K) por ligacao, reduzindo drasticamente a
autocorrelacao no ponto critico.

Observaveis por (L, K): momentos de m (magnetizacao por spin), |m|,
cumulante de Binder U4=1-<m^4>/(3<m^2>^2), suscetibilidade
chi=N(<m^2>-<|m|>^2) e energia por spin. Erros por jackknife sobre
replicas independentes.

Analise (no README): cruzamentos de U4 entre tamanhos -> Kc; chi_max(L)
~ L^(gamma/nu) com gamma/nu=7/4; <|m|>(Kc,L) ~ L^(-beta/nu) com
beta/nu=1/8; U4(Kc) universal ~0.6107.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np
from numba import njit

KC_EXACT = 0.5 * np.log(1.0 + np.sqrt(2.0))


@njit(cache=True)
def _rand(state):
    """xorshift64*: devolve (novo_estado, uniforme em [0,1))."""
    x = state
    x ^= x >> np.uint64(12)
    x ^= x << np.uint64(25)
    x ^= x >> np.uint64(27)
    state = x
    out = x * np.uint64(2685821657736338717)
    return state, (out >> np.uint64(11)) * (1.0 / 9007199254740992.0)


@njit(cache=True)
def wolff_run(L, K, burn_clusters, samples, sample_every, seed):
    """Uma replica: devolve momentos acumulados de m e energia."""
    state = np.uint64(seed % (2**63 - 1) + 88172645463325252)
    spins = np.empty((L, L), dtype=np.int64)
    for i in range(L):
        for j in range(L):
            state, u = _rand(state)
            spins[i, j] = 1 if u < 0.5 else -1
    p_add = 1.0 - np.exp(-2.0 * K)
    stack_x = np.empty(L * L, dtype=np.int64)
    stack_y = np.empty(L * L, dtype=np.int64)
    m_sum = 0.0
    abs_m_sum = 0.0
    m2_sum = 0.0
    m4_sum = 0.0
    e_sum = 0.0
    total_clusters = burn_clusters + samples * sample_every
    for step in range(total_clusters):
        state, u = _rand(state)
        sx = int(u * L) % L
        state, u = _rand(state)
        sy = int(u * L) % L
        target = spins[sx, sy]
        spins[sx, sy] = -target
        stack_x[0] = sx
        stack_y[0] = sy
        top = 1
        while top > 0:
            top -= 1
            x = stack_x[top]
            y = stack_y[top]
            nx = x + 1 if x + 1 < L else 0
            if spins[nx, y] == target:
                state, u = _rand(state)
                if u < p_add:
                    spins[nx, y] = -target
                    stack_x[top] = nx
                    stack_y[top] = y
                    top += 1
            nx = x - 1 if x > 0 else L - 1
            if spins[nx, y] == target:
                state, u = _rand(state)
                if u < p_add:
                    spins[nx, y] = -target
                    stack_x[top] = nx
                    stack_y[top] = y
                    top += 1
            ny = y + 1 if y + 1 < L else 0
            if spins[x, ny] == target:
                state, u = _rand(state)
                if u < p_add:
                    spins[x, ny] = -target
                    stack_x[top] = x
                    stack_y[top] = ny
                    top += 1
            ny = y - 1 if y > 0 else L - 1
            if spins[x, ny] == target:
                state, u = _rand(state)
                if u < p_add:
                    spins[x, ny] = -target
                    stack_x[top] = x
                    stack_y[top] = ny
                    top += 1
        if step >= burn_clusters and (step - burn_clusters) % sample_every == 0:
            m = spins.sum() / (L * L)
            e = 0.0
            for i in range(L):
                ip = i + 1 if i + 1 < L else 0
                for j in range(L):
                    jp = j + 1 if j + 1 < L else 0
                    e -= spins[i, j] * (spins[ip, j] + spins[i, jp])
            e /= L * L
            m_sum += m
            abs_m_sum += abs(m)
            m2_sum += m * m
            m4_sum += m * m * m * m
            e_sum += e
    n = float(samples)
    return m_sum / n, abs_m_sum / n, m2_sum / n, m4_sum / n, e_sum / n


def jackknife(values):
    """Media e erro jackknife de um observavel calculado por replica."""
    values = np.asarray(values, dtype=float)
    mean = values.mean()
    n = len(values)
    if n < 2:
        return mean, 0.0
    loo = (values.sum() - values) / (n - 1)
    err = np.sqrt((n - 1) * np.sum((loo - loo.mean()) ** 2))
    return mean, err


def measure(L, K, replicas, burn, samples, sample_every, seed0):
    rows = []
    for r in range(replicas):
        rows.append(
            wolff_run(L, K, burn, samples, sample_every, seed0 + 100003 * r + L)
        )
    arr = np.asarray(rows)  # replicas x (m, |m|, m2, m4, e)
    n = L * L
    # observaveis por replica (jackknife sobre replicas)
    abs_m = arr[:, 1]
    binder = 1.0 - arr[:, 3] / (3.0 * arr[:, 2] ** 2)
    chi = n * (arr[:, 2] - arr[:, 1] ** 2)
    out = {"size": L, "K": K, "replicas": replicas, "samples_per_replica": samples}
    replica_rows = [
        {"size": L, "K": K, "replica": r, "m": arr[r, 0], "abs_m": arr[r, 1],
         "m2": arr[r, 2], "m4": arr[r, 3], "energy_per_spin": arr[r, 4]}
        for r in range(replicas)
    ]
    for name, vals in (
        ("mean_abs_m", abs_m),
        ("binder_U4", binder),
        ("chi_abs", chi),
        ("energy_per_spin", arr[:, 4]),
    ):
        mean, err = jackknife(vals)
        out[name] = mean
        out[name + "_se"] = err
    return out, replica_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=[16, 32, 64, 128])
    parser.add_argument("--k-values", type=float, nargs="+", default=None)
    parser.add_argument("--replicas", type=int, default=8)
    parser.add_argument("--burn-clusters", type=int, default=2000)
    parser.add_argument("--samples", type=int, default=4000)
    parser.add_argument("--sample-every", type=int, default=5)
    parser.add_argument("--seed", type=int, default=20261223)
    parser.add_argument("--replica-csv", type=Path, default=None)
    parser.add_argument(
        "--csv",
        type=Path,
        default=Path("experiments/physics_emergence/results/ising_fss.csv"),
    )
    args = parser.parse_args()
    if args.k_values is None:
        args.k_values = [round(KC_EXACT + d, 6) for d in
                         (-0.008, -0.006, -0.004, -0.002, -0.001, 0.0,
                          0.001, 0.002, 0.004, 0.006, 0.008)]
    rows = []
    replica_rows = []
    for L in args.sizes:
        for K in args.k_values:
            row, reps = measure(L, K, args.replicas, args.burn_clusters,
                                args.samples, args.sample_every, args.seed)
            rows.append(row)
            replica_rows.extend(reps)
            print(
                f"L={L:3d} K={K:.6f} |m|={row['mean_abs_m']:.5f} "
                f"U4={row['binder_U4']:.5f}+-{row['binder_U4_se']:.5f} "
                f"chi={row['chi_abs']:.2f}+-{row['chi_abs_se']:.2f}",
                flush=True,
            )
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    with args.csv.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"CSV: {args.csv} ({len(rows)} linhas)")
    if args.replica_csv is not None:
        args.replica_csv.parent.mkdir(parents=True, exist_ok=True)
        with args.replica_csv.open("w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=list(replica_rows[0]))
            w.writeheader()
            w.writerows(replica_rows)
        print(f"CSV replicas: {args.replica_csv} ({len(replica_rows)} linhas)")


if __name__ == "__main__":
    main()
