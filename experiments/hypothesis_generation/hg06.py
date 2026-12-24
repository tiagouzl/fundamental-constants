"""HG-06: composicao da lei sob estrutura controlada."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from experiments.hypothesis_generation.hd02 import FAMILIES, sample_params
from experiments.hypothesis_generation.hg01 import (
    BINARY,
    UNARY,
    beam_compose,
    oracle_predict,
)
from experiments.hypothesis_generation.hg02 import beam
from experiments.hypothesis_generation.hg05 import TRUE_STRUCTURE


def relations_predict(u, y, u_test):
    candidates = []
    def add(name, func, p0):
        try:
            sol = least_squares(lambda p: np.clip(func(u, p), -1e6, 1e6) - y, p0, max_nfev=300)
            mse = float(np.mean((np.clip(func(u, sol.x), -1e6, 1e6) - y) ** 2))
            candidates.append((mse, name, func, sol.x))
        except (ValueError, RuntimeError):
            candidates.append((np.inf, name, func, np.array(p0, dtype=float)))
    add("racional", lambda t, p: p[0] / (1 + p[1] * np.abs(t)) + p[2], [1, 1, 0])
    add("exp", lambda t, p: p[0] * np.exp(-p[1] * np.abs(t)) + p[2], [1, 1, 0])
    add("log", lambda t, p: p[0] * np.log(1 + p[1] * np.abs(t)) + p[2], [0.3, 2, 0])
    add("potencia", lambda t, p: p[0] * np.sqrt(1 + p[1] * np.abs(t)) + p[2], [0.4, 2, 0])
    add("tanh", lambda t, p: p[0] * np.tanh(p[1] * t) + p[2], [0.6, 2, 0.3])
    add("gauss", lambda t, p: p[0] * np.exp(-p[1] * t**2) + p[2], [1, 2, 0])
    candidates.sort(key=lambda item: item[0])
    _mse, name, func, params = candidates[0]
    return (np.clip(func(u_test, params), -5, 5), np.clip(func(u, params), -5, 5), name)


def run_case(kind, seed):
    rng = np.random.default_rng(seed)
    x = np.linspace(-0.3, 1.3, 40)
    params = None
    if kind in FAMILIES:
        params = sample_params(rng, kind)
        func = FAMILIES[kind]

        def truth(t, func=func, params=params):
            return func(t, params)
    elif kind == "noise":
        def truth(t):
            return np.full_like(t, 0.5)
    elif kind == "constant":
        def truth(t):
            return np.full_like(t, 0.7)
    else:
        def truth(t):
            return np.full_like(t, 0.5)
    sigma = 0.05 if kind == "noise" else 0.01
    y = truth(x) + rng.normal(0, sigma, len(x))
    if kind == "shuffled":
        y = rng.permutation(np.sin(6 * x) + x) + rng.normal(0, sigma, len(x))
    x_test = np.concatenate([np.linspace(-0.5, -0.32, 10), np.linspace(1.32, 1.6, 15)])
    y_test = truth(x_test)
    n = len(x)
    bic_const = n * np.log(max(float(np.var(y)), 1e-18)) + np.log(n)
    if params is not None and TRUE_STRUCTURE[kind][0] is not None:
        center = float(params[TRUE_STRUCTURE[kind][0]])
        transform = TRUE_STRUCTURE[kind][1]
    else:
        center, transform = 0.5, "id"
    u = (x - center) ** 2 if transform == "quad" else (x - center)
    u_test = (x_test - center) ** 2 if transform == "quad" else (x_test - center)

    def score(pred, train_pred, k_params):
        mse = float(np.mean((train_pred - y) ** 2))
        bic = n * np.log(max(mse, 1e-18)) + k_params * np.log(n)
        return {
            "ood_rmse": float(np.sqrt(np.mean((np.clip(pred, -1e6, 1e6) - y_test) ** 2))),
            "abstain": bool((bic_const - bic) < 10),
        }

    pred_a, train_a, expr_a, size_a = beam_compose(x, y, x_test)
    seeds_b = [("u", u.copy(), u_test.copy(), 1),
               ("1", np.ones_like(x), np.ones_like(x_test), 1)]
    pred_b, train_b, expr_b, size_b = beam(x, y, x_test, seeds_b, list(UNARY), list(BINARY))
    pred_c, train_c, rel_c = relations_predict(u, y, u_test)
    # D hierarquica: relacoes com escala livre em u + feixe, melhor por BIC de treino
    pred_d, train_d, expr_d, size_d = beam(
        x, y, x_test,
        [("u", u.copy(), u_test.copy(), 1), ("2u", 2 * u, 2 * u_test, 2),
         ("u/2", u / 2, u_test / 2, 2), ("1", np.ones_like(x), np.ones_like(x_test), 1)],
        list(UNARY), list(BINARY))
    pred_o, train_o = oracle_predict(kind, x, y, x_test, rng)
    return {
        "kind": kind, "seed": seed,
        "A_cega": {**score(pred_a, train_a, size_a + 2), "expression": expr_a},
        "B_gramatica": {**score(pred_b, train_b, size_b + 2), "expression": expr_b},
        "C_relacoes": {**score(pred_c, train_c, 3), "expression": rel_c},
        "D_hierarquica": {**score(pred_d, train_d, size_d + 2), "expression": expr_d},
        "oraculo": score(pred_o, train_o, 5),
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hg06.json")
    args = parser.parse_args()
    records = []
    seed = 20261530
    for family in FAMILIES:
        for _ in range(2):
            seed += 1
            records.append(run_case(family, seed))
            print(family, seed, flush=True)
            args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
    for kind in ("noise", "shuffled", "constant"):
        seed += 1
        records.append(run_case(kind, seed))
        print(kind, seed, flush=True)
        args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
    print("concluido")


if __name__ == "__main__":
    main()
