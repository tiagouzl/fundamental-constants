"""HG-07: variantes de composicao na gramatica condicionada."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from experiments.hypothesis_generation.hd02 import FAMILIES, sample_params
from experiments.hypothesis_generation.hg01 import BINARY, UNARY, oracle_predict
from experiments.hypothesis_generation.hg02 import beam
from experiments.hypothesis_generation.hg05 import TRUE_STRUCTURE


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

    unary, binary = list(UNARY), list(BINARY)
    seeds_a = [("u", u.copy(), u_test.copy(), 1), ("1", np.ones_like(x), np.ones_like(x_test), 1)]
    pred_a, train_a, expr_a, size_a = beam(x, y, x_test, seeds_a, unary, binary)
    pred_b, train_b, expr_b, size_b = beam(
        x, y, x_test, seeds_a, unary, binary, beam_size=30, max_size=9)
    seeds_c = [("1", np.ones_like(x), np.ones_like(x_test), 1)] + [
        (f"{s}u", s * u, s * u_test, 2) for s in (0.5, 1.0, 2.0, 4.0)]
    pred_c, train_c, expr_c, size_c = beam(x, y, x_test, seeds_c, unary, binary)
    pred_d, train_d, expr_d, size_d = beam(
        x, y, x_test, seeds_a, unary, binary, beam_size=120, max_size=7)
    pred_o, train_o = oracle_predict(kind, x, y, x_test, rng)
    return {
        "kind": kind, "seed": seed,
        "A_baseline": {**score(pred_a, train_a, size_a + 2), "expression": expr_a, "size": size_a},
        "B_profundidade": {**score(pred_b, train_b, size_b + 2), "expression": expr_b, "size": size_b},
        "C_blocos": {**score(pred_c, train_c, size_c + 2), "expression": expr_c, "size": size_c},
        "D_multiobjetivo": {**score(pred_d, train_d, size_d + 2), "expression": expr_d, "size": size_d},
        "oraculo": score(pred_o, train_o, 5),
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hg07.json")
    args = parser.parse_args()
    records = []
    seed = 20261550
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
