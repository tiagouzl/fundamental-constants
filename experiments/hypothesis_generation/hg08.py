"""HG-08: validacao - aleatoria, nulo, familias novas."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from experiments.hypothesis_generation.hd01 import kernel_ridge_predict
from experiments.hypothesis_generation.hg01 import (
    BINARY,
    UNARY,
    affine_fit,
)
from experiments.hypothesis_generation.hg02 import beam

NEW_FAMILIES = {
    "sech": lambda x, p: p[0] / np.cosh(p[1] * (x - p[2])) + p[3],
    "cauchy_pow": lambda x, p: p[0] / (1 + np.abs((x - p[1]) / p[2]) ** 3) + p[3],
    "exp_quad_asym": lambda x, p: p[0] * np.exp(-((x - p[1]) / p[2]) ** 2) + p[3] * x + p[4],
    "sin_damped2": lambda x, p: p[0] * np.sin(p[1] * (x - p[2])) * np.exp(-p[3] * np.abs(x - p[2])) + p[4],
    "sqrt_sat": lambda x, p: p[0] * (x - p[1]) / np.sqrt(1 + (p[2] * (x - p[1])) ** 2) + p[3],
    "log_ratio": lambda x, p: p[0] * np.log(1 + np.exp(p[1] * (x - p[2]))) + p[3],
    "gauss2": lambda x, p: p[0] * np.exp(-((x - p[1]) / p[2]) ** 2) + 0.4 * np.exp(-((x - p[1] - 0.5) / 0.2) ** 2) + p[3],
    "pow_sat": lambda x, p: p[0] * np.sign(x - p[1]) * np.abs(x - p[1]) ** 0.5 / (1 + np.abs(x - p[1])) + p[2],
    "cos_bump": lambda x, p: p[0] * np.cos(np.clip(p[1] * (x - p[2]), -1.5, 1.5)) ** 4 + p[3],
    "inv_sqrt": lambda x, p: p[0] / np.sqrt(1 + (p[1] * (x - p[2])) ** 2) + p[3],
    "tanh_cubic": lambda x, p: p[0] * np.tanh(p[1] * (x - p[2]) + 0.3 * (x - p[2]) ** 3) + p[3],
    "exp_sin": lambda x, p: p[0] * np.exp(-p[1] * (x - p[2]) ** 2) * np.cos(p[3] * (x - p[2])) + p[4],
}


def sample_new(rng, kind):
    base = [rng.uniform(0.5, 1.0), rng.uniform(1.5, 3.0), rng.uniform(0.3, 0.7),
            rng.uniform(0.0, 0.3), rng.uniform(0.1, 0.4)]
    if kind in ("cauchy_pow", "exp_quad_asym", "gauss2", "pow_sat"):
        base[1] = rng.uniform(0.3, 0.7)
        base[2] = rng.uniform(0.15, 0.4)
    return base


def random_search(u, y, u_test, rng, budget=4000):
    best = None
    unary = list(UNARY.values())
    binary = list(BINARY.values())
    for _ in range(budget):
        vals, vals_test = u.copy(), u_test.copy()
        size = 1
        for _step in range(rng.integers(1, 5)):
            if rng.random() < 0.6:
                func = unary[rng.integers(len(unary))]
                with np.errstate(all="ignore"):
                    vals, vals_test = func(vals), func(vals_test)
            else:
                func = binary[rng.integers(len(binary))]
                with np.errstate(all="ignore"):
                    vals, vals_test = func(vals, u), func(vals_test, u_test)
            size += 1
            if not np.all(np.isfinite(vals)) or np.max(np.abs(vals)) > 1e4:
                break
        if not np.all(np.isfinite(vals)) or np.std(vals) < 1e-9:
            continue
        mse, coef = affine_fit(vals, y)
        score = mse * (1 + 0.02 * size)
        if best is None or score < best[0]:
            best = (score, vals, vals_test, coef, size)
    _s, vals, vals_test, coef, size = best
    return (np.clip(coef[0] + coef[1] * vals_test, -5, 5),
            np.clip(coef[0] + coef[1] * vals, -5, 5), size)


def run_case(kind, seed, null=False):
    rng = np.random.default_rng(seed)
    x = np.linspace(-0.3, 1.3, 40)
    if null:
        y = rng.normal(0.5, 0.05, len(x)) if seed % 2 else rng.permutation(np.sin(6 * x))
        truth = lambda t: np.full_like(t, 0.5)
        center = 0.5
    else:
        params = sample_new(rng, kind)
        func = NEW_FAMILIES[kind]
        truth = lambda t, func=func, params=params: func(t, params)
        y = truth(x) + rng.normal(0, 0.01, len(x))
        center = float(params[2]) if kind not in ("cauchy_pow", "exp_quad_asym", "gauss2", "pow_sat") else float(params[1])
    x_test = np.concatenate([np.linspace(-0.5, -0.32, 10), np.linspace(1.32, 1.6, 15)])
    y_test = truth(x_test)
    n = len(x)
    bic_const = n * np.log(max(float(np.var(y)), 1e-18)) + np.log(n)
    u = (x - center) ** 2
    u_test = (x_test - center) ** 2

    def score(pred, train_pred, k_params):
        mse = float(np.mean((train_pred - y) ** 2))
        bic = n * np.log(max(mse, 1e-18)) + k_params * np.log(n)
        return {
            "ood_rmse": float(np.sqrt(np.mean((np.clip(pred, -1e6, 1e6) - y_test) ** 2))),
            "abstain": bool((bic_const - bic) < 10),
        }

    seeds = [("u", u.copy(), u_test.copy(), 1), ("1", np.ones_like(x), np.ones_like(x_test), 1)]
    pred_a, train_a, _e, size_a = beam(x, y, x_test, seeds, list(UNARY), list(BINARY))
    pred_b, train_b, size_b = random_search(u, y, u_test, rng)
    pred_c, train_c = kernel_ridge_predict(x, y, x_test)
    return {"kind": kind, "seed": seed, "null": null,
            "A_condicionada": score(pred_a, train_a, size_a + 2),
            "B_aleatoria": score(pred_b, train_b, size_b + 2),
            "C_kernel": score(pred_c, train_c, 5)}


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hg08.json")
    args = parser.parse_args()
    records = []
    seed = 20261570
    for family in NEW_FAMILIES:
        for _ in range(4):
            seed += 1
            records.append(run_case(family, seed))
            print(family, seed, flush=True)
            args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
    for i in range(30):
        seed += 1
        records.append(run_case("null", seed, null=True))
        print("null", seed, flush=True)
        args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
    print("concluido")


if __name__ == "__main__":
    main()
