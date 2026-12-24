"""HG-03: simetria fornecida vs inferida."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from experiments.hypothesis_generation.hd02 import FAMILIES, sample_params
from experiments.hypothesis_generation.hg01 import BINARY, UNARY, oracle_predict
from experiments.hypothesis_generation.hg02 import beam


def infer_center(x, y):
    best = (np.inf, 0.5)
    for c in np.linspace(-0.1, 1.1, 49):
        ts = np.linspace(0.05, 0.6, 12)
        left = np.interp(c - ts, x, y, left=np.nan, right=np.nan)
        right = np.interp(c + ts, x, y, left=np.nan, right=np.nan)
        mask = np.isfinite(left) & np.isfinite(right)
        if mask.sum() < 6:
            continue
        score = float(np.nanmean((left[mask] - right[mask]) ** 2))
        if score < best[0]:
            best = (score, float(c))
    return best[1], best[0]


def sym_seeds(x, x_test, centers):
    seeds = [("x", x.copy(), x_test.copy(), 1),
             ("1", np.ones_like(x), np.ones_like(x_test), 1)]
    for c in centers:
        seeds.append((f"(x-{c:.2f})^2", (x - c) ** 2, (x_test - c) ** 2, 3))
        seeds.append((f"|x-{c:.2f}|", np.abs(x - c), np.abs(x_test - c), 2))
    return seeds


def run_case(kind, seed):
    rng = np.random.default_rng(seed)
    x = np.linspace(-0.3, 1.3, 40)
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
    y_noisy = truth(x) + rng.normal(0, 0.03, len(x))
    if kind == "shuffled":
        y = rng.permutation(np.sin(6 * x) + x) + rng.normal(0, sigma, len(x))
        y_noisy = y.copy()
    x_test = np.concatenate([np.linspace(-0.5, -0.32, 10), np.linspace(1.32, 1.6, 15)])
    y_test = truth(x_test)
    n = len(x)
    bic_const = n * np.log(max(float(np.var(y)), 1e-18)) + np.log(n)

    def score(pred, train_pred, k_params, yy=None):
        yy = y if yy is None else yy
        mse = float(np.mean((train_pred - yy) ** 2))
        bic = n * np.log(max(mse, 1e-18)) + k_params * np.log(n)
        return {
            "ood_rmse": float(np.sqrt(np.mean((np.clip(pred, -1e6, 1e6) - y_test) ** 2))),
            "abstain": bool((bic_const - bic) < 10),
        }

    unary, binary = list(UNARY), list(BINARY)
    pred_a, train_a, expr_a, size_a = beam(
        x, y, x_test, sym_seeds(x, x_test, np.linspace(-0.2, 1.2, 15)), unary, binary)
    center, asym = infer_center(x, y)
    pred_b, train_b, expr_b, size_b = beam(
        x, y, x_test, sym_seeds(x, x_test, [center]), unary, binary)
    center_c, _ = infer_center(x, y_noisy)
    pred_c, train_c, expr_c, size_c = beam(
        x, y_noisy, x_test, sym_seeds(x, x_test, [center_c]), unary, binary)
    pred_o, train_o = oracle_predict(kind, x, y, x_test, rng)
    return {
        "kind": kind, "seed": seed, "center_inferred": center, "asymmetry": asym,
        "A_fornecida": {**score(pred_a, train_a, size_a + 2), "expression": expr_a},
        "B_inferida": {**score(pred_b, train_b, size_b + 2), "expression": expr_b},
        "C_inferida_ruido": {**score(pred_c, train_c, size_c + 2, yy=y_noisy),
                             "expression": expr_c},
        "oraculo": score(pred_o, train_o, 5),
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hg03.json")
    args = parser.parse_args()
    records = []
    seed = 20261470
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
