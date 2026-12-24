"""HG-04: fatorial centro x transformacao."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from experiments.hypothesis_generation.hd02 import FAMILIES, sample_params
from experiments.hypothesis_generation.hg01 import BINARY, UNARY, oracle_predict
from experiments.hypothesis_generation.hg02 import beam
from experiments.hypothesis_generation.hg03 import infer_center


def seeds_for(x, x_test, center, transforms):
    seeds = [("1", np.ones_like(x), np.ones_like(x_test), 1)]
    if "quad" in transforms:
        seeds.append((f"(x-{center:.2f})^2", (x - center) ** 2, (x_test - center) ** 2, 3))
    if "abs" in transforms:
        seeds.append((f"|x-{center:.2f}|", np.abs(x - center), np.abs(x_test - center), 2))
    if "id" in transforms:
        seeds.append(("x", x.copy(), x_test.copy(), 1))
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
    if kind == "shuffled":
        y = rng.permutation(np.sin(6 * x) + x) + rng.normal(0, sigma, len(x))
    x_test = np.concatenate([np.linspace(-0.5, -0.32, 10), np.linspace(1.32, 1.6, 15)])
    y_test = truth(x_test)
    n = len(x)
    bic_const = n * np.log(max(float(np.var(y)), 1e-18)) + np.log(n)
    # centro conhecido: pico/extremo da verdade em grade densa (so o centro)
    grid = np.linspace(-0.3, 1.3, 161)
    center_known = float(grid[np.argmax(np.abs(truth(grid) - np.median(truth(grid))))])
    center_inferred, _ = infer_center(x, y)

    def score(pred, train_pred, k_params):
        mse = float(np.mean((train_pred - y) ** 2))
        bic = n * np.log(max(mse, 1e-18)) + k_params * np.log(n)
        return {
            "ood_rmse": float(np.sqrt(np.mean((np.clip(pred, -1e6, 1e6) - y_test) ** 2))),
            "abstain": bool((bic_const - bic) < 10),
        }

    unary, binary = list(UNARY), list(BINARY)
    groups = {
        "A_conhecido_conhecida": (center_known, ("quad",)),
        "B_inferido_conhecida": (center_inferred, ("quad",)),
        "C_conhecido_inferida": (center_known, ("quad", "abs", "id")),
        "D_inferido_inferida": (center_inferred, ("quad", "abs", "id")),
    }
    record = {"kind": kind, "seed": seed,
              "center_known": center_known, "center_inferred": center_inferred}
    for name, (center, transforms) in groups.items():
        pred, train, expr, size = beam(
            x, y, x_test, seeds_for(x, x_test, center, transforms), unary, binary)
        record[name] = {**score(pred, train, size + 2), "expression": expr}
    pred_o, train_o = oracle_predict(kind, x, y, x_test, rng)
    record["oraculo"] = score(pred_o, train_o, 5)
    return record


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hg04.json")
    args = parser.parse_args()
    records = []
    seed = 20261490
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
