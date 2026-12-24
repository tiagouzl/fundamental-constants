"""HD-02: invariantes fora do repertorio + adversariais."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from experiments.hypothesis_generation.hd01 import (
    SR_FLAGS,
    invariant_predict,
    kernel_ridge_predict,
)
from experiments.symbolic_discovery.sr03 import (
    evaluate_tree,
    symbolic_regression,
    to_string,
    tree_size,
)

FAMILIES = {
    "lorentziana": lambda x, p: p[0] / (1 + ((x - p[1]) / p[2]) ** 2) + p[3],
    "sinc": lambda x, p: p[0] * np.sinc(p[1] * (x - p[2])) + p[3],
    "logcosh": lambda x, p: p[0] * np.log(np.cosh(p[1] * (x - p[2]))) + p[3],
    "raiz_quad": lambda x, p: p[0] * np.sqrt(1 + (p[1] * (x - p[2])) ** 2) + p[3],
    "cos2_amort": lambda x, p: p[0] * np.cos(p[1] * x + p[2]) ** 2 * np.exp(-p[3] * x) + p[4],
    "impar_gauss": lambda x, p: p[0] * (x - p[1]) * np.exp(-((x - p[1]) / p[2]) ** 2) + p[3],
    # adversariais
    "adv_cauda_linear": lambda x, p: p[0] * np.tanh(p[1] * (x - p[2])) + p[3] * x + p[4],
    "adv_pico_assim": lambda x, p: p[0] * np.exp(-((x - p[1]) / np.where(x < p[1], p[2], p[3])) ** 2) + p[4],
}


def sample_params(rng, kind):
    if kind == "lorentziana":
        return [rng.uniform(0.6, 1.1), rng.uniform(0.3, 0.7), rng.uniform(0.15, 0.35), rng.uniform(0, 0.3)]
    if kind == "sinc":
        return [rng.uniform(0.6, 1.0), rng.uniform(1.5, 3), rng.uniform(0.3, 0.7), rng.uniform(0.2, 0.4)]
    if kind == "logcosh":
        return [rng.uniform(0.2, 0.5), rng.uniform(1.5, 3), rng.uniform(0.3, 0.7), rng.uniform(0, 0.3)]
    if kind == "raiz_quad":
        return [rng.uniform(0.3, 0.6), rng.uniform(1, 2.5), rng.uniform(0.3, 0.7), rng.uniform(0, 0.3)]
    if kind == "cos2_amort":
        return [rng.uniform(0.6, 1.0), rng.uniform(3, 6), rng.uniform(0, 3),
                rng.uniform(0.3, 1.2), rng.uniform(0.1, 0.3)]
    if kind == "impar_gauss":
        return [rng.uniform(1.5, 2.5), rng.uniform(0.3, 0.7), rng.uniform(0.25, 0.45), rng.uniform(0.3, 0.5)]
    if kind == "adv_cauda_linear":
        return [rng.uniform(0.4, 0.7), rng.uniform(2, 4), rng.uniform(0.3, 0.7),
                rng.uniform(0.25, 0.45), rng.uniform(0.2, 0.4)]
    return [rng.uniform(0.7, 1.1), rng.uniform(0.3, 0.7), rng.uniform(0.1, 0.2),
            rng.uniform(0.35, 0.55), rng.uniform(0, 0.25)]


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

    def score(pred, train_pred, k_params):
        mse = float(np.mean((train_pred - y) ** 2))
        bic = n * np.log(max(mse, 1e-18)) + k_params * np.log(n)
        return {
            "ood_rmse": float(np.sqrt(np.mean((np.clip(pred, -1e6, 1e6) - y_test) ** 2))),
            "abstain": bool((bic_const - bic) < 10),
        }

    pred_a, train_a = kernel_ridge_predict(x, y, x_test)
    tree, _s, _stats = symbolic_regression(x, y, seed=seed, **SR_FLAGS)
    with np.errstate(all="ignore"):
        pred_b = evaluate_tree(tree, x_test)
        train_b = evaluate_tree(tree, x)
    pred_b = np.where(np.isfinite(pred_b), pred_b, 0.0)
    train_b = np.where(np.isfinite(train_b), train_b, 0.0)
    pred_c, train_c, inv_name, _bic = invariant_predict(x, y, x_test)
    return {
        "kind": kind, "seed": seed,
        "A_flexivel": score(pred_a, train_a, 5),
        "B_simbolica": {**score(pred_b, train_b, tree_size(tree)),
                        "expression": to_string(tree)},
        "C_invariantes": {**score(pred_c, train_c, 5), "invariant": inv_name},
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hd02.json")
    args = parser.parse_args()
    records = []
    seed = 20261370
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
