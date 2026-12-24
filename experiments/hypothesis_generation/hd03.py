"""HD-03: geracao estrutural por transformacoes + hibrido seletivo."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from experiments.hypothesis_generation.hd01 import (
    SR_FLAGS,
    invariant_predict,
    kernel_ridge_predict,
)
from experiments.hypothesis_generation.hd02 import FAMILIES, sample_params
from experiments.symbolic_discovery.sr03 import (
    evaluate_tree,
    symbolic_regression,
    to_string,
    tree_size,
)

X_TRANSFORMS = {
    "x": lambda t: t,
    "log": lambda t: np.log(np.abs(t) + 0.05),
    "sqrt": lambda t: np.sqrt(np.abs(t)) * np.sign(t),
    "inv": lambda t: 1.0 / (t + np.sign(t + 1e-9) * 0.2),
    "quad": lambda t: t * np.abs(t),
    "exp": lambda t: np.exp(np.clip(t, -2, 2)),
}
Y_TRANSFORMS = {
    "y": (lambda y: y, lambda z: z),
    "logy": (lambda y: np.log(np.abs(y) + 0.05), lambda z: np.exp(np.clip(z, -5, 5)) - 0.05),
    "sqrty": (lambda y: np.sqrt(np.abs(y)) * np.sign(y), lambda z: z * np.abs(z)),
    "invy": (lambda y: 1.0 / (y + np.sign(y + 1e-9) * 0.2),
             lambda z: 1.0 / (z + np.sign(z + 1e-9) * 0.2)),
}


def structural_predict(x, y, x_test):
    best = None
    for c in (-0.5, 0.0, 0.5, 1.0):
        for xname, xf in X_TRANSFORMS.items():
            xt = xf(x - c)
            xt_test = xf(x_test - c)
            for yname, (yf, yinv) in Y_TRANSFORMS.items():
                yt = yf(y)
                # validacao nas bordas: treina no meio, testa nas pontas
                order = np.argsort(x)
                edge = np.zeros(len(x), dtype=bool)
                edge[order[:6]] = edge[order[-6:]] = True
                design = np.column_stack([np.ones(edge.sum()), xt[edge]])
                coef, *_ = np.linalg.lstsq(
                    np.column_stack([np.ones((~edge).sum()), xt[~edge]]), yt[~edge],
                    rcond=None)
                pred_edge = yinv(design @ coef)
                err = float(np.mean((np.clip(pred_edge, -5, 5) - y[edge]) ** 2))
                if best is None or err < best[0]:
                    best = (err, c, xname, yname, xt, xt_test, yt, yinv)
    _err, c, xname, yname, xt, xt_test, yt, yinv = best
    coef, *_ = np.linalg.lstsq(np.column_stack([np.ones(len(x)), xt]), yt, rcond=None)
    pred = yinv(np.column_stack([np.ones(len(x_test)), xt_test]) @ coef)
    train = yinv(np.column_stack([np.ones(len(x)), xt]) @ coef)
    return (np.clip(pred, -5, 5), np.clip(train, -5, 5), f"{yname}~{xname}(x-{c})")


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
    pred_d, train_d, struct = structural_predict(x, y, x_test)
    # E seletivo: erro nas bordas do treino como proxy de extrapolacao
    order = np.argsort(x)
    edge_idx = np.concatenate([order[:6], order[-6:]])
    candidates = {"A": (pred_a, train_a), "C": (pred_c, train_c), "D": (pred_d, train_d)}
    edge_err = {k: float(np.mean((tr[edge_idx] - y[edge_idx]) ** 2))
                for k, (_p, tr) in candidates.items()}
    chosen = min(edge_err, key=edge_err.get)
    pred_e, train_e = candidates[chosen]
    return {
        "kind": kind, "seed": seed,
        "A_flexivel": score(pred_a, train_a, 5),
        "B_simbolica": {**score(pred_b, train_b, tree_size(tree)),
                        "expression": to_string(tree)},
        "C_invariantes": {**score(pred_c, train_c, 5), "invariant": inv_name},
        "D_estrutural": {**score(pred_d, train_d, 4), "structure": struct},
        "E_seletivo": {**score(pred_e, train_e, 6), "chosen": chosen},
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hd03.json")
    args = parser.parse_args()
    records = []
    seed = 20261390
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
