"""HD-01: mecanismos independentes de geracao de hipoteses."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from experiments.active_discovery.ad02 import NEW_FAMILIES, sample_new_params
from experiments.symbolic_discovery.sr03 import (
    evaluate_tree,
    symbolic_regression,
    to_string,
    tree_size,
)

SR_FLAGS = {"const_opt_every": 1, "diversity": True, "strong_simplify": True}


def kernel_ridge_predict(x, y, x_test):
    best = None
    for length in (0.1, 0.2, 0.4):
        for lam in (1e-4, 1e-3, 1e-2):
            errs = []
            for fold in range(5):
                mask = np.arange(len(x)) % 5 != fold
                k = np.exp(-0.5 * ((x[mask][:, None] - x[mask][None, :]) / length) ** 2)
                alpha = np.linalg.solve(k + lam * np.eye(mask.sum()), y[mask] - y[mask].mean())
                kt = np.exp(-0.5 * ((x[~mask][:, None] - x[mask][None, :]) / length) ** 2)
                errs.append(np.mean((kt @ alpha + y[mask].mean() - y[~mask]) ** 2))
            score = float(np.mean(errs))
            if best is None or score < best[0]:
                best = (score, length, lam)
    _, length, lam = best
    k = np.exp(-0.5 * ((x[:, None] - x[None, :]) / length) ** 2)
    alpha = np.linalg.solve(k + lam * np.eye(len(x)), y - y.mean())
    kt = np.exp(-0.5 * ((x_test[:, None] - x[None, :]) / length) ** 2)
    train_pred = k @ alpha + y.mean()
    return kt @ alpha + y.mean(), train_pred


INVARIANT_MODELS = {
    "periodico": (lambda x, p: p[0] * np.sin(p[1] * x + p[2]) + p[3] * x + p[4],
                  [0.5, 6.0, 0.0, 0.0, 0.4]),
    "simetrico": (lambda x, p: p[0] * np.exp(-((x - p[1]) / p[2]) ** 2) + p[3] * x + p[4],
                  [0.8, 0.5, 0.3, 0.0, 0.2]),
    "saturante": (lambda x, p: p[0] * np.tanh(p[1] * (x - p[2])) + p[3],
                  [0.6, 3.0, 0.5, 0.4]),
    "escala": (lambda x, p: p[0] * np.sign(x - p[1]) * np.abs(x - p[1]) ** p[2] + p[3],
               [0.8, 0.0, 0.5, 0.3]),
}


def invariant_predict(x, y, x_test):
    # deteccao simples de invariantes observaveis
    order = np.argsort(x)
    _xs, ys = x[order], y[order]
    spectrum = np.abs(np.fft.rfft(ys - ys.mean()))
    periodic = len(spectrum) > 2 and spectrum[1:].max() > 0.35 * spectrum[1:].sum()
    candidates = ["saturante", "escala"]
    if periodic:
        candidates.append("periodico")
    candidates.append("simetrico")
    best = None
    n = len(x)
    for name in candidates:
        func, p0 = INVARIANT_MODELS[name]
        try:
            sol = least_squares(lambda p, f=func: np.clip(f(x, p), -1e6, 1e6) - y,
                                p0, max_nfev=300)
            resid = np.clip(func(x, sol.x), -1e6, 1e6) - y
            bic = n * np.log(max(float(np.mean(resid**2)), 1e-18)) + len(p0) * np.log(n)
            if best is None or bic < best[0]:
                best = (bic, name, func, sol.x)
        except (ValueError, RuntimeError):
            continue
    bic, name, func, params = best
    return (np.clip(func(x_test, params), -1e6, 1e6),
            np.clip(func(x, params), -1e6, 1e6), name, bic)


def run_case(kind, seed):
    rng = np.random.default_rng(seed)
    x = np.linspace(-0.3, 1.3, 40)
    if kind in NEW_FAMILIES:
        params = sample_new_params(rng, kind)
        func = NEW_FAMILIES[kind]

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
    pred_c, train_c, inv_name, _bic_c = invariant_predict(x, y, x_test)
    pred_d = (pred_a + np.clip(pred_b, -5, 5) + pred_c) / 3
    train_d = (train_a + np.clip(train_b, -5, 5) + train_c) / 3
    return {
        "kind": kind, "seed": seed,
        "A_flexivel": score(pred_a, train_a, 5),
        "B_simbolica": {**score(pred_b, train_b, tree_size(tree)),
                        "expression": to_string(tree)},
        "C_invariantes": {**score(pred_c, train_c, 5), "invariant": inv_name},
        "D_hibrido": score(pred_d, train_d, 8),
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hd01.json")
    args = parser.parse_args()
    records = []
    seed = 20261350
    for family in NEW_FAMILIES:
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
