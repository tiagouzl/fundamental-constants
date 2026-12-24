"""HG-01: composicao algebrica em feixe + oraculo."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from experiments.hypothesis_generation.hd01 import kernel_ridge_predict
from experiments.hypothesis_generation.hd02 import FAMILIES, sample_params

UNARY = {
    "sin": np.sin, "cos": np.cos, "exp": lambda t: np.exp(np.clip(t, -3, 3)),
    "log": lambda t: np.log(np.abs(t) + 0.05),
    "sqrt": lambda t: np.sqrt(np.abs(t)) * np.sign(t),
    "inv": lambda t: 1.0 / (t + np.sign(t + 1e-9) * 0.2),
    "sq": lambda t: t * np.abs(t),
    "tanh": np.tanh,
}
BINARY = {
    "+": lambda a, b: a + b, "-": lambda a, b: a - b,
    "*": lambda a, b: a * b,
    "/": lambda a, b: a / (b + np.sign(b + 1e-9) * 0.2),
}


def affine_fit(values, y):
    design = np.column_stack([np.ones(len(y)), values])
    coef, *_ = np.linalg.lstsq(design, y, rcond=None)
    resid = design @ coef - y
    return float(np.mean(resid**2)), coef


def beam_compose(x, y, x_test, beam=60, max_size=7):
    # estado: (expr_str, valores_treino, valores_teste, tamanho)
    states = [("x", x.copy(), x_test.copy(), 1),
              ("1", np.ones_like(x), np.ones_like(x_test), 1)]
    best = None
    seen = set()
    for _round in range(4):
        candidates = list(states)
        for expr, vals, vals_test, size in states:
            if size + 1 > max_size:
                continue
            for name, func in UNARY.items():
                with np.errstate(all="ignore"):
                    new_vals = func(vals)
                    new_test = func(vals_test)
                if np.all(np.isfinite(new_vals)):
                    candidates.append((f"{name}({expr})", new_vals, new_test, size + 1))
        base = states[:20]
        for i, (e1, v1, t1, s1) in enumerate(base):
            for e2, v2, t2, s2 in base[i:]:
                if s1 + s2 + 1 > max_size:
                    continue
                for name, func in BINARY.items():
                    with np.errstate(all="ignore"):
                        new_vals = func(v1, v2)
                        new_test = func(t1, t2)
                    if np.all(np.isfinite(new_vals)) and np.max(np.abs(new_vals)) < 1e4:
                        candidates.append((f"({e1}{name}{e2})", new_vals, new_test,
                                           s1 + s2 + 1))
        scored = []
        for expr, vals, vals_test, size in candidates:
            if np.std(vals) < 1e-9:
                continue
            key = tuple(np.round(vals / (np.std(vals) + 1e-9), 2))
            if key in seen:
                continue
            seen.add(key)
            mse, coef = affine_fit(vals, y)
            score = mse * (1 + 0.02 * size)
            scored.append((score, expr, vals, vals_test, size, coef))
        scored.sort(key=lambda item: item[0])
        if best is None or scored[0][0] < best[0]:
            best = scored[0]
        states = [(expr, vals, vals_test, size)
                  for _s, expr, vals, vals_test, size, _c in scored[:beam]]
    _score, expr, vals, vals_test, size, coef = best
    pred = coef[0] + coef[1] * vals_test
    train = coef[0] + coef[1] * vals
    return np.clip(pred, -5, 5), np.clip(train, -5, 5), expr, size


def oracle_predict(kind, x, y, x_test, rng):
    if kind not in FAMILIES:
        return np.full_like(x_test, y.mean()), np.full_like(x, y.mean())
    func = FAMILIES[kind]
    p0 = sample_params(np.random.default_rng(0), kind)
    sol = least_squares(lambda p: np.clip(func(x, p), -1e6, 1e6) - y, p0, max_nfev=500)
    return np.clip(func(x_test, sol.x), -1e6, 1e6), np.clip(func(x, sol.x), -1e6, 1e6)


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

    pred_a, train_a, expr, size = beam_compose(x, y, x_test)
    pred_b, train_b = kernel_ridge_predict(x, y, x_test)
    pred_c, train_c = oracle_predict(kind, x, y, x_test, rng)
    return {
        "kind": kind, "seed": seed,
        "A_composicao": {**score(pred_a, train_a, size + 2), "expression": expr},
        "B_kernel": score(pred_b, train_b, 5),
        "C_oraculo": score(pred_c, train_c, 5),
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hg01.json")
    args = parser.parse_args()
    records = []
    seed = 20261430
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
