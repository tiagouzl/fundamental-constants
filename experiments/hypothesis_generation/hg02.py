"""HG-02: quatro priors estruturais sobre busca em feixe."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from experiments.hypothesis_generation.hd02 import FAMILIES, sample_params
from experiments.hypothesis_generation.hg01 import (
    BINARY,
    UNARY,
    affine_fit,
    oracle_predict,
)

LEARNED_WEIGHTS = {"sin": 2.0, "cos": 1.5, "exp": 1.5, "log": 1.5, "sqrt": 1.0,
                   "inv": 1.0, "sq": 1.0, "tanh": 0.5,
                   "+": 2.0, "-": 1.0, "*": 2.0, "/": 1.0}


def beam(x, y, x_test, seeds, unary, binary, weights=None, filter_fn=None,
         beam_size=60, max_size=7):
    states = list(seeds)
    best = None
    seen = set()
    for _round in range(4):
        candidates = list(states)
        for expr, vals, vals_test, size in states:
            if size + 1 > max_size:
                continue
            for name in unary:
                func = UNARY[name]
                with np.errstate(all="ignore"):
                    new_vals, new_test = func(vals), func(vals_test)
                if np.all(np.isfinite(new_vals)):
                    candidates.append((f"{name}({expr})", new_vals, new_test, size + 1))
        base = states[:20]
        for i, (e1, v1, t1, s1) in enumerate(base):
            for e2, v2, t2, s2 in base[i:]:
                if s1 + s2 + 1 > max_size:
                    continue
                for name in binary:
                    func = BINARY[name]
                    with np.errstate(all="ignore"):
                        new_vals, new_test = func(v1, v2), func(t1, t2)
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
            if filter_fn is not None and not filter_fn(vals, vals_test):
                continue
            mse, coef = affine_fit(vals, y)
            penalty = 1 + 0.02 * size
            if weights:
                for op, w in weights.items():
                    if op in expr:
                        penalty /= (0.7 + 0.15 * w)
            scored.append((mse * penalty, expr, vals, vals_test, size, coef))
        if not scored:
            break
        scored.sort(key=lambda item: item[0])
        if best is None or scored[0][0] < best[0]:
            best = scored[0]
        states = [(expr, vals, vals_test, size)
                  for _s, expr, vals, vals_test, size, _c in scored[:beam_size]]
    _score, expr, vals, vals_test, size, coef = best
    return (np.clip(coef[0] + coef[1] * vals_test, -5, 5),
            np.clip(coef[0] + coef[1] * vals, -5, 5), expr, size)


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

    all_unary, all_binary = list(UNARY), list(BINARY)
    seeds_sym = [("x", x.copy(), x_test.copy(), 1), ("1", np.ones_like(x), np.ones_like(x_test), 1)]
    for c in (0.0, 0.5, 1.0):
        seeds_sym.append((f"(x-{c})^2", (x - c) ** 2, (x_test - c) ** 2, 3))
        seeds_sym.append((f"|x-{c}|", np.abs(x - c), np.abs(x_test - c), 2))
    pred_a, train_a, expr_a, size_a = beam(x, y, x_test, seeds_sym, all_unary, all_binary)

    seeds_dim = [("(x/1.3)", x / 1.3, x_test / 1.3, 2),
                 ("1", np.ones_like(x), np.ones_like(x_test), 1)]
    pred_b, train_b, expr_b, size_b = beam(
        x, y, x_test, seeds_dim, ["log", "exp", "inv", "sqrt", "tanh"], ["*", "/"])

    # invariantes observados: saturacao nas bordas?
    edge_slope = abs(y[-3:].mean() - y[-6:-3].mean()) + abs(y[:3].mean() - y[3:6].mean())
    saturating = edge_slope < 0.05

    def invariant_filter(vals, vals_test):
        if not saturating:
            return True
        return bool(np.max(np.abs(vals_test)) < 3 * np.max(np.abs(vals)) + 1)

    seeds_plain = [("x", x.copy(), x_test.copy(), 1),
                   ("1", np.ones_like(x), np.ones_like(x_test), 1)]
    pred_c, train_c, expr_c, size_c = beam(
        x, y, x_test, seeds_plain, all_unary, all_binary, filter_fn=invariant_filter)
    pred_d, train_d, expr_d, size_d = beam(
        x, y, x_test, seeds_plain, all_unary, all_binary, weights=LEARNED_WEIGHTS)
    pred_o, train_o = oracle_predict(kind, x, y, x_test, rng)
    return {
        "kind": kind, "seed": seed,
        "A_simetria": {**score(pred_a, train_a, size_a + 2), "expression": expr_a},
        "B_dimensional": {**score(pred_b, train_b, size_b + 2), "expression": expr_b},
        "C_invariantes": {**score(pred_c, train_c, size_c + 2), "expression": expr_c},
        "D_gramatica": {**score(pred_d, train_d, size_d + 2), "expression": expr_d},
        "oraculo": score(pred_o, train_o, 5),
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hg02.json")
    args = parser.parse_args()
    records = []
    seed = 20261450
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
