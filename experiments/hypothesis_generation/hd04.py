"""HD-04: experimentos discriminantes entre mecanismos concorrentes."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from experiments.hypothesis_generation.hd01 import (
    invariant_predict,
    kernel_ridge_predict,
)
from experiments.hypothesis_generation.hd02 import FAMILIES, sample_params
from experiments.hypothesis_generation.hd03 import structural_predict


def mechanisms_predict(x, y, x_eval):
    pred_a, train_a = kernel_ridge_predict(x, y, x_eval)
    pred_c, train_c, _inv, _bic = invariant_predict(x, y, x_eval)
    pred_d, train_d, _struct = structural_predict(x, y, x_eval)
    return {"A": (pred_a, train_a), "C": (pred_c, train_c), "D": (pred_d, train_d)}


def run_case(kind, seed, group, budget=20):
    rng = np.random.default_rng(seed)
    x = list(np.linspace(0, 1, 20))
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
    y = list(truth(np.array(x)) + rng.normal(0, sigma, len(x)))
    if kind == "shuffled":
        y = list(rng.permutation(np.sin(6 * np.array(x)) + np.array(x))
                 + rng.normal(0, sigma, len(x)))
    candidates = np.round(np.arange(-0.3, 1.301, 0.02), 2)
    queried = []
    for batch in range(4):
        if group == "A":
            chosen = [float(rng.choice(candidates)) for _ in range(5)]
        elif group == "B":
            chosen = [float(v) for v in np.linspace(-0.3, 1.3, budget)[batch * 5:(batch + 1) * 5]]
        else:
            preds = mechanisms_predict(np.array(x), np.array(y), candidates)
            stacked = np.array([np.clip(preds[k][0], -5, 5) for k in "ACD"])
            var = np.var(stacked, axis=0)
            chosen = []
            work = var.copy()
            for _ in range(5):
                idx = int(np.argmax(work))
                chosen.append(float(candidates[idx]))
                work[np.abs(candidates - candidates[idx]) < 0.1] = 0.0
        for x_next in chosen:
            queried.append(x_next)
            x.append(x_next)
            y.append(float(truth(np.array([x_next]))[0] + rng.normal(0, sigma)))
    x_arr, y_arr = np.array(x), np.array(y)
    x_test = np.concatenate([np.linspace(-0.5, -0.32, 10), np.linspace(1.32, 1.6, 15)])
    preds = mechanisms_predict(x_arr, y_arr, x_test)
    order = np.argsort(x_arr)
    edge_idx = np.concatenate([order[:6], order[-6:]])
    edge_err = {k: float(np.mean((tr[edge_idx] - y_arr[edge_idx]) ** 2))
                for k, (_p, tr) in preds.items()}
    chosen_mech = min(edge_err, key=edge_err.get)
    pred, train_pred = preds[chosen_mech]
    n = len(x_arr)
    bic_const = n * np.log(max(float(np.var(y_arr)), 1e-18)) + np.log(n)
    mse = float(np.mean((train_pred - y_arr) ** 2))
    bic = n * np.log(max(mse, 1e-18)) + 6 * np.log(n)
    return {
        "kind": kind, "seed": seed, "group": group, "mechanism": chosen_mech,
        "ood_rmse": float(np.sqrt(np.mean((np.clip(pred, -1e6, 1e6) - truth(x_test)) ** 2))),
        "abstain": bool((bic_const - bic) < 10),
        "queried": queried,
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hd04.json")
    args = parser.parse_args()
    records = []
    for group in "ABC":
        seed = 20261410
        for family in FAMILIES:
            for _ in range(2):
                seed += 1
                records.append(run_case(family, seed, group))
        for kind in ("noise", "shuffled", "constant"):
            seed += 1
            records.append(run_case(kind, seed, group))
        args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"grupo {group} concluido ({len(records)})", flush=True)
    print("concluido")


if __name__ == "__main__":
    main()
