"""AD-02b: AD-02 com o y real do oraculo dentro do lote."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from experiments.active_discovery.ad01 import choose, fit_models
from experiments.symbolic_discovery.sr03 import (
    evaluate_tree,
    symbolic_regression,
    to_string,
    tree_size,
)

# Copiado de ad02.py para congelar o protocolo AD-02b.
NEW_FAMILIES = {
    "tanh_sat": lambda x, p: p[0] * np.tanh(p[1] * (x - p[2])) + p[3],
    "raiz_linear": lambda x, p: p[0] * np.sqrt(np.abs(x - p[1])) + p[2] * x + p[3],
    "cubico": lambda x, p: p[0] * x**3 + p[1] * x**2 + p[2] * x + p[3],
    "exp_osc": lambda x, p: p[0] * np.exp(-p[1] * x) * np.sin(p[2] * x + p[3]) + p[4],
    "logistica": lambda x, p: p[0] / (1 + np.exp(-p[1] * (x - p[2]))) + p[3],
    "xlog": lambda x, p: p[0] * (x + p[1]) * np.log(np.abs(x + p[1]) + 0.05) + p[2],
}


def sample_new_params(rng, family):
    if family == "tanh_sat":
        return [rng.uniform(0.4, 0.8), rng.uniform(2, 5), rng.uniform(0.3, 0.7), rng.uniform(0.3, 0.6)]
    if family == "raiz_linear":
        return [rng.uniform(0.5, 1.0), rng.uniform(-0.2, 0.2), rng.uniform(-0.4, 0.4), rng.uniform(0, 0.3)]
    if family == "cubico":
        return [rng.uniform(-1.5, 1.5), rng.uniform(-1, 1), rng.uniform(-0.5, 0.5), rng.uniform(0.2, 0.6)]
    if family == "exp_osc":
        return [rng.uniform(0.5, 1.0), rng.uniform(0.5, 2), rng.uniform(4, 9),
                rng.uniform(0, 3), rng.uniform(0.3, 0.6)]
    if family == "logistica":
        return [rng.uniform(0.6, 1.1), rng.uniform(4, 10), rng.uniform(0.3, 0.7), rng.uniform(0, 0.3)]
    return [rng.uniform(0.5, 1.0), rng.uniform(0.3, 0.8), rng.uniform(0.2, 0.5)]


SR_FLAGS = {"const_opt_every": 1, "diversity": True, "strong_simplify": True}


def acquire_batch(group, x, y, candidates, rng, observe, batch=5):
    chosen, observed = [], []
    var_symbolic = None
    x_work, y_work = list(x), list(y)
    for step in range(batch):
        if group == "A":
            x_next = float(rng.choice(candidates))
        elif group == "B":
            x_next = float(np.linspace(-0.3, 1.3, 20)[len(x) - 20 + step])
        elif group in ("C", "D"):
            fits = fit_models(np.array(x_work), np.array(y_work))
            strategy = "C" if group == "C" else "E"
            x_next = choose(strategy, fits, np.array(x_work), candidates, rng, step, batch)
        else:  # E: hipoteses simbolicas, uma vez por lote
            if step == 0:
                trees = []
                for s in range(4):
                    tree, _score, _stats = symbolic_regression(
                        np.array(x), np.array(y), seed=int(rng.integers(1e9)),
                        pop_size=400, generations=30, **SR_FLAGS)
                    trees.append(tree)
                with np.errstate(all="ignore"):
                    preds = np.array([evaluate_tree(tr, candidates) for tr in trees])
                preds = np.where(np.isfinite(preds), np.clip(preds, -5, 5), 0.0)
                var_symbolic = np.var(preds, axis=0)
            var = var_symbolic.copy()
            for already in chosen:
                var[np.abs(candidates - already) < 0.1] = 0.0
            x_next = float(candidates[np.argmax(var)])
        chosen.append(x_next)
        x_work.append(x_next)
        y_work.append(observe(x_next))
        observed.append(y_work[-1])
    return chosen, observed


def run_case(kind, seed, group):
    rng = np.random.default_rng(seed)
    x = list(np.linspace(0, 1, 20))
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
    y = list(truth(np.array(x)) + rng.normal(0, sigma, len(x)))
    if kind == "shuffled":
        y = list(rng.permutation(np.sin(6 * np.array(x)) + np.array(x)) + rng.normal(0, sigma, len(x)))
    candidates = np.round(np.arange(-0.3, 1.301, 0.02), 2)
    queried = []
    for _batch in range(4):
        def observe(x_next):
            return float(truth(np.array([x_next]))[0] + rng.normal(0, sigma))

        chosen, observed = acquire_batch(group, x, y, candidates, rng, observe)
        queried.extend(chosen)
        x.extend(chosen)
        y.extend(observed)
    tree, _score, stats = symbolic_regression(
        np.array(x), np.array(y), seed=seed, **SR_FLAGS)
    x_test = np.concatenate([np.linspace(-0.5, -0.32, 10), np.linspace(1.32, 1.6, 15)])
    with np.errstate(all="ignore"):
        pred = evaluate_tree(tree, x_test)
        train_pred = evaluate_tree(tree, np.array(x))
    y_test = truth(x_test)
    ood = float(np.sqrt(np.mean((np.clip(pred, -1e6, 1e6) - y_test) ** 2))) \
        if np.all(np.isfinite(pred)) else float("inf")
    n = len(x)
    mse = float(np.mean((train_pred - np.array(y)) ** 2))
    bic_expr = n * np.log(max(mse, 1e-18)) + tree_size(tree) * np.log(n)
    bic_const = n * np.log(max(float(np.var(y)), 1e-18)) + np.log(n)
    return {
        "kind": kind, "seed": seed, "group": group,
        "expression": to_string(tree), "size": tree_size(tree),
        "ood_rmse": ood, "abstain": bool((bic_const - bic_expr) < 10),
        "queried": queried, "pop_stats": stats,
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_ad02b.json")
    args = parser.parse_args()
    records = []
    for group in "ABCDE":
        seed = 20261790
        for family in NEW_FAMILIES:
            for _ in range(2):
                seed += 1
                record = run_case(family, seed, group)
                records.append(record)
                print(f"{group} {family} seed={seed} ood={record['ood_rmse']:.4f} "
                      f"size={record['size']}", flush=True)
                args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
        for kind in ("noise", "shuffled", "constant"):
            seed += 1
            record = run_case(kind, seed, group)
            records.append(record)
            print(f"{group} {kind} seed={seed} abstain={record['abstain']}", flush=True)
            args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
    print("concluido")


if __name__ == "__main__":
    main()
