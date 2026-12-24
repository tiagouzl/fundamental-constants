"""AD-04: selecao adaptativa uniforme vs divergencia por indicadores."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from experiments.active_discovery.ad01 import choose
from experiments.active_discovery.ad03 import fit_subset, library_for
from experiments.symbolic_discovery.sr01 import FAMILIES, sample_params


def run_case(kind, seed, quality, group, budget=15):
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
    names = library_for(quality, kind)
    # indicadores observaveis
    fits0 = fit_subset(np.array(x), np.array(y), names)
    best0 = min(fits0, key=lambda f: f["bic"])
    pred0 = np.clip(best0["func"](np.array(x), best0["params"]), -1e6, 1e6)
    rmse0 = float(np.sqrt(np.mean((pred0 - np.array(y)) ** 2)))
    if group == "A":
        strategy = "aleatoria"
    elif group == "B":
        strategy = "uniforme"
    elif group == "C":
        strategy = "divergencia"
    elif group == "E":
        strategy = "uniforme" if quality == "boa" else "divergencia"
    else:  # D adaptativa
        strategy = "uniforme" if (rmse0 < 0.02 and best0["weight"] > 0.9) else "divergencia"
    candidates = np.round(np.arange(-0.3, 1.301, 0.02), 2)
    for step in range(budget):
        if strategy == "uniforme":
            x_next = float(np.linspace(-0.3, 1.3, budget)[step])
        else:
            fits = fit_subset(np.array(x), np.array(y), names)
            code = "A" if strategy == "aleatoria" else "C"
            x_next = choose(code, fits, np.array(x), candidates, rng, step, budget)
        x.append(x_next)
        y.append(float(truth(np.array([x_next]))[0] + rng.normal(0, sigma)))
    fits = fit_subset(np.array(x), np.array(y), names)
    best = min(fits, key=lambda f: f["bic"])
    const_fit = next(f for f in fits if f["name"] == "constant")
    x_test = np.concatenate([np.linspace(-0.5, -0.32, 10), np.linspace(1.32, 1.6, 15)])
    pred = np.clip(best["func"](x_test, best["params"]), -1e6, 1e6)
    return {
        "kind": kind, "seed": seed, "quality": quality, "group": group,
        "strategy_chosen": strategy, "rmse0": rmse0, "weight0": best0["weight"],
        "chosen_model": best["name"],
        "abstain": bool((const_fit["bic"] - best["bic"]) < 10),
        "ood_rmse": float(np.sqrt(np.mean((pred - truth(x_test)) ** 2))),
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_ad04.json")
    args = parser.parse_args()
    records = []
    for quality in ("boa", "parcial", "enviesada", "inadequada"):
        for group in "ABCDE":
            seed = 20261330
            for family in FAMILIES:
                for _ in range(2):
                    seed += 1
                    records.append(run_case(family, seed, quality, group))
            for kind in ("noise", "shuffled", "constant"):
                seed += 1
                records.append(run_case(kind, seed, quality, group))
            args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False),
                                encoding="utf-8")
            print(f"{quality} {group} concluido ({len(records)})", flush=True)
    print("concluido")


if __name__ == "__main__":
    main()
