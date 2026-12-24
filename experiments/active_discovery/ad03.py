"""AD-03: fatorial qualidade das hipoteses x aquisicao."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from experiments.active_discovery.ad01 import MODELS, choose
from experiments.symbolic_discovery.sr01 import FAMILIES, sample_params

CLOSEST = {
    "saturacao_oscilacao": "sin_linear",
    "gaussiana_linear": "gauss_linear",
    "racional": "rational",
    "log_seno": "log_linear",
    "potencia_frac_max": "power_max",
    "exp_dupla": "exp_const",
}


def library_for(quality, kind):
    if quality == "boa":
        return list(MODELS)
    if quality == "parcial":
        drop = CLOSEST.get(kind)
        return [m for m in MODELS if m != drop]
    if quality == "enviesada":
        return ["constant", "sin_linear", "gauss_linear"]
    return ["constant", "linear", "power_max"]


def fit_subset(x, y, names):
    fits = []
    n = len(x)
    for name in names:
        func, p0 = MODELS[name]
        try:
            sol = least_squares(lambda p, f=func: np.clip(f(x, p), -1e6, 1e6) - y,
                                p0, max_nfev=150)
            resid = np.clip(func(x, sol.x), -1e6, 1e6) - y
            mse = float(np.mean(resid**2))
            bic = n * np.log(max(mse, 1e-18)) + len(p0) * np.log(n)
            fits.append({"name": name, "func": func, "params": sol.x, "bic": bic})
        except (ValueError, RuntimeError):
            continue
    bics = np.array([f["bic"] for f in fits])
    weights = np.exp(-0.5 * (bics - bics.min()))
    weights /= weights.sum()
    for fit, w in zip(fits, weights, strict=True):
        fit["weight"] = float(w)
    return fits


def run_case(kind, seed, quality, strategy, budget=15):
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
    candidates = np.round(np.arange(-0.3, 1.301, 0.02), 2)
    strat_map = {"aleatoria": "A", "uniforme": "B", "divergencia": "C", "informacao": "E"}
    for step in range(budget):
        fits = fit_subset(np.array(x), np.array(y), names)
        if strategy == "uniforme":
            x_next = float(np.linspace(-0.3, 1.3, budget)[step])
        else:
            x_next = choose(strat_map[strategy], fits, np.array(x), candidates,
                            rng, step, budget)
        x.append(x_next)
        y.append(float(truth(np.array([x_next]))[0] + rng.normal(0, sigma)))
    fits = fit_subset(np.array(x), np.array(y), names)
    best = min(fits, key=lambda f: f["bic"])
    const_fit = next(f for f in fits if f["name"] == "constant")
    x_test = np.concatenate([np.linspace(-0.5, -0.32, 10), np.linspace(1.32, 1.6, 15)])
    pred = np.clip(best["func"](x_test, best["params"]), -1e6, 1e6)
    return {
        "kind": kind, "seed": seed, "quality": quality, "strategy": strategy,
        "chosen_model": best["name"],
        "abstain": bool((const_fit["bic"] - best["bic"]) < 10),
        "ood_rmse": float(np.sqrt(np.mean((pred - truth(x_test)) ** 2))),
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_ad03.json")
    args = parser.parse_args()
    records = []
    for quality in ("boa", "parcial", "enviesada", "inadequada"):
        for strategy in ("aleatoria", "uniforme", "divergencia", "informacao"):
            seed = 20261310
            for family in FAMILIES:
                for _ in range(2):
                    seed += 1
                    record = run_case(family, seed, quality, strategy)
                    records.append(record)
            for kind in ("noise", "shuffled", "constant"):
                seed += 1
                records.append(run_case(kind, seed, quality, strategy))
            args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False),
                                encoding="utf-8")
            print(f"{quality} {strategy} concluido ({len(records)})", flush=True)
    print("concluido")


if __name__ == "__main__":
    main()
