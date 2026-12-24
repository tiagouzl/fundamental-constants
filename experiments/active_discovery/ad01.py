"""AD-01: estrategias de aquisicao ativa. Protocolo em PROTOCOL_AD01.md."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from experiments.symbolic_discovery.sr01 import FAMILIES, sample_params

MODELS = {
    "constant": (lambda x, p: np.full_like(x, p[0]), [0.5]),
    "linear": (lambda x, p: p[0] * x + p[1], [0.0, 0.5]),
    "power_max": (lambda x, p: p[0] - p[1] * np.abs(x - p[2]) ** p[3], [1.0, 0.8, 0.5, 2.5]),
    "exp_const": (lambda x, p: p[0] * np.exp(-p[1] * x) + p[2], [0.7, 2.0, 0.3]),
    "gauss_linear": (
        lambda x, p: p[0] * np.exp(-((x - p[1]) ** 2) / (2 * p[2] ** 2)) + p[3] * x + p[4],
        [0.7, 0.5, 0.15, 0.0, 0.2],
    ),
    "rational": (lambda x, p: p[0] / (1 + p[1] * x**2) + p[2] * x + p[3], [0.9, 4.0, 0.0, 0.1]),
    "log_linear": (lambda x, p: p[0] * np.log(1 + p[1] * np.abs(x)) + p[2] * x + p[3], [0.6, 3.0, 0.0, 0.2]),
    "sin_linear": (lambda x, p: p[0] * np.sin(p[1] * x + p[2]) + p[3] * x + p[4], [0.3, 5.0, 0.0, 0.3, 0.4]),
}


def fit_models(x, y):
    fits = []
    n = len(x)
    for name, (func, p0) in MODELS.items():
        try:
            sol = least_squares(lambda p, f=func: np.clip(f(x, p), -1e6, 1e6) - y, p0, max_nfev=300)
            resid = np.clip(func(x, sol.x), -1e6, 1e6) - y
            mse = float(np.mean(resid**2))
            bic = n * np.log(max(mse, 1e-18)) + len(p0) * np.log(n)
            fits.append({"name": name, "func": func, "params": sol.x, "bic": bic, "mse": mse})
        except (ValueError, RuntimeError):
            continue
    bics = np.array([f["bic"] for f in fits])
    weights = np.exp(-0.5 * (bics - bics.min()))
    weights /= weights.sum()
    for fit, w in zip(fits, weights, strict=True):
        fit["weight"] = float(w)
    return fits


def predict_all(fits, x):
    return np.array([np.clip(f["func"](x, f["params"]), -1e6, 1e6) for f in fits])


def choose(strategy, fits, x_obs, candidates, rng, step, budget):
    if strategy == "A":
        return float(rng.choice(candidates))
    if strategy == "B":
        grid = np.linspace(-0.3, 1.3, budget)
        return float(grid[step])
    preds = predict_all(fits, candidates)
    weights = np.array([f["weight"] for f in fits])[:, None]
    mean = np.sum(weights * preds, axis=0)
    var = np.sum(weights * (preds - mean) ** 2, axis=0)
    if strategy == "C":
        return float(candidates[np.argmax(var)])
    if strategy == "D":
        dist = np.min(np.abs(candidates[:, None] - x_obs[None, :]), axis=1)
        return float(candidates[np.argmax(var + 0.1 * dist)])
    # E: ganho esperado de informacao sobre identidade do modelo
    sigma = 0.01
    best_x, best_gain = None, -np.inf
    w = np.array([f["weight"] for f in fits])
    entropy0 = -np.sum(w * np.log(w + 1e-12))
    for j in range(len(candidates)):
        mu = preds[:, j]
        # simular y de cada modelo (aprox. por quadratura em mu_k)
        expected_entropy = 0.0
        for k in range(len(fits)):
            y_sim = mu[k]
            loglik = -0.5 * ((y_sim - mu) / sigma) ** 2
            post = w * np.exp(loglik - loglik.max())
            post /= post.sum()
            expected_entropy += w[k] * (-np.sum(post * np.log(post + 1e-12)))
        gain = entropy0 - expected_entropy
        if gain > best_gain:
            best_gain, best_x = gain, float(candidates[j])
    return best_x


def run_case(kind, seed, strategy, budget=20):
    rng = np.random.default_rng(seed)
    x = list(np.linspace(0, 1, 20))
    if kind in FAMILIES:
        params = sample_params(rng, kind)
        func = FAMILIES[kind]
        truth = lambda t: func(t, params)
    elif kind == "noise":
        truth = lambda t: np.full_like(t, 0.5)
    elif kind == "constant":
        truth = lambda t: np.full_like(t, 0.7)
    else:
        base = np.sin(6 * np.linspace(0, 1, 60)) + np.linspace(0, 1, 60)
        truth = lambda t: np.full_like(t, float(np.mean(base)))
    sigma = 0.05 if kind == "noise" else 0.01
    y = list(truth(np.array(x)) + rng.normal(0, sigma, len(x)))
    if kind == "shuffled":
        y = list(rng.permutation(np.sin(6 * np.array(x)) + np.array(x)) + rng.normal(0, sigma, len(x)))
    candidates = np.round(np.arange(-0.3, 1.301, 0.02), 2)
    queried = []
    for step in range(budget):
        fits = fit_models(np.array(x), np.array(y))
        x_next = choose(strategy, fits, np.array(x), candidates, rng, step, budget)
        queried.append(x_next)
        x.append(x_next)
        y.append(float(truth(np.array([x_next]))[0] + rng.normal(0, sigma)))
    fits = fit_models(np.array(x), np.array(y))
    best = min(fits, key=lambda f: f["bic"])
    const_fit = next(f for f in fits if f["name"] == "constant")
    abstain = (const_fit["bic"] - best["bic"]) < 10
    x_test = np.concatenate([np.linspace(-0.5, -0.32, 10), np.linspace(1.32, 1.6, 15)])
    pred = np.clip(best["func"](x_test, best["params"]), -1e6, 1e6)
    # media ponderada tambem
    preds = predict_all(fits, x_test)
    weights = np.array([f["weight"] for f in fits])[:, None]
    pred_w = np.sum(weights * preds, axis=0)
    y_test = truth(x_test)
    return {
        "kind": kind, "seed": seed, "strategy": strategy,
        "chosen_model": best["name"], "abstain": bool(abstain),
        "ood_rmse": float(np.sqrt(np.mean((pred - y_test) ** 2))),
        "ood_rmse_weighted": float(np.sqrt(np.mean((pred_w - y_test) ** 2))),
        "queried": queried,
        "weights": {f["name"]: round(f["weight"], 4) for f in fits},
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_ad01.json")
    args = parser.parse_args()
    records = []
    for strategy in "ABCDE":
        seed = 20261260
        for family in FAMILIES:
            for _ in range(3):
                seed += 1
                record = run_case(family, seed, strategy)
                records.append(record)
                print(f"{strategy} {family} seed={seed} ood={record['ood_rmse']:.4f} "
                      f"model={record['chosen_model']}", flush=True)
                args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
        for kind in ("noise", "shuffled", "constant"):
            for _ in range(2):
                seed += 1
                record = run_case(kind, seed, strategy)
                records.append(record)
                print(f"{strategy} {kind} seed={seed} abstain={record['abstain']}", flush=True)
                args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
    print("concluido")


if __name__ == "__main__":
    main()
