"""HG-08b: HG-08 corrigido - centro inferido, duas transformacoes."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from experiments.hypothesis_generation.hd01 import kernel_ridge_predict
from experiments.hypothesis_generation.hg01 import BINARY, UNARY
from experiments.hypothesis_generation.hg02 import beam
from experiments.hypothesis_generation.hg03 import infer_center
from experiments.hypothesis_generation.hg08 import NEW_FAMILIES, sample_new


def random_search(feats, y, feats_test, rng, budget=4000):
    from experiments.hypothesis_generation.hg01 import affine_fit

    best = None
    unary = list(UNARY.values())
    binary = list(BINARY.values())
    for _ in range(budget):
        idx = int(rng.integers(len(feats)))
        vals, vals_test = feats[idx].copy(), feats_test[idx].copy()
        size = 1
        for _step in range(rng.integers(1, 5)):
            if rng.random() < 0.6:
                func = unary[rng.integers(len(unary))]
                with np.errstate(all="ignore"):
                    vals, vals_test = func(vals), func(vals_test)
            else:
                func = binary[rng.integers(len(binary))]
                j = int(rng.integers(len(feats)))
                with np.errstate(all="ignore"):
                    vals, vals_test = func(vals, feats[j]), func(vals_test, feats_test[j])
            size += 1
            if not np.all(np.isfinite(vals)) or np.max(np.abs(vals)) > 1e4:
                break
        if not np.all(np.isfinite(vals)) or np.std(vals) < 1e-9:
            continue
        mse, coef = affine_fit(vals, y)
        score = mse * (1 + 0.02 * size)
        if best is None or score < best[0]:
            best = (score, vals, vals_test, coef, size)
    _s, vals, vals_test, coef, size = best
    return (np.clip(coef[0] + coef[1] * vals_test, -5, 5),
            np.clip(coef[0] + coef[1] * vals, -5, 5), size)


def run_case(kind, seed, null=False):
    rng = np.random.default_rng(seed)
    x = np.linspace(-0.3, 1.3, 40)
    if null:
        y = rng.normal(0.5, 0.05, len(x)) if seed % 2 else rng.permutation(np.sin(6 * x))
        truth = lambda t: np.full_like(t, 0.5)
    else:
        params = sample_new(rng, kind)
        func = NEW_FAMILIES[kind]
        truth = lambda t, func=func, params=params: func(t, params)
        y = truth(x) + rng.normal(0, 0.01, len(x))
    x_test = np.concatenate([np.linspace(-0.5, -0.32, 10), np.linspace(1.32, 1.6, 15)])
    y_test = truth(x_test)
    n = len(x)
    bic_const = n * np.log(max(float(np.var(y)), 1e-18)) + np.log(n)
    center, _score = infer_center(x, y)
    feats = [x - center, (x - center) ** 2, np.ones_like(x)]
    feats_test = [x_test - center, (x_test - center) ** 2, np.ones_like(x_test)]

    def score(pred, train_pred, k_params):
        mse = float(np.mean((train_pred - y) ** 2))
        bic = n * np.log(max(mse, 1e-18)) + k_params * np.log(n)
        return {"ood_rmse": float(np.sqrt(np.mean((np.clip(pred, -1e6, 1e6) - y_test) ** 2))),
                "abstain": bool((bic_const - bic) < 10)}

    seeds = [("u", feats[0].copy(), feats_test[0].copy(), 1),
             ("u2", feats[1].copy(), feats_test[1].copy(), 1),
             ("1", feats[2].copy(), feats_test[2].copy(), 1)]
    pred_a, train_a, _e, size_a = beam(x, y, x_test, seeds, list(UNARY), list(BINARY))
    pred_b, train_b, size_b = random_search(feats, y, feats_test, rng)
    pred_c, train_c = kernel_ridge_predict(x, y, x_test)
    return {"kind": kind, "seed": seed, "null": null, "center_inferred": center,
            "A_condicionada": score(pred_a, train_a, size_a + 2),
            "B_aleatoria": score(pred_b, train_b, size_b + 2),
            "C_kernel": score(pred_c, train_c, 5)}


def analyze(records):
    pos = [r for r in records if not r["null"]]
    nul = [r for r in records if r["null"]]
    out = {}
    for group in ("A_condicionada", "B_aleatoria", "C_kernel"):
        ood = sorted(r[group]["ood_rmse"] for r in pos)
        out[group] = {
            "ood_median": ood[len(ood) // 2],
            "recovery": sum(v < 0.02 for v in ood),
            "null_false_positives": sum(not r[group]["abstain"] for r in nul),
        }
    gain_pp = 100 * (out["A_condicionada"]["recovery"] - out["B_aleatoria"]["recovery"]) / len(pos)
    out["decision_continue"] = bool(
        gain_pp >= 10
        and out["A_condicionada"]["ood_median"] <= out["C_kernel"]["ood_median"]
        and out["A_condicionada"]["null_false_positives"] <= 3
    )
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_hg08b.json")
    args = parser.parse_args()
    records = []
    seed = 20261700
    for family in NEW_FAMILIES:
        for _ in range(4):
            seed += 1
            records.append(run_case(family, seed))
            print(family, seed, flush=True)
            args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
    for _ in range(30):
        seed += 1
        records.append(run_case("null", seed, null=True))
        print("null", seed, flush=True)
        args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(analyze(records), indent=2))


if __name__ == "__main__":
    main()
