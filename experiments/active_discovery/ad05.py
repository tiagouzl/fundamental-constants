"""AD-05: auditoria pareada AD-03/AD-04 + oraculo."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

NEG = ("noise", "shuffled", "constant")


def paired(records, key_a, key_b, group_field, quality=None):
    def index(value):
        out = {}
        for r in records:
            if r["kind"] in NEG or r[group_field] != value:
                continue
            if quality and r.get("quality") != quality:
                continue
            out[(r.get("quality"), r["kind"], r["seed"])] = r["ood_rmse"]
        return out

    a, b = index(key_a), index(key_b)
    keys = sorted(set(a) & set(b))
    diffs = np.array([a[k] - b[k] for k in keys])
    rng = np.random.default_rng(20261224)
    boots = [np.median(rng.choice(diffs, size=len(diffs), replace=True))
             for _ in range(2000)]
    return {
        "n": len(keys), "median_diff": float(np.median(diffs)),
        "ci68": [float(np.percentile(boots, 16)), float(np.percentile(boots, 84))],
        "win_rate_a": float(np.mean(diffs < 0)),
    }


def main():
    base = Path(__file__).parent
    ad03 = json.loads((base / "results_ad03.json").read_text(encoding="utf-8"))
    ad04 = json.loads((base / "results_ad04.json").read_text(encoding="utf-8"))
    out = {"ad03_div_vs_unif": {}, "ad04": {}}
    for q in ("boa", "parcial", "enviesada", "inadequada"):
        out["ad03_div_vs_unif"][q] = paired(ad03, "divergencia", "uniforme", "strategy", q)
    out["ad03_div_vs_unif"]["todas"] = paired(ad03, "divergencia", "uniforme", "strategy")
    out["ad04"]["C_vs_B"] = paired(ad04, "C", "B", "group")
    out["ad04"]["D_vs_C"] = paired(ad04, "D", "C", "group")
    out["ad04"]["E_vs_C"] = paired(ad04, "E", "C", "group")
    for q in ("boa", "parcial", "enviesada", "inadequada"):
        out["ad04"][f"C_vs_B_{q}"] = paired(ad04, "C", "B", "group", q)
    (base / "results_ad05.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
