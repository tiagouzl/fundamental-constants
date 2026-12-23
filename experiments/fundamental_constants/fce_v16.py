"""FCE v1.6: resgate do ramo p=256 em b=0.35 com semente de fase guiada."""
from __future__ import annotations

import csv
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v09 import iterate, periodic_orbit
from experiments.fundamental_constants.fce_v15 import residual

B = 0.35
PERIOD = 256
SEGMENTS = (8, 16)
BURN = 500_000
SEED_FRACTION = 0.215
BASE = Path("experiments/fundamental_constants")


def refs() -> dict[int, dict[str, str]]:
    with (BASE / "transitions_v12.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return {int(r["period"]): r for r in rows if abs(float(r["b"]) - B) < 1e-12}


def solve(segments: int) -> dict:
    data = refs()
    r64, r128 = data[64], data[128]
    a64, a128 = float(r64["a_flip"]), float(r128["a_flip"])
    # A semente é colocada dentro da estreita janela p=256; a fase inicial
    # vem da órbita p=128 corrigida, pois a bacia p=256 é pequena em b=0.35.
    seed = a128 + SEED_FRACTION * (a128 - a64)
    initial = (float(r128["x0"]), float(r128["y0"]))
    cycle = periodic_orbit(seed, B, PERIOD, burn=BURN, initial=initial)
    z0 = cycle[0]
    seed_e256 = float(np.linalg.norm(iterate(z0, seed, B, PERIOD) - z0))
    seed_e128 = float(np.linalg.norm(iterate(z0, seed, B, 128) - z0))
    if seed_e256 > 2e-3 or seed_e128 < 1e-5:
        raise RuntimeError(f"semente não entrou no ciclo p256: e256={seed_e256:.3g}, e128={seed_e128:.3g}")
    length = PERIOD // segments
    states = [cycle[i * length] for i in range(segments)]
    guess = np.asarray([v for s in states for v in s] + [seed], dtype=float)
    fun = lambda q: residual(q, B, segments)
    sol = root(fun, guess, method="hybr", options={"xtol": 1e-10, "maxfev": 60000})
    err = float(np.linalg.norm(fun(sol.x)))
    if not np.all(np.isfinite(sol.x)) or err > 2e-8:
        sol = root(fun, guess, method="lm", options={"ftol": 1e-14, "xtol": 1e-14,
                                                        "gtol": 1e-14, "maxiter": 100000})
        err = float(np.linalg.norm(fun(sol.x)))
    if not np.all(np.isfinite(sol.x)) or err > 2e-8:
        raise RuntimeError(f"multiple shooting falhou em {segments} segmentos: {err:.3g}")
    start, a = sol.x[:2], float(sol.x[-1])
    closure = float(np.linalg.norm(iterate(start, a, B, PERIOD) - start))
    divisors = {d: float(np.linalg.norm(iterate(start, a, B, d) - start))
                for d in (1, 2, 4, 8, 16, 32, 64, 128)}
    minimum = all(v > 1e-6 for v in divisors.values())
    with mp.workdps(80):
        x, y, aa, bb = (mp.mpf(float(v)) for v in (start[0], start[1], a, B))
        m00, m01, m10, m11 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
        for _ in range(PERIOD):
            j = -2 * aa * x
            n00, n01 = j*m00 + m10, j*m01 + m11
            n10, n11 = bb*m00, bb*m01
            m00, m01, m10, m11 = n00, n01, n10, n11
            x, y = 1 - aa*x*x + y, bb*x
        flip = float(m00 + m11 + (-bb)**PERIOD + 1)
    if closure > 2e-7 or not minimum or abs(flip) > 2e-8:
        raise RuntimeError(f"validação falhou: closure={closure:.3g}, flip={flip:.3g}, min={minimum}")
    delta = (a128 - a64) / (a - a128)
    return {"b": B, "period": PERIOD, "segments": segments, "segment_length": length,
            "a_flip": a, "a64": a64, "a128": a128, "delta_64_128_256": delta,
            "seed_parameter": seed, "seed_fraction_of_p64_p128_gap": SEED_FRACTION,
            "seed_initial_x": initial[0], "seed_initial_y": initial[1],
            "seed_burn_in": BURN, "seed_error_p256": seed_e256, "seed_error_p128": seed_e128,
            "multiple_shooting_residual": err, "closure_error_direct": closure,
            "flip_residual_mp": abs(flip), "minimum_period_verified": minimum,
            "solver_success": bool(sol.success), "precision_decimal_digits": 80}


def main() -> None:
    rows = [solve(s) for s in SEGMENTS]
    spread = max(r["a_flip"] for r in rows) - min(r["a_flip"] for r in rows)
    if spread > 2e-7:
        raise RuntimeError(f"instabilidade entre segmentações: {spread:.3g}")
    path = BASE / "transition_v16_p256_b035.csv"
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(f"b=0.35 p=256 s={r['segments']} a={r['a_flip']:.14f} "
              f"delta={r['delta_64_128_256']:.9f} residual={r['multiple_shooting_residual']:.2e}", flush=True)
    print(f"amplitude={spread:.3e}; resultados em {path}")


if __name__ == "__main__":
    main()
