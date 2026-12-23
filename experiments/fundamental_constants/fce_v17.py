"""FCE v1.7: continuação em uma deformação cúbica do mapa de Hénon."""
from __future__ import annotations

import csv
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v09 import iterate

B = 0.30
PERIODS = (32, 64, 128)
PERTURBATIONS = (-0.001, 0.001)
SEGMENTS = (8, 16)
CONTINUATION_STEPS = 10
DPS = 80
BASE = Path("experiments/fundamental_constants")


def step(state: np.ndarray, a: float, b: float, c: float) -> np.ndarray:
    x, y = state
    return np.asarray((1.0 - a*x*x + c*x*x*x + y, b*x), dtype=float)


def iterate_c(state: np.ndarray, a: float, b: float, c: float, n: int) -> np.ndarray:
    z = np.asarray(state, dtype=float).copy()
    for _ in range(n):
        z = step(z, a, b, c)
        if not np.all(np.isfinite(z)):
            raise FloatingPointError("órbita não finita na deformação cúbica")
    return z


def mp_step(x: mp.mpf, y: mp.mpf, a: mp.mpf, b: mp.mpf, c: mp.mpf):
    return 1-a*x*x+c*x*x*x+y, b*x


def residual(q: np.ndarray, b: float, c: float, period: int, segments: int) -> np.ndarray:
    length = period // segments
    with mp.workdps(DPS):
        a, bb, cc = (mp.mpf(float(v)) for v in (q[-1], b, c))
        states = [(mp.mpf(float(q[2*i])), mp.mpf(float(q[2*i+1]))) for i in range(segments)]
        out: list[float] = []
        total = [[mp.mpf(1), mp.mpf(0)], [mp.mpf(0), mp.mpf(1)]]
        for i, (x0, y0) in enumerate(states):
            x, y = x0, y0
            local = [[mp.mpf(1), mp.mpf(0)], [mp.mpf(0), mp.mpf(1)]]
            for _ in range(length):
                j = -2*a*x + 3*cc*x*x
                local = [[j*local[0][0]+local[1][0], j*local[0][1]+local[1][1]],
                         [bb*local[0][0], bb*local[0][1]]]
                x, y = mp_step(x, y, a, bb, cc)
            nx, ny = states[(i+1) % segments]
            out.extend((float(x-nx), float(y-ny)))
            total = [[local[0][0]*total[0][0]+local[0][1]*total[1][0],
                      local[0][0]*total[0][1]+local[0][1]*total[1][1]],
                     [local[1][0]*total[0][0]+local[1][1]*total[1][0],
                      local[1][0]*total[0][1]+local[1][1]*total[1][1]]]
        out.append(float(total[0][0]+total[1][1]+(-bb)**period+1))
        return np.asarray(out, dtype=float)


def baseline() -> dict[int, dict[str, str]]:
    with (BASE / "transitions_v12.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return {int(r["period"]): r for r in rows
            if abs(float(r["b"])-B) < 1e-12 and int(r["period"]) in PERIODS}


def solve(period: int, c_final: float, segments: int, base: dict) -> dict:
    row = base[period]
    a0, x0, y0 = (float(row[k]) for k in ("a_flip", "x0", "y0"))
    length = period // segments
    states = []
    z = np.asarray((x0, y0), dtype=float)
    for _ in range(segments):
        states.extend(z.tolist())
        z = iterate(z, a0, B, length)
    q = np.asarray(states + [a0], dtype=float)
    # Homotopia explícita: cada correção usa a solução anterior como semente.
    c_values = np.linspace(0.0, c_final, CONTINUATION_STEPS + 1)[1:]
    max_residual = 0.0
    for c in c_values:
        fun = lambda v, c_value=float(c): residual(v, B, c_value, period, segments)
        sol = root(fun, q, method="hybr", options={"xtol": 1e-10, "maxfev": 30000})
        err = float(np.linalg.norm(fun(sol.x)))
        if not np.all(np.isfinite(sol.x)) or err > 2e-7:
            sol = root(fun, q, method="lm", options={"ftol": 1e-14, "xtol": 1e-14,
                                                        "gtol": 1e-14, "maxiter": 50000})
            err = float(np.linalg.norm(fun(sol.x)))
        if not np.all(np.isfinite(sol.x)) or err > 2e-7:
            raise RuntimeError(f"continuação falhou p={period}, c={c:.6g}: {err:.3g}")
        q = sol.x
        max_residual = max(max_residual, err)
    a = float(q[-1]); orbit0 = q[:2]
    closure = float(np.linalg.norm(iterate_c(orbit0, a, B, c_final, period)-orbit0))
    divisors = {d: float(np.linalg.norm(iterate_c(orbit0, a, B, c_final, d)-orbit0))
                for d in (1, 2, 4, 8, 16, 32, 64) if d < period and period % d == 0}
    minimum = all(v > 1e-6 for v in divisors.values())
    with mp.workdps(DPS):
        x, y, aa, bb, cc = (mp.mpf(float(v)) for v in (orbit0[0], orbit0[1], a, B, c_final))
        m00, m01, m10, m11 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
        for _ in range(period):
            j = -2*aa*x + 3*cc*x*x
            n00, n01 = j*m00+m10, j*m01+m11
            n10, n11 = bb*m00, bb*m01
            m00, m01, m10, m11 = n00, n01, n10, n11
            x, y = mp_step(x, y, aa, bb, cc)
        flip = float(m00+m11+(-bb)**period+1)
    if closure > 2e-7 or not minimum or abs(flip) > 2e-7:
        raise RuntimeError(f"validação falhou p={period}, c={c_final}: closure={closure:.3g}, flip={flip:.3g}, min={minimum}")
    return {"b": B, "cubic_perturbation": c_final, "period": period, "segments": segments,
            "a_flip": a, "henon_a_flip": a0, "parameter_shift": a-a0,
            "continuation_steps": CONTINUATION_STEPS,
            "max_multiple_shooting_residual": max_residual,
            "closure_error_direct": closure, "flip_residual_mp": abs(flip),
            "minimum_period_verified": minimum, "solver_success": bool(sol.success),
            "precision_decimal_digits": DPS, "critical_order_at_x0": 2}


def main() -> None:
    base = baseline()
    rows = [solve(p, c, s, base) for c in PERTURBATIONS for p in PERIODS for s in SEGMENTS]
    for c in PERTURBATIONS:
        for p in PERIODS:
            values = [r["a_flip"] for r in rows
                      if r["cubic_perturbation"] == c and r["period"] == p]
            if max(values) - min(values) > 2e-7:
                raise RuntimeError(f"segmentação instável c={c}, p={p}: {values}")
        byp = {p: next(r for r in rows if r["cubic_perturbation"] == c and r["period"] == p and r["segments"] == 8)
               for p in PERIODS}
        ordered = byp[32]["a_flip"] < byp[64]["a_flip"] < byp[128]["a_flip"]
        if not ordered:
            raise RuntimeError(f"sequência não monotônica para c={c}; possível troca de ramo: {byp}")
        delta = (byp[64]["a_flip"]-byp[32]["a_flip"])/(byp[128]["a_flip"]-byp[64]["a_flip"])
        base_delta = (float(base[32]["a_flip"])-float(base[64]["a_flip"]))/(float(base[64]["a_flip"])-float(base[128]["a_flip"]))
        print(f"c={c:+.4f} a32={byp[32]['a_flip']:.12f} a64={byp[64]['a_flip']:.12f} "
              f"a128={byp[128]['a_flip']:.12f} delta={delta:.9f} baseline={base_delta:.9f}", flush=True)
    path = BASE / "transitions_v17_cubic.csv"
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} bifurcações corrigidas por homotopia: {path}")


if __name__ == "__main__": main()
