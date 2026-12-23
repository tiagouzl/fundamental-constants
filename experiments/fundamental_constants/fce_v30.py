"""FCE v3.0: extensão p1024 em uma malha bidimensional 3x3."""
from __future__ import annotations
import csv
from pathlib import Path
import mpmath as mp
import numpy as np
from experiments.fundamental_constants import fce_v24 as v24

BASE = Path("experiments/fundamental_constants")
B_VALUES = (0.28, 0.30, 0.32)
C_VALUES = (-0.002, 0.0, 0.002)
PERIOD = 1024
SEGMENTS = 16
BURN_IN = 1_000_000
SEED_FRACTION = 0.05
DIVISORS = (1, 2, 4, 8, 16, 32, 64, 128, 256, 512)


def step(z, a, b, c):
    x, y = z
    return np.asarray((1.0 - a*x*x + c*x*x*x + y, b*x), dtype=float)


def fixed_metrics(q, b, c, segments):
    a = float(q[-1])
    start = np.asarray(q[:2], dtype=float)
    closure = float(np.linalg.norm(v24.iterate(start, a, b, c, PERIOD) - start))
    divisor_returns = {d: float(np.linalg.norm(v24.iterate(start, a, b, c, d) - start))
                       for d in DIVISORS}
    shooting = float(np.linalg.norm(v24.residual(q, b, c, PERIOD, segments)))
    with mp.workdps(80):
        x, y, aa, bb, cc = (mp.mpf(float(v)) for v in (start[0], start[1], a, b, c))
        m00, m01, m10, m11 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
        for _ in range(PERIOD):
            derivative = -2*aa*x + 3*cc*x*x
            n00, n01 = derivative*m00 + m10, derivative*m01 + m11
            n10, n11 = bb*m00, bb*m01
            m00, m01, m10, m11 = n00, n01, n10, n11
            x, y = v24.mp_step(x, y, aa, bb, cc)
        flip = float(abs(m00 + m11 + (-bb)**PERIOD + 1))
    if closure > 3e-7 or shooting > 3e-7 or min(divisor_returns.values()) <= 1e-6 or flip > 3e-7:
        raise RuntimeError(f"p1024 validation failed: closure={closure:.3g}, shooting={shooting:.3g}, flip={flip:.3g}, min_divisor={min(divisor_returns.values()):.3g}")
    return {"closure_error": closure, "shooting_residual": shooting,
            "flip_residual_mp": flip, "minimum_divisor_return": min(divisor_returns.values()),
            "minimum_period_verified": True, "return_p512": divisor_returns[512]}


def seed_orbit(a_seed, start, b, c):
    state = np.asarray(start, dtype=float).copy()
    for _ in range(BURN_IN):
        state = step(state, a_seed, b, c)
        if not np.all(np.isfinite(state)):
            raise FloatingPointError(f"non-finite p1024 seed at b={b}, c={c}")
    seed_start = state.copy()
    orbit = []
    for _ in range(PERIOD):
        orbit.append(state.copy())
        state = step(state, a_seed, b, c)
    closure = float(np.linalg.norm(state - seed_start))
    return np.asarray(orbit), seed_start, closure


def solve_cell(row512, a256, b, c):
    a512 = float(row512["a_flip_16seg"])
    a_seed = a512 + SEED_FRACTION * (a512 - a256)
    q512 = np.asarray([float(row512[f"q_{i:02d}"]) for i in range(2*SEGMENTS)] + [a512])
    orbit, seed_start, seed_closure = seed_orbit(a_seed, q512[:2], b, c)
    seed_return = float(np.linalg.norm(v24.iterate(seed_start, a_seed, b, c, 512) - seed_start))
    if seed_closure > 2e-3 or seed_return < 1e-5:
        raise RuntimeError(f"seed did not isolate p1024: closure={seed_closure:.3g}, p512_return={seed_return:.3g}")
    q16 = np.asarray([value for i in range(SEGMENTS)
                      for value in orbit[i*(PERIOD//SEGMENTS)].tolist()] + [a_seed], dtype=float)
    q16 = v24.correct_fixed(q16, PERIOD, 16, b, c)
    m16 = fixed_metrics(q16, b, c, 16)
    q8 = v24.q_from_start(q16[:2], float(q16[-1]), b, c, PERIOD, 8)
    q8 = v24.correct_fixed(q8, PERIOD, 8, b, c)
    m8 = fixed_metrics(q8, b, c, 8)
    spread = abs(float(q16[-1]) - float(q8[-1]))
    if spread > 2e-7:
        raise RuntimeError(f"8/16 segment solutions differ: {spread:.3g}")
    a1024 = float(q16[-1])
    delta = (a512 - a256) / (a1024 - a512)
    audit = {"b": b, "c": c, "period": PERIOD, "status": "validated",
             "a_flip_16seg": a1024, "a_flip_8seg": float(q8[-1]),
             "segment_spread": spread,
             **{f"{k}_16seg": v for k, v in m16.items()},
             **{f"{k}_8seg": v for k, v in m8.items()},
             "seed_parameter": a_seed, "seed_closure": seed_closure,
             "seed_return_p512": seed_return}
    transition = {"b": b, "c": c, "period": PERIOD, "segments": 16,
                  "a_flip_16seg": a1024, **m16, **v24.q_fields(q16[:-1])}
    summary = {"b": b, "c": c, "a256": a256, "a512": a512,
               "a1024": a1024, "delta256_512_1024": delta,
               "seed_parameter": a_seed, "seed_closure": seed_closure,
               "seed_return_p512": seed_return, "segment_spread": spread,
               "all_audits_valid": True}
    return transition, audit, summary


def run():
    with (BASE / "transitions_v28_grid.csv").open(newline="", encoding="utf-8") as handle:
        transitions512 = list(csv.DictReader(handle))
    with (BASE / "summary_v28_grid.csv").open(newline="", encoding="utf-8") as handle:
        summaries512 = list(csv.DictReader(handle))
    transitions, audits, summaries, failures = [], [], [], []
    for b in B_VALUES:
        for c in C_VALUES:
            try:
                row512 = next(r for r in transitions512 if abs(float(r["b"])-b)<1e-12
                              and abs(float(r["c"])-c)<1e-12 and int(r["period"])==512)
                base = next(r for r in summaries512 if abs(float(r["b"])-b)<1e-12
                            and abs(float(r["c"])-c)<1e-12)
                transition, audit, summary = solve_cell(row512, float(base["a256"]), b, c)
                transitions.append(transition); audits.append(audit); summaries.append(summary)
                print(f"b={b:.2f} c={c:+.4f} a1024={summary['a1024']:.14f} "
                      f"delta={summary['delta256_512_1024']:.9f} spread={summary['segment_spread']:.2e}", flush=True)
            except Exception as exc:
                failures.append({"b": b, "c": c, "period": PERIOD,
                                 "failure_type": type(exc).__name__, "failure": str(exc)})
                print(f"FAIL b={b:.2f} c={c:+.4f}: {type(exc).__name__}: {exc}", flush=True)
    for name, data in (("transitions_v30_p1024_grid.csv", transitions),
                       ("audits_v30_p1024_grid.csv", audits),
                       ("summary_v30_p1024_grid.csv", summaries),
                       ("failures_v30_p1024_grid.csv", failures)):
        fields = list(dict.fromkeys(k for item in data for k in item))
        with (BASE / name).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields); writer.writeheader(); writer.writerows(data)
    print(f"grid={len(summaries)}/{len(B_VALUES)*len(C_VALUES)}; audits={len(audits)}; failures={len(failures)}", flush=True)


if __name__ == "__main__":
    run()
