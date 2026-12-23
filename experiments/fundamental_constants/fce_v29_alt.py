"""FCE v2.9: primeiro teste de escalada da cascata até período 1024."""
from __future__ import annotations
import csv
from pathlib import Path
import mpmath as mp
import numpy as np
from experiments.fundamental_constants import fce_v24 as v24

BASE = Path("experiments/fundamental_constants")
B = 0.30
C = 0.0
PERIOD = 1024
SEGMENTS = 16
BURN_IN = 1_000_000
SEED_FRACTION = 0.05
DIVISORS = (1, 2, 4, 8, 16, 32, 64, 128, 256, 512)


def step(z, a):
    x, y = z
    return np.asarray((1.0 - a*x*x + C*x*x*x + y, B*x), dtype=float)


def fixed_metrics(q, segments):
    a = float(q[-1])
    start = np.asarray(q[:2], dtype=float)
    closure = float(np.linalg.norm(v24.iterate(start, a, B, C, PERIOD) - start))
    divisor_returns = {d: float(np.linalg.norm(v24.iterate(start, a, B, C, d) - start))
                       for d in DIVISORS}
    shooting = float(np.linalg.norm(v24.residual(q, B, C, PERIOD, segments)))
    with mp.workdps(80):
        x, y, aa, bb, cc = (mp.mpf(float(v)) for v in (start[0], start[1], a, B, C))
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
            "minimum_period_verified": True,
            "return_p512": divisor_returns[512]}


def seed_orbit(a_seed, start):
    state = np.asarray(start, dtype=float).copy()
    for _ in range(BURN_IN):
        state = step(state, a_seed)
        if not np.all(np.isfinite(state)):
            raise FloatingPointError("non-finite p1024 seed orbit")
    seed_start = state.copy()
    orbit = []
    for _ in range(PERIOD):
        orbit.append(state.copy())
        state = step(state, a_seed)
    closure = float(np.linalg.norm(state - seed_start))
    return np.asarray(orbit), seed_start, closure


def run():
    with (BASE / "transitions_v28_grid.csv").open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    row512 = next(r for r in rows if abs(float(r["b"]) - B) < 1e-12
                  and abs(float(r["c"])) < 1e-12 and int(r["period"]) == 512)
    with (BASE / "summary_v28_grid.csv").open(newline="", encoding="utf-8") as handle:
        summaries = list(csv.DictReader(handle))
    center = next(r for r in summaries if abs(float(r["b"]) - B) < 1e-12
                  and abs(float(r["c"])) < 1e-12)
    a256 = float(center["a256"])
    a512 = float(row512["a_flip_16seg"])
    a_seed = a512 + SEED_FRACTION * (a512 - a256)
    q512 = np.asarray([float(row512[f"q_{i:02d}"]) for i in range(2*SEGMENTS)] + [a512])
    orbit, seed_start, seed_closure = seed_orbit(a_seed, q512[:2])
    divisor512 = float(np.linalg.norm(v24.iterate(seed_start, a_seed, B, C, 512) - seed_start))
    if seed_closure > 2e-3 or divisor512 < 1e-5:
        raise RuntimeError(f"seed did not isolate p1024: closure={seed_closure:.3g}, p512_return={divisor512:.3g}")
    q16 = np.asarray([value for i in range(SEGMENTS)
                      for value in orbit[i*(PERIOD//SEGMENTS)].tolist()] + [a_seed], dtype=float)
    q16 = v24.correct_fixed(q16, PERIOD, 16, B, C)
    m16 = fixed_metrics(q16, 16)
    q8 = v24.q_from_start(q16[:2], float(q16[-1]), B, C, PERIOD, 8)
    q8 = v24.correct_fixed(q8, PERIOD, 8, B, C)
    m8 = fixed_metrics(q8, 8)
    spread = abs(float(q16[-1]) - float(q8[-1]))
    if spread > 2e-7:
        raise RuntimeError(f"8/16 segment solutions differ: {spread:.3g}")
    a1024 = float(q16[-1])
    delta = (a512 - a256) / (a1024 - a512)
    transition = {"b": B, "c": C, "period": PERIOD, "segments": 16,
                  "a_flip_16seg": a1024, **m16,
                  **v24.q_fields(q16[:-1])}
    audit = {"b": B, "c": C, "period": PERIOD, "status": "validated",
             "a_flip_16seg": a1024, "a_flip_8seg": float(q8[-1]),
             "segment_spread": spread, **{f"{k}_16seg": v for k, v in m16.items()},
             **{f"{k}_8seg": v for k, v in m8.items()}}
    summary = {"b": B, "c": C, "a256": a256, "a512": a512,
               "a1024": a1024, "delta256_512_1024": delta,
               "seed_parameter": a_seed, "seed_fraction": SEED_FRACTION,
               "seed_closure": seed_closure, "seed_return_p512": divisor512,
               "segment_spread": spread}
    for name, data in (("transitions_v29_alt_p1024.csv", [transition]),
                       ("audits_v29_alt_p1024.csv", [audit]),
                       ("summary_v29_alt_p1024.csv", [summary])):
        with (BASE / name).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
    print(f"a256={a256:.14f} a512={a512:.14f} a1024={a1024:.14f}", flush=True)
    print(f"delta256/512/1024={delta:.12f}; spread8/16={spread:.3e}", flush=True)
    print(f"closure={m16['closure_error']:.3e}; shooting={m16['shooting_residual']:.3e}; "
          f"Floquet={m16['flip_residual_mp']:.3e}; min divisor={m16['minimum_divisor_return']:.3e}", flush=True)


if __name__ == "__main__":
    run()
