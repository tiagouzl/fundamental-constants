"""FCE v2.7: auditoria 3x3 em parâmetros independentes (b,c).

Cada célula é corrigida em parâmetros fixos, com inicialização pela solução
PAL v2.4 mais próxima. Auditorias independentes em 8 e 16 segmentos.
"""
from __future__ import annotations
import csv
from pathlib import Path
import numpy as np
import mpmath as mp
from experiments.fundamental_constants import fce_v24 as v24

BASE = Path("experiments/fundamental_constants")
B_VALUES = (0.28, 0.30, 0.32)
C_VALUES = (-0.002, 0.0, 0.002)
PERIODS = (128, 256, 512)
SEGMENTS = 16


def nearest_seed(rows, period, b, c):
    candidates = [r for r in rows if int(r["period"]) == period]
    if not candidates:
        raise RuntimeError(f"sem sementes PAL para p{period}")
    return min(candidates, key=lambda r:
        ((float(r["b"]) - b) / 0.02) ** 2
        + ((float(r["c"]) - c) / 0.002) ** 2)


def fixed_metrics(q, b, c, period, segments):
    a = float(q[-1])
    start = np.asarray(q[:2], dtype=float)
    closure = float(np.linalg.norm(v24.iterate(start, a, b, c, period) - start))
    divisors = {d: float(np.linalg.norm(v24.iterate(start, a, b, c, d) - start))
                for d in v24.DIVISORS[period]}
    shooting = float(np.linalg.norm(v24.residual(q, b, c, period, segments)))
    with mp.workdps(v24.DPS):
        x, y, aa, bb, cc = (mp.mpf(float(value)) for value in
                            (start[0], start[1], a, b, c))
        m00, m01, m10, m11 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
        for _ in range(period):
            derivative = -2 * aa * x + 3 * cc * x * x
            n00, n01 = derivative * m00 + m10, derivative * m01 + m11
            n10, n11 = bb * m00, bb * m01
            m00, m01, m10, m11 = n00, n01, n10, n11
            x, y = v24.mp_step(x, y, aa, bb, cc)
        flip = float(abs(m00 + m11 + (-bb) ** period + 1))
    if closure > 3e-7 or shooting > 3e-7 or min(divisors.values()) <= 1e-6 or flip > 3e-7:
        raise RuntimeError(f"validação p{period}: closure={closure:.2g}, shooting={shooting:.2g}, flip={flip:.2g}")
    return {"closure_error": closure, "shooting_residual": shooting,
            "flip_residual_mp": flip, "minimum_period_verified": True}


def solve_cell(q0, b, c, period):
    q0 = np.asarray(q0, dtype=float).copy()
    q16 = v24.correct_fixed(q0, period, SEGMENTS, b, c)
    m16 = fixed_metrics(q16, b, c, period, SEGMENTS)
    q8 = v24.q_from_start(q16[:2], float(q16[-1]), b, c, period, 8)
    q8 = v24.correct_fixed(q8, period, 8, b, c)
    m8 = fixed_metrics(q8, b, c, period, 8)
    spread = abs(float(q16[-1]) - float(q8[-1]))
    if spread > 2e-7:
        raise RuntimeError(f"segmentação 8/16 divergiu: {spread:.3g}")
    return q16, {
        "a_flip_16seg": float(q16[-1]),
        "a_flip_8seg": float(q8[-1]),
        "segment_spread": spread,
        "closure_16seg": m16["closure_error"],
        "closure_8seg": m8["closure_error"],
        "shooting_16seg": m16["shooting_residual"],
        "shooting_8seg": m8["shooting_residual"],
        "flip_residual_mp_16seg": m16["flip_residual_mp"],
        "flip_residual_mp_8seg": m8["flip_residual_mp"],
        "minimum_period_16seg": m16["minimum_period_verified"],
        "minimum_period_8seg": m8["minimum_period_verified"],
    }


def run():
    with (BASE / "transitions_v26_b_only_pal.csv").open(newline="", encoding="utf-8") as handle:
        b_axis_rows = list(csv.DictReader(handle))
    with (BASE / "transitions_v25_c_only_pal.csv").open(newline="", encoding="utf-8") as handle:
        c_axis_rows = list(csv.DictReader(handle))
    transitions, audits, summaries, failures = [], [], [], []
    for b in B_VALUES:
        for c in C_VALUES:
            exact = {}
            cell_ok = True
            for period in PERIODS:
                try:
                    b_candidates = [r for r in b_axis_rows if int(r["period"]) == period]
                    c_candidates = [r for r in c_axis_rows if int(r["period"]) == period]
                    b_seed = min(b_candidates, key=lambda r: abs(float(r["b"]) - b))
                    c_seed = min(c_candidates, key=lambda r: abs(float(r["c"]) - c))
                    center_seed = min(c_candidates, key=lambda r: abs(float(r["c"])))
                    qb = np.asarray([float(b_seed[f"q_{i:02d}"]) for i in range(2 * SEGMENTS + 1)])
                    qc = np.asarray([float(c_seed[f"q_{i:02d}"]) for i in range(2 * SEGMENTS + 1)])
                    q0 = np.asarray([float(center_seed[f"q_{i:02d}"]) for i in range(2 * SEGMENTS + 1)])
                    predictor = qb + qc - q0
                    q, audit = solve_cell(predictor, b, c, period)
                    exact[period] = float(q[-1])
                    transitions.append({"b": b, "c": c, "period": period,
                                        "segments": SEGMENTS, **audit,
                                        **v24.q_fields(q[:-1])})
                    audits.append({"b": b, "c": c, "period": period,
                                   "status": "validated", **audit})
                except Exception as exc:
                    cell_ok = False
                    audits.append({"b": b, "c": c, "period": period,
                                   "status": "audit_failed",
                                   "failure_type": type(exc).__name__,
                                   "failure": str(exc)})
                    failures.append({"b": b, "c": c, "period": period,
                                     "failure_type": type(exc).__name__,
                                     "failure": str(exc)})
            ordered = (cell_ok and exact[128] < exact[256] < exact[512])
            delta = ((exact[256] - exact[128]) /
                     (exact[512] - exact[256])) if ordered else ""
            summaries.append({"b": b, "c": c,
                              "a128": exact.get(128, ""),
                              "a256": exact.get(256, ""),
                              "a512": exact.get(512, ""),
                              "delta128_256_512": delta,
                              "all_periods_audited": cell_ok,
                              "bifurcation_ordering_valid": ordered})
            print(f"b={b:.2f} c={c:+.4f} audited={cell_ok} "
                  f"delta={delta if delta != '' else 'N/A'}", flush=True)
    for name, data in (("transitions_v27_grid.csv", transitions),
                       ("audits_v27_grid.csv", audits),
                       ("summary_v27_grid.csv", summaries),
                       ("failures_v27_grid.csv", failures)):
        fields = list(dict.fromkeys(k for item in data for k in item))
        with (BASE / name).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(data)
    print(f"grid={len(summaries)}/9 cells; transitions={len(transitions)}; "
          f"audits={len(audits)}; failures={len(failures)}", flush=True)


if __name__ == "__main__":
    run()
