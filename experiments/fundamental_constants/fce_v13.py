"""FCE v1.3: validação independente de p=128 por multiple shooting."""
from __future__ import annotations

import csv
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v09 import iterate

PERIOD = 128
B_VALUES = (0.10, 0.20, 0.30, 0.40)
SEGMENT_COUNTS = (4, 8, 16)
DPS = 70
BASE = Path("experiments/fundamental_constants")


def mp_step(x: mp.mpf, y: mp.mpf, a: mp.mpf, b: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    return 1 - a * x * x + y, b * x


def multiple_shooting_residual(q: np.ndarray, b: float, segments: int) -> np.ndarray:
    """Fechamento segmentado e condição flip, sem iterar um único ciclo longo."""
    if PERIOD % segments:
        raise ValueError("segmentos devem dividir o período")
    length = PERIOD // segments
    with mp.workdps(DPS):
        a, bb = mp.mpf(float(q[-1])), mp.mpf(float(b))
        states = [(mp.mpf(float(q[2*i])), mp.mpf(float(q[2*i+1])))
                  for i in range(segments)]
        residuals: list[float] = []
        total = [[mp.mpf(1), mp.mpf(0)], [mp.mpf(0), mp.mpf(1)]]
        for i, (x0, y0) in enumerate(states):
            x, y = x0, y0
            local = [[mp.mpf(1), mp.mpf(0)], [mp.mpf(0), mp.mpf(1)]]
            for _ in range(length):
                j00 = -2 * a * x
                local = [[j00*local[0][0] + local[1][0],
                          j00*local[0][1] + local[1][1]],
                         [bb*local[0][0], bb*local[0][1]]]
                x, y = mp_step(x, y, a, bb)
            nxt = states[(i + 1) % segments]
            residuals.extend((float(x - nxt[0]), float(y - nxt[1])))
            total = [[local[0][0]*total[0][0] + local[0][1]*total[1][0],
                      local[0][0]*total[0][1] + local[0][1]*total[1][1]],
                     [local[1][0]*total[0][0] + local[1][1]*total[1][0],
                      local[1][0]*total[0][1] + local[1][1]*total[1][1]]]
        trace = total[0][0] + total[1][1]
        flip = trace + (-bb) ** PERIOD + 1
        residuals.append(float(flip))
        return np.asarray(residuals, dtype=float)


def seed_from_v12(b: float) -> tuple[np.ndarray, dict[str, float]]:
    with (BASE / "transitions_v12.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    row = next(r for r in rows if int(r["period"]) == PERIOD and abs(float(r["b"]) - b) < 1e-12)
    a, x, y = float(row["a_flip"]), float(row["x0"]), float(row["y0"])
    return np.asarray((x, y, a)), {k: float(row[k]) for k in ("a_flip", "x0", "y0", "closure_error", "flip_residual_mp")}


def solve_multiple_shooting(b: float, segments: int) -> dict:
    base, v12 = seed_from_v12(b)
    x, y, a = base
    orbit = []
    state = np.asarray((x, y), dtype=float)
    length = PERIOD // segments
    for _ in range(segments):
        orbit.extend(state.tolist())
        state = iterate(state, a, b, length)
    guess = np.asarray(orbit + [a], dtype=float)
    fun = lambda z: multiple_shooting_residual(z, b, segments)
    solution = root(fun, guess, method="hybr", options={"xtol": 1e-10, "maxfev": 30000})
    residual = float(np.linalg.norm(fun(solution.x)))
    if not np.all(np.isfinite(solution.x)) or residual > 2e-8:
        solution = root(fun, guess, method="lm", options={"ftol": 1e-14, "xtol": 1e-14,
                                                            "gtol": 1e-14, "maxiter": 50000})
        residual = float(np.linalg.norm(fun(solution.x)))
    if not np.all(np.isfinite(solution.x)) or residual > 2e-8:
        raise RuntimeError(f"multiple shooting falhou b={b}, segmentos={segments}, resíduo={residual:.3g}")
    states = solution.x[:-1].reshape(segments, 2)
    a_ms = float(solution.x[-1])
    # Verificação direta do ciclo completo, fora do sistema segmentado.
    closure = float(np.linalg.norm(iterate(states[0], a_ms, b, PERIOD) - states[0]))
    divisor_errors = [float(np.linalg.norm(iterate(states[0], a_ms, b, d) - states[0]))
                      for d in (1, 2, 4, 8, 16, 32, 64)]
    minimum = all(err > 1e-6 for err in divisor_errors)
    full_q = np.r_[states[0], a_ms]
    # O flip residual é calculado novamente com uma única órbita em alta precisão.
    with mp.workdps(DPS):
        xx, yy, aa, bb = (mp.mpf(float(v)) for v in (states[0, 0], states[0, 1], a_ms, b))
        m00, m01, m10, m11 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
        for _ in range(PERIOD):
            j00 = -2 * aa * xx
            n00, n01 = j00*m00 + m10, j00*m01 + m11
            n10, n11 = bb*m00, bb*m01
            m00, m01, m10, m11 = n00, n01, n10, n11
            xx, yy = mp_step(xx, yy, aa, bb)
        flip = float(m00 + m11 + (-bb)**PERIOD + 1)
    if closure > 2e-7 or not minimum or abs(flip) > 2e-8:
        raise RuntimeError(f"validação falhou b={b}, s={segments}: closure={closure:.3g}, flip={flip:.3g}, min={minimum}")
    return {"b": b, "period": PERIOD, "segments": segments, "segment_length": length,
            "a_flip": a_ms, "v12_a_flip": v12["a_flip"],
            "a_absolute_difference": abs(a_ms-v12["a_flip"]),
            "a_relative_difference": abs(a_ms-v12["a_flip"])/abs(v12["a_flip"]),
            "multiple_shooting_residual": residual, "closure_error_direct": closure,
            "flip_residual_mp": abs(flip), "minimum_period_verified": minimum,
            "v12_closure_error": v12["closure_error"], "v12_flip_residual_mp": v12["flip_residual_mp"],
            "solver_success": bool(solution.success), "precision_decimal_digits": DPS,
            "initial_guess_source": "v1.2 CSV; independently corrected with multiple shooting"}


def analyze() -> list[dict]:
    rows = [solve_multiple_shooting(b, n) for b in B_VALUES for n in SEGMENT_COUNTS]
    for b in B_VALUES:
        values = [r["a_flip"] for r in rows if r["b"] == b]
        if max(values)-min(values) > 2e-7:
            raise RuntimeError(f"dependência excessiva do número de segmentos em b={b}: {values}")
    return rows


def main() -> None:
    rows = analyze()
    path = BASE / "validation_multiple_shooting_v13.csv"
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    for r in rows:
        print(f"b={r['b']:.2f} segmentos={r['segments']:2d} a={r['a_flip']:.12f} "
              f"|Δa|={r['a_absolute_difference']:.2e} res={r['multiple_shooting_residual']:.2e}")
    print(f"{len(rows)} refinamentos independentes validados: {path}")


if __name__ == "__main__":
    main()
