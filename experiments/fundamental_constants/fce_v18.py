"""FCE v1.8: continuação em amplitude da deformação cúbica do mapa de Hénon."""
from __future__ import annotations

import csv
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v09 import iterate
from experiments.fundamental_constants.fce_v17 import (
    B, DPS, PERIODS, baseline, iterate_c, mp_step, residual,
)

AMPLITUDES = (0.002, 0.005, 0.010)
SEGMENTS = (8, 16)
CONTINUATION_INCREMENT = 0.001
BASE = Path("experiments/fundamental_constants")


def initial_vector(period: int, segments: int, base: dict) -> np.ndarray:
    row = base[period]
    a0, x0, y0 = (float(row[k]) for k in ("a_flip", "x0", "y0"))
    length = period // segments
    states: list[float] = []
    z = np.asarray((x0, y0), dtype=float)
    for _ in range(segments):
        states.extend(z.tolist())
        z = iterate(z, a0, B, length)
    return np.asarray(states + [a0], dtype=float)


def validate(q: np.ndarray, period: int, c: float, segments: int,
             max_residual: float, steps: int) -> dict:
    a = float(q[-1])
    orbit0 = q[:2].copy()
    closure = float(np.linalg.norm(iterate_c(orbit0, a, B, c, period) - orbit0))
    divisors = {d: float(np.linalg.norm(iterate_c(orbit0, a, B, c, d) - orbit0))
                for d in (1, 2, 4, 8, 16, 32, 64) if d < period and period % d == 0}
    minimum = all(value > 1e-6 for value in divisors.values())
    with mp.workdps(DPS):
        x, y, aa, bb, cc = (mp.mpf(float(v)) for v in (orbit0[0], orbit0[1], a, B, c))
        m00, m01, m10, m11 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
        for _ in range(period):
            j = -2*aa*x + 3*cc*x*x
            n00, n01 = j*m00+m10, j*m01+m11
            n10, n11 = bb*m00, bb*m01
            m00, m01, m10, m11 = n00, n01, n10, n11
            x, y = mp_step(x, y, aa, bb, cc)
        flip = abs(float(m00+m11+(-bb)**period+1))
    condition = float(np.linalg.cond(finite_difference_jacobian(
        lambda v: single_shooting_residual(v, period, c),
        np.asarray((orbit0[0], orbit0[1], a), dtype=float))))
    if not np.isfinite(condition):
        raise RuntimeError(f"condicionamento não finito p={period}, c={c:+.4f}")
    if closure > 2e-7 or flip > 2e-7 or not minimum:
        raise RuntimeError(f"validação falhou p={period}, c={c:+.4f}: fechamento={closure:.3g}, flip={flip:.3g}, mínimo={minimum}")
    return {"b": B, "cubic_perturbation": c, "period": period, "segments": segments,
            "a_flip": a, "henon_a_flip": float(a), "parameter_shift": None,
            "continuation_steps": steps, "continuation_increment": CONTINUATION_INCREMENT,
            "max_multiple_shooting_residual": max_residual,
            "closure_error_direct": closure, "flip_residual_mp": flip,
            "minimum_period_verified": minimum, "solver_success": True,
            "precision_decimal_digits": DPS, "critical_order_at_x0": 2,
            "minimum_divisor_return_distance": min(divisors.values(), default=float("inf")),
            "single_shooting_jacobian_condition": condition}


def continue_one(period: int, segments: int, sign: int, base: dict) -> list[dict]:
    q = initial_vector(period, segments, base)
    previous_c = 0.0
    max_residual = 0.0
    rows: list[dict] = []
    n_steps = round(max(AMPLITUDES) / CONTINUATION_INCREMENT)
    targets = {round(sign * value, 9) for value in AMPLITUDES}
    for index in range(1, n_steps + 1):
        c = sign * index * CONTINUATION_INCREMENT
        fun = lambda v, c_value=c: residual(v, B, c_value, period, segments)
        sol = root(fun, q, method="hybr", options={"xtol": 1e-10, "maxfev": 30000})
        err = float(np.linalg.norm(fun(sol.x))) if np.all(np.isfinite(sol.x)) else float("inf")
        if not np.all(np.isfinite(sol.x)) or err > 2e-7:
            sol = root(fun, q, method="lm", options={"ftol": 1e-14, "xtol": 1e-14,
                                                        "gtol": 1e-14, "maxiter": 50000})
            err = float(np.linalg.norm(fun(sol.x))) if np.all(np.isfinite(sol.x)) else float("inf")
        if not np.all(np.isfinite(sol.x)) or err > 2e-7:
            raise RuntimeError(f"continuação falhou p={period}, segmentos={segments}, c={c:+.4f}: resíduo={err:.3g}")
        q = sol.x
        max_residual = max(max_residual, err)
        previous_c = c
        if round(c, 9) in targets:
            row = validate(q, period, c, segments, max_residual, index)
            row["parameter_shift"] = row["a_flip"] - float(base[period]["a_flip"])
            row["henon_a_flip"] = float(base[period]["a_flip"])
            row["continuation_from_previous_c"] = True
            rows.append(row)
    assert previous_c == sign * max(AMPLITUDES)
    return rows


def single_shooting_residual(q: np.ndarray, period: int, c: float) -> np.ndarray:
    with mp.workdps(DPS):
        x, y, a, b, cc = (mp.mpf(float(v)) for v in (q[0], q[1], q[2], B, c))
        x0, y0 = x, y
        m00, m01, m10, m11 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
        for _ in range(period):
            j = -2*a*x + 3*cc*x*x
            n00, n01 = j*m00+m10, j*m01+m11
            n10, n11 = b*m00, b*m01
            m00, m01, m10, m11 = n00, n01, n10, n11
            x, y = mp_step(x, y, a, b, cc)
        return np.asarray((float(x-x0), float(y-y0),
                           float(m00+m11+(-b)**period+1)), dtype=float)


def finite_difference_jacobian(fun, q: np.ndarray, step: float = 2e-6) -> np.ndarray:
    eye = np.eye(q.size)
    return np.column_stack([(fun(q + step*eye[i])-fun(q-step*eye[i]))/(2*step)
                            for i in range(q.size)])


def write_csv(path: Path, rows: list[dict]) -> None:
    if rows:
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def analyze() -> tuple[list[dict], list[dict], list[dict]]:
    base = baseline()
    rows: list[dict] = []
    failures: list[dict] = []
    for sign in (-1, 1):
        for period in PERIODS:
            for segments in SEGMENTS:
                try:
                    rows.extend(continue_one(period, segments, sign, base))
                except Exception as exc:  # registra o limite sem forçar o ramo
                    failures.append({"sign": sign, "period": period, "segments": segments,
                                     "last_target_attempted": str(exc), "failure": type(exc).__name__})
                    print(f"PARADA: sinal={sign:+d}, p={period}, segmentos={segments}: {exc}", flush=True)
    summary: list[dict] = []
    for c in sorted({float(r["cubic_perturbation"]) for r in rows}):
        by_period: dict[int, dict] = {}
        valid = True
        for p in PERIODS:
            pair = [r for r in rows if r["cubic_perturbation"] == c and r["period"] == p]
            if len(pair) != 2:
                valid = False
                break
            if abs(pair[0]["a_flip"]-pair[1]["a_flip"]) > 2e-7:
                raise RuntimeError(f"segmentações discordam em c={c}, p={p}")
            by_period[p] = next(r for r in pair if r["segments"] == 8)
        if not valid:
            continue
        a32, a64, a128 = (by_period[p]["a_flip"] for p in PERIODS)
        if not a32 < a64 < a128:
            raise RuntimeError(f"ordem de bifurcações não monotônica em c={c}: {a32}, {a64}, {a128}")
        delta = (a64-a32)/(a128-a64)
        base_delta = ((float(base[32]["a_flip"])-float(base[64]["a_flip"])) /
                      (float(base[64]["a_flip"])-float(base[128]["a_flip"])))
        summary.append({"b": B, "cubic_perturbation": c, "a32": a32, "a64": a64,
                        "a128": a128, "finite_delta": delta, "baseline_delta": base_delta,
                        "relative_delta_change": (delta/base_delta)-1,
                        "all_segmentations_agree": True})
        print(f"c={c:+.4f} delta={delta:.9f} baseline={base_delta:.9f} "
              f"desvio_relativo={(delta/base_delta-1)*100:+.6f}%", flush=True)
    return rows, summary, failures


def main() -> None:
    rows, summary, failures = analyze()
    BASE.mkdir(parents=True, exist_ok=True)
    write_csv(BASE / "transitions_v18_cubic_amplitude.csv", rows)
    write_csv(BASE / "summary_v18_cubic_amplitude.csv", summary)
    if failures:
        write_csv(BASE / "failures_v18_cubic_amplitude.csv", failures)
    else:
        (BASE / "failures_v18_cubic_amplitude.csv").write_text(
            "sign,period,segments,last_target_attempted,failure\n", encoding="utf-8")
    print(f"{len(rows)} pontos de bifurcação validados; {len(summary)} amplitudes completas; "
          f"resultados em {BASE}", flush=True)


if __name__ == "__main__":
    main()
