"""FCE v1.9: recuperação de ciclos p=256 no mapa cúbico deformado."""
from __future__ import annotations

import csv
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v09 import iterate
from experiments.fundamental_constants.fce_v17 import (
    B, DPS, iterate_c, mp_step, residual,
)

PERIOD = 256
PERIODS_FOR_BASELINE = (64, 128)
SEGMENTS = (8, 16)
TARGET_C = (-0.010, 0.010)
CONTINUATION_INCREMENT = 0.001
SEED_FRACTION = 0.20
BURN_IN = 500_000
BASE = Path("experiments/fundamental_constants")


def v12_baseline() -> dict[int, dict[str, str]]:
    with (BASE / "transitions_v12.csv").open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    selected = {int(row["period"]): row for row in rows
                if abs(float(row["b"]) - B) < 1e-12
                and int(row["period"]) in PERIODS_FOR_BASELINE}
    if set(selected) != set(PERIODS_FOR_BASELINE):
        raise RuntimeError("transições Hénon p64/p128 em b=0.30 ausentes")
    return selected


def initial_multiple_shooting(period: int, segments: int,
                              row: dict[str, str]) -> np.ndarray:
    length = period // segments
    state = np.asarray((float(row["x0"]), float(row["y0"])), dtype=float)
    values: list[float] = []
    for _ in range(segments):
        values.extend(state.tolist())
        state = iterate(state, float(row["a_flip"]), B, length)
    return np.asarray(values + [float(row["a_flip"])], dtype=float)


def continue_baseline(period: int, c_target: float,
                      base: dict[int, dict[str, str]]) -> dict:
    """Transporta p64/p128 de c=0 até c alvo, sem trocar a fase do ramo."""
    q = initial_multiple_shooting(period, 8, base[period])
    max_residual = 0.0
    steps = round(abs(c_target) / CONTINUATION_INCREMENT)
    for index in range(1, steps + 1):
        c = np.sign(c_target) * index * CONTINUATION_INCREMENT
        fun = lambda value, cv=float(c): residual(value, B, cv, period, 8)
        solution = root(fun, q, method="hybr", options={"xtol": 1e-10, "maxfev": 30000})
        error = float(np.linalg.norm(fun(solution.x))) if np.all(np.isfinite(solution.x)) else float("inf")
        if error > 2e-7:
            solution = root(fun, q, method="lm", options={"ftol": 1e-14, "xtol": 1e-14,
                                                              "gtol": 1e-14, "maxiter": 50000})
            error = float(np.linalg.norm(fun(solution.x))) if np.all(np.isfinite(solution.x)) else float("inf")
        if error > 2e-7:
            raise RuntimeError(f"continuação base p={period}, c={c:+.4f} falhou: {error:.3g}")
        q = solution.x
        max_residual = max(max_residual, error)
    return {"a_flip": float(q[-1]), "x0": float(q[0]), "y0": float(q[1]),
            "max_continuation_residual": max_residual, "continuation_steps": steps}


def find_period_256_seed(c: float, p64: dict, p128: dict) -> tuple[np.ndarray, float, float, float]:
    """Obtém uma órbita p256 atratora como semente para multiple shooting.

    A janela é guiada pelo intervalo p64→p128; o estado inicial é a fase p128
    transportada por homotopia. O burn-in seleciona a órbita, não determina a
    bifurcação final, que é corrigida pelo sistema fechamento+flip.
    """
    seed_parameter = p128["a_flip"] + SEED_FRACTION * (p128["a_flip"] - p64["a_flip"])
    state = np.asarray((p128["x0"], p128["y0"]), dtype=float)
    for _ in range(BURN_IN):
        state = np.asarray((1.0 - seed_parameter * state[0] ** 2
                            + c * state[0] ** 3 + state[1], B * state[0]), dtype=float)
        if not np.all(np.isfinite(state)):
            raise FloatingPointError(f"órbita-semente não finita para c={c:+.4f}")
    orbit = []
    start = state.copy()
    for _ in range(PERIOD):
        orbit.append(state.copy())
        state = np.asarray((1.0 - seed_parameter * state[0] ** 2
                            + c * state[0] ** 3 + state[1], B * state[0]), dtype=float)
    error_256 = float(np.linalg.norm(state - start))
    error_128 = float(np.linalg.norm(iterate_c(start, seed_parameter, B, c, 128) - start))
    if error_256 > 2e-3 or error_128 < 1e-5:
        raise RuntimeError(f"semente não isolou ciclo p256: e256={error_256:.3g}, e128={error_128:.3g}")
    return np.asarray(orbit), seed_parameter, error_256, error_128


def validate_solution(q: np.ndarray, c: float, segments: int,
                       seed_parameter: float, seed_error_256: float,
                       seed_error_128: float, seed_residual: float,
                       p64: dict, p128: dict) -> dict:
    a = float(q[-1])
    start = q[:2].copy()
    closure = float(np.linalg.norm(iterate_c(start, a, B, c, PERIOD) - start))
    divisors = (1, 2, 4, 8, 16, 32, 64, 128)
    divisor_errors = {d: float(np.linalg.norm(iterate_c(start, a, B, c, d) - start))
                      for d in divisors}
    minimum = all(value > 1e-6 for value in divisor_errors.values())
    with mp.workdps(DPS):
        x, y, aa, bb, cc = (mp.mpf(float(v)) for v in (start[0], start[1], a, B, c))
        m00, m01, m10, m11 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
        for _ in range(PERIOD):
            derivative = -2 * aa * x + 3 * cc * x * x
            n00, n01 = derivative * m00 + m10, derivative * m01 + m11
            n10, n11 = bb * m00, bb * m01
            m00, m01, m10, m11 = n00, n01, n10, n11
            x, y = mp_step(x, y, aa, bb, cc)
        flip = abs(float(m00 + m11 + (-bb) ** PERIOD + 1))
    if closure > 2e-7 or flip > 2e-7 or not minimum or seed_residual > 2e-7:
        raise RuntimeError(f"validação p256 falhou c={c:+.4f}, s={segments}: "
                           f"fechamento={closure:.3g}, flip={flip:.3g}, mínimo={minimum}, "
                           f"shooting={seed_residual:.3g}")
    return {"b": B, "cubic_perturbation": c, "period": PERIOD,
            "segments": segments, "segment_length": PERIOD // segments,
            "a_flip": a, "a64": p64["a_flip"], "a128": p128["a_flip"],
            "delta_64_128_256": (p128["a_flip"] - p64["a_flip"]) / (a - p128["a_flip"]),
            "seed_parameter": seed_parameter, "seed_fraction_of_p64_p128_gap": SEED_FRACTION,
            "seed_burn_in": BURN_IN, "seed_error_p256": seed_error_256,
            "seed_error_p128": seed_error_128, "multiple_shooting_residual": seed_residual,
            "closure_error_direct": closure, "flip_residual_mp": flip,
            "minimum_period_verified": minimum,
            "minimum_divisor_return_distance": min(divisor_errors.values()),
            "continuation_baseline_steps_p64": p64["continuation_steps"],
            "continuation_baseline_steps_p128": p128["continuation_steps"],
            "baseline_max_residual_p64": p64["max_continuation_residual"],
            "baseline_max_residual_p128": p128["max_continuation_residual"],
            "precision_decimal_digits": DPS, "solver_success": True}


def solve_period_256(c: float, segments: int, p64: dict, p128: dict) -> dict:
    orbit, seed, seed_e256, seed_e128 = find_period_256_seed(c, p64, p128)
    length = PERIOD // segments
    guess_states = [orbit[index * length] for index in range(segments)]
    guess = np.asarray([value for state in guess_states for value in state] + [seed], dtype=float)
    fun = lambda value: residual(value, B, c, PERIOD, segments)
    solution = root(fun, guess, method="hybr", options={"xtol": 1e-10, "maxfev": 60000})
    error = float(np.linalg.norm(fun(solution.x))) if np.all(np.isfinite(solution.x)) else float("inf")
    if error > 2e-7:
        solution = root(fun, guess, method="lm", options={"ftol": 1e-14, "xtol": 1e-14,
                                                            "gtol": 1e-14, "maxiter": 100000})
        error = float(np.linalg.norm(fun(solution.x))) if np.all(np.isfinite(solution.x)) else float("inf")
    if error > 2e-7:
        raise RuntimeError(f"multiple shooting p256 c={c:+.4f}, s={segments}: {error:.3g}")
    row = validate_solution(solution.x, c, segments, seed, seed_e256, seed_e128,
                             error, p64, p128)
    row["solver_success"] = bool(solution.success)
    return row


def write_csv(path: Path, rows: list[dict]) -> None:
    if rows:
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def analyze() -> tuple[list[dict], list[dict], list[dict]]:
    base = v12_baseline()
    rows: list[dict] = []
    summaries: list[dict] = []
    failures: list[dict] = []
    for c in TARGET_C:
        try:
            p64 = continue_baseline(64, c, base)
            p128 = continue_baseline(128, c, base)
            pair = [solve_period_256(c, segments, p64, p128) for segments in SEGMENTS]
            spread = max(row["a_flip"] for row in pair) - min(row["a_flip"] for row in pair)
            if spread > 2e-7:
                raise RuntimeError(f"segmentações discordam em c={c:+.4f}: {spread:.3g}")
            rows.extend(pair)
            chosen = next(row for row in pair if row["segments"] == 8)
            summaries.append({"b": B, "cubic_perturbation": c,
                              "a64": chosen["a64"], "a128": chosen["a128"],
                              "a256": chosen["a_flip"],
                              "delta_64_128_256": chosen["delta_64_128_256"],
                              "segment_spread": spread,
                              "all_segmentations_agree": True})
            print(f"c={c:+.4f} a256={chosen['a_flip']:.14f} "
                  f"delta64/128/256={chosen['delta_64_128_256']:.9f} "
                  f"segment_spread={spread:.2e}", flush=True)
        except Exception as exc:
            failures.append({"cubic_perturbation": c, "period": PERIOD,
                             "last_stage": "p64/p128 continuation, p256 seed or multiple shooting",
                             "failure_type": type(exc).__name__, "failure": str(exc)})
            print(f"PARADA c={c:+.4f}: {type(exc).__name__}: {exc}", flush=True)
    return rows, summaries, failures


def main() -> None:
    rows, summaries, failures = analyze()
    BASE.mkdir(parents=True, exist_ok=True)
    write_csv(BASE / "transitions_v19_p256_c_extremes.csv", rows)
    write_csv(BASE / "summary_v19_p256_c_extremes.csv", summaries)
    if failures:
        write_csv(BASE / "failures_v19_p256_c_extremes.csv", failures)
    else:
        (BASE / "failures_v19_p256_c_extremes.csv").write_text(
            "cubic_perturbation,period,last_stage,failure_type,failure\n", encoding="utf-8")
    print(f"{len(rows)} soluções p256 validadas; {len(summaries)} deformações completas; "
          f"{len(failures)} falhas registradas", flush=True)


if __name__ == "__main__":
    main()
