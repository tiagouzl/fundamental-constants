"""FCE v2.1: tentativa de estender a cascata de Hénon cúbico até p=512."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v17 import B, iterate_c
from experiments.fundamental_constants.fce_v20 import read_csv, residual_fast, validate

BASE = Path("experiments/fundamental_constants")
PERIOD = 512
SEGMENTS = (8, 16)
TARGET_C = (-0.010, 0.0, 0.010)
BURN_IN = 1_000_000
SEED_FRACTION = 0.30


def v20_anchors(c: float) -> tuple[dict, dict]:
    rows = read_csv(BASE / "transitions_v20_p256_continuation.csv")
    selected = {}
    for period in (128, 256):
        candidates = [row for row in rows if int(row["period"]) == period
                      and int(row["segments"]) == 8
                      and abs(float(row["cubic_perturbation"]) - c) < 1e-10]
        if len(candidates) != 1:
            raise RuntimeError(f"âncora v2.0 p{period} ausente em c={c:+.4f}")
        selected[period] = candidates[0]
    return selected[128], selected[256]


def seed_period_512(c: float) -> tuple[np.ndarray, float, float, float]:
    """Seleciona uma órbita p512 estável para inicializar o corretor.

    O parâmetro-semente fica 30% do intervalo p128→p256 acima de a256,
    suficiente para atravessar a próxima duplicação sem usar delta conhecido.
    """
    p128, p256 = v20_anchors(c)
    a128, a256 = float(p128["a_flip"]), float(p256["a_flip"])
    seed_parameter = a256 + SEED_FRACTION * (a256 - a128)
    state = np.asarray((float(p256["x0"]), float(p256["y0"])), dtype=float)
    for _ in range(BURN_IN):
        state = np.asarray((1.0 - seed_parameter * state[0] ** 2
                            + c * state[0] ** 3 + state[1], B * state[0]), dtype=float)
        if not np.all(np.isfinite(state)):
            raise FloatingPointError(f"órbita-semente p512 não finita em c={c:+.4f}")
    start = state.copy()
    orbit = []
    for _ in range(PERIOD):
        orbit.append(state.copy())
        state = np.asarray((1.0 - seed_parameter * state[0] ** 2
                            + c * state[0] ** 3 + state[1], B * state[0]), dtype=float)
    error_512 = float(np.linalg.norm(state - start))
    error_256 = float(np.linalg.norm(iterate_c(start, seed_parameter, B, c, 256) - start))
    divisor_errors = {d: float(np.linalg.norm(iterate_c(start, seed_parameter, B, c, d) - start))
                      for d in (1, 2, 4, 8, 16, 32, 64, 128, 256)}
    min_divisor = min(divisor_errors.values())
    if error_512 > 2e-3 or min_divisor < 1e-5:
        raise RuntimeError(f"semente não isolou p512: e512={error_512:.3g}, "
                           f"menor retorno divisor={min_divisor:.3g}")
    return np.asarray(orbit), seed_parameter, error_512, error_256


def correct(q: np.ndarray, c: float, segments: int) -> np.ndarray:
    fun = lambda value: residual_fast(value, c, PERIOD, segments)
    solution = root(fun, q, method="hybr", options={"xtol": 1e-10, "maxfev": 30000})
    error = float(np.linalg.norm(fun(solution.x))) if np.all(np.isfinite(solution.x)) else float("inf")
    if error > 2e-7:
        solution = root(fun, q, method="lm", options={"ftol": 1e-14, "xtol": 1e-14,
                                                          "gtol": 1e-14, "maxiter": 30000})
        error = float(np.linalg.norm(fun(solution.x))) if np.all(np.isfinite(solution.x)) else float("inf")
    if error > 2e-7:
        raise RuntimeError(f"multiple shooting p512 s={segments} c={c:+.4f}: resíduo {error:.3g}")
    return solution.x


def validate_512(q: np.ndarray, c: float, segments: int) -> dict:
    # Reaproveita fechamento, período mínimo e Floquet MP do validador v2.0.
    row = validate(q, PERIOD, segments, c)
    return_256 = float(np.linalg.norm(iterate_c(q[:2], float(q[-1]), B, c, 256) - q[:2]))
    if return_256 <= 1e-6:
        raise RuntimeError(f"período mínimo p512 não confirmado: retorno p256={return_256:.3g}")
    row["minimum_period_verified"] = bool(row["minimum_period_verified"] and return_256 > 1e-6)
    row["minimum_divisor_return_distance"] = min(row["minimum_divisor_return_distance"], return_256)
    row["return_distance_p256"] = return_256
    row["period"] = PERIOD
    row["segment_length"] = PERIOD // segments
    row["multiple_shooting_residual_fast"] = float(
        np.linalg.norm(residual_fast(q, c, PERIOD, segments)))
    return row


def solve_one(c: float, segments: int, orbit: np.ndarray,
              seed_parameter: float) -> dict:
    length = PERIOD // segments
    states = [orbit[index * length] for index in range(segments)]
    q = np.asarray([value for state in states for value in state] + [seed_parameter], dtype=float)
    q = correct(q, c, segments)
    row = validate_512(q, c, segments)
    row["seed_parameter"] = seed_parameter
    row["seed_burn_in"] = BURN_IN
    row["seed_fraction_of_p128_p256_gap"] = SEED_FRACTION
    return row


def analyze() -> tuple[list[dict], list[dict], list[dict]]:
    transitions: list[dict] = []
    summaries: list[dict] = []
    failures: list[dict] = []
    for c in TARGET_C:
        try:
            orbit, seed_parameter, seed512, seed256 = seed_period_512(c)
            pair = [solve_one(c, segments, orbit, seed_parameter) for segments in SEGMENTS]
            spread = abs(pair[0]["a_flip"] - pair[1]["a_flip"])
            if spread > 2e-7:
                raise RuntimeError(f"segmentações discordam: {spread:.3g}")
            p128, p256 = v20_anchors(c)
            chosen = next(row for row in pair if row["segments"] == 8)
            a128, a256, a512 = (float(p128["a_flip"]), float(p256["a_flip"]),
                                float(chosen["a_flip"]))
            if not a128 < a256 < a512:
                raise RuntimeError(f"ordem de bifurcações inválida: {a128}, {a256}, {a512}")
            delta = (a256 - a128) / (a512 - a256)
            for row in pair:
                row["seed_error_p512"] = seed512
                row["seed_error_p256"] = seed256
            transitions.extend(pair)
            summaries.append({"b": B, "cubic_perturbation": c,
                              "a128": a128, "a256": a256, "a512": a512,
                              "delta_128_256_512": delta,
                              "segment_spread": spread,
                              "seed_parameter": seed_parameter,
                              "seed_error_p512": seed512,
                              "seed_error_p256": seed256,
                              "all_segmentations_agree": True})
            print(f"c={c:+.4f} a512={a512:.14f} delta128/256/512={delta:.9f} "
                  f"spread={spread:.2e}", flush=True)
        except Exception as exc:
            failures.append({"cubic_perturbation": c, "period": PERIOD,
                             "last_stage": "seed or multiple shooting",
                             "failure_type": type(exc).__name__, "failure": str(exc)})
            print(f"PARADA c={c:+.4f}: {type(exc).__name__}: {exc}", flush=True)
    return transitions, summaries, failures


def write_csv(path: Path, rows: list[dict], header: str) -> None:
    if rows:
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    else:
        path.write_text(header + "\n", encoding="utf-8")


def main() -> None:
    transitions, summaries, failures = analyze()
    write_csv(BASE / "transitions_v21_p512.csv", transitions,
              "b,cubic_perturbation,period,segments,a_flip")
    write_csv(BASE / "summary_v21_p512.csv", summaries,
              "b,cubic_perturbation,a128,a256,a512,delta_128_256_512")
    write_csv(BASE / "failures_v21_p512.csv", failures,
              "cubic_perturbation,period,last_stage,failure_type,failure")
    print(f"{len(transitions)} soluções p512; {len(summaries)} deformações completas; "
          f"{len(failures)} falhas", flush=True)


if __name__ == "__main__":
    main()
