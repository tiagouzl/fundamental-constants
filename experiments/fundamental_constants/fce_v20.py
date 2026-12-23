"""FCE v2.0: continuação contínua do ramo p256 em c ∈ [-0.01, +0.01]."""
from __future__ import annotations

import csv
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v09 import iterate
from experiments.fundamental_constants.fce_v17 import B, DPS, iterate_c, mp_step, residual

PERIODS = (64, 128, 256)
SEGMENTS = (8, 16)
C_MIN, C_MAX, C_STEP = -0.010, 0.010, 0.0005
BASE = Path("experiments/fundamental_constants")


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def v12_baseline() -> dict[int, dict[str, str]]:
    rows = read_csv(BASE / "transitions_v12.csv")
    selected = {int(row["period"]): row for row in rows
                if abs(float(row["b"]) - B) < 1e-12 and int(row["period"]) in PERIODS[:2]}
    if set(selected) != set(PERIODS[:2]):
        raise RuntimeError("âncoras Hénon p64/p128 em b=0.30 ausentes")
    return selected


def period_256_seed(p64: dict, p128: dict, a256: float) -> tuple[np.ndarray, float, float, float, float]:
    """Reconstrói a órbita atratora p256 em c=-0.01 para iniciar a continuação.

    A v1.9 não exportou a fase (x0,y0) no CSV; por isso a âncora é regenerada
    deterministicamente a partir da fase p128 e do intervalo p64→p128.
    """
    fraction = 0.20
    seed_parameter = p128["a_flip"] + fraction * (p128["a_flip"] - p64["a_flip"])
    state = np.asarray((p128["x0"], p128["y0"]), dtype=float)
    c = C_MIN
    for _ in range(500_000):
        state = np.asarray((1.0 - seed_parameter * state[0] ** 2
                            + c * state[0] ** 3 + state[1], B * state[0]), dtype=float)
        if not np.all(np.isfinite(state)):
            raise FloatingPointError("órbita-semente p256 não finita")
    start = state.copy()
    orbit = []
    for _ in range(256):
        orbit.append(state.copy())
        state = np.asarray((1.0 - seed_parameter * state[0] ** 2
                            + c * state[0] ** 3 + state[1], B * state[0]), dtype=float)
    error_256 = float(np.linalg.norm(state - start))
    error_128 = float(np.linalg.norm(iterate_c(start, seed_parameter, B, c, 128) - start))
    if error_256 > 2e-3 or error_128 < 1e-5:
        raise RuntimeError(f"semente não isolou p256: e256={error_256:.3g}, e128={error_128:.3g}")
    # A solução p256 da v1.9 já tem a_flip validado. Recuperamos sua fase
    # resolvendo apenas o fechamento 2D nesse parâmetro conhecido, evitando
    # repetir uma correção acoplada de 33 incógnitas para criar a âncora.
    from scipy.optimize import root as root2
    closure = lambda z: iterate_c(np.asarray(z, dtype=float), a256, B, c, 256) - np.asarray(z, dtype=float)
    phase = root2(closure, start, method="hybr", options={"xtol": 1e-11, "maxfev": 10000})
    phase_error = float(np.linalg.norm(closure(phase.x)))
    if phase_error > 2e-7:
        raise RuntimeError(f"recuperação da fase p256 falhou: {phase_error:.3g}")
    recovered = []
    z = np.asarray(phase.x, dtype=float)
    for _ in range(256):
        recovered.append(z.copy())
        z = np.asarray((1.0 - a256 * z[0] ** 2 + c * z[0] ** 3 + z[1], B * z[0]))
    return np.asarray(recovered), seed_parameter, error_256, error_128, phase_error


def vector_from_state(period: int, segments: int, state: np.ndarray,
                      a: float, c: float) -> np.ndarray:
    length = period // segments
    z = np.asarray(state, dtype=float).copy()
    values: list[float] = []
    for _ in range(segments):
        values.extend(z.tolist())
        z = iterate_c(z, a, B, c, length)
    return np.asarray(values + [a], dtype=float)


def anchor_from_v12(period: int, segments: int,
                    row: dict[str, str]) -> tuple[np.ndarray, float]:
    a = float(row["a_flip"])
    state = np.asarray((float(row["x0"]), float(row["y0"])), dtype=float)
    q = vector_from_state(period, segments, state, a, 0.0)
    # Acompanha o ramo Hénon até c=-0.01, sem usar a solução v18 como chute
    # sem fase: a fase é transportada diretamente desde a âncora original.
    anchor_steps = round(abs(C_MIN) / C_STEP)
    for index in range(1, anchor_steps + 1):
        c = -index * C_STEP
        q = correct(q, period, segments, c)
    return q, -0.010


def residual_fast(q: np.ndarray, c: float, period: int, segments: int) -> np.ndarray:
    """Resíduo em long double para iteração do solver; validação final usa 80 dps."""
    ld = np.longdouble
    a, b, cc = ld(q[-1]), ld(B), ld(c)
    states = [(ld(q[2*i]), ld(q[2*i+1])) for i in range(segments)]
    total = np.eye(2, dtype=np.longdouble)
    out: list[float] = []
    length = period // segments
    for i, (x0, y0) in enumerate(states):
        x, y = x0, y0
        local = np.eye(2, dtype=np.longdouble)
        for _ in range(length):
            derivative = -2*a*x + 3*cc*x*x
            local = np.asarray(((derivative*local[0,0]+local[1,0],
                                 derivative*local[0,1]+local[1,1]),
                                (b*local[0,0], b*local[0,1])), dtype=np.longdouble)
            x, y = 1-a*x*x+cc*x*x*x+y, b*x
        nx, ny = states[(i+1) % segments]
        out.extend((float(x-nx), float(y-ny)))
        total = local @ total
    out.append(float(total[0,0]+total[1,1]+(-b)**period+1))
    return np.asarray(out, dtype=float)


def correct(q: np.ndarray, period: int, segments: int, c: float) -> np.ndarray:
    fun = lambda value: residual_fast(value, c, period, segments)
    solution = root(fun, q, method="hybr", options={"xtol": 1e-10, "maxfev": 12000})
    error = float(np.linalg.norm(fun(solution.x))) if np.all(np.isfinite(solution.x)) else float("inf")
    if error > 2e-7:
        solution = root(fun, q, method="lm", options={"ftol": 1e-14, "xtol": 1e-14,
                                                          "gtol": 1e-14, "maxiter": 12000})
        error = float(np.linalg.norm(fun(solution.x))) if np.all(np.isfinite(solution.x)) else float("inf")
    if error > 2e-7:
        raise RuntimeError(f"correção falhou p={period}, s={segments}, c={c:+.4f}: {error:.3g}")
    return solution.x


def validate(q: np.ndarray, period: int, segments: int, c: float) -> dict:
    a = float(q[-1])
    start = q[:2].copy()
    closure = float(np.linalg.norm(iterate_c(start, a, B, c, period) - start))
    divisors = tuple(d for d in (1, 2, 4, 8, 16, 32, 64, 128) if d < period)
    divisor_errors = {d: float(np.linalg.norm(iterate_c(start, a, B, c, d) - start))
                      for d in divisors}
    minimum = all(value > 1e-6 for value in divisor_errors.values())
    with mp.workdps(DPS):
        x, y, aa, bb, cc = (mp.mpf(float(v)) for v in (start[0], start[1], a, B, c))
        m00, m01, m10, m11 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
        for _ in range(period):
            derivative = -2 * aa * x + 3 * cc * x * x
            n00, n01 = derivative * m00 + m10, derivative * m01 + m11
            n10, n11 = bb * m00, bb * m01
            m00, m01, m10, m11 = n00, n01, n10, n11
            x, y = mp_step(x, y, aa, bb, cc)
        flip = abs(float(m00 + m11 + (-bb) ** period + 1))
    shooting = float(np.linalg.norm(residual(q, B, c, period, segments)))
    fast_shooting = float(np.linalg.norm(residual_fast(q, c, period, segments)))
    if closure > 2e-7 or flip > 2e-7 or shooting > 2e-7 or not minimum:
        raise RuntimeError(f"validação falhou p={period}, s={segments}, c={c:+.4f}: "
                           f"closure={closure:.3g}, flip={flip:.3g}, shooting={shooting:.3g}, "
                           f"minimum={minimum}")
    return {"b": B, "cubic_perturbation": c, "period": period, "segments": segments,
            "a_flip": a, "x0": float(start[0]), "y0": float(start[1]),
            "multiple_shooting_residual": shooting, "multiple_shooting_residual_fast": fast_shooting,
            "closure_error_direct": closure,
            "flip_residual_mp": flip, "minimum_period_verified": minimum,
            "minimum_divisor_return_distance": min(divisor_errors.values()),
            "precision_decimal_digits": DPS}


def continue_branch(period: int, segments: int, q: np.ndarray,
                    c_values: list[float]) -> list[dict]:
    rows: list[dict] = []
    previous_a: float | None = None
    for c in c_values:
        if rows or abs(c - C_MIN) > 1e-12:
            q = correct(q, period, segments, c)
        row = validate(q, period, segments, c)
        row["continuation_step"] = len(rows)
        row["parameter_increment"] = 0.0 if previous_a is None else row["a_flip"] - previous_a
        row["da_dc"] = (None if previous_a is None else
                        (row["a_flip"] - previous_a) / C_STEP)
        rows.append(row)
        previous_a = row["a_flip"]
    return rows


def write_csv(path: Path, rows: list[dict], empty_header: str = "") -> None:
    if rows:
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    else:
        path.write_text(empty_header + "\n", encoding="utf-8")


def analyze() -> tuple[list[dict], list[dict], list[dict]]:
    baseline = v12_baseline()
    c_values = [round(C_MIN + index * C_STEP, 9)
                for index in range(round((C_MAX - C_MIN) / C_STEP) + 1)]
    branches: dict[tuple[int, int], list[dict]] = {}
    failures: list[dict] = []

    for period in PERIODS:
        for segments in SEGMENTS:
            try:
                if period in (64, 128):
                    q, _ = anchor_from_v12(period, segments, baseline[period])
                    initial = validate(q, period, segments, C_MIN)
                else:
                    p64 = branches[(64, segments)][0]
                    p128 = branches[(128, segments)][0]
                    v19_summary = next(row for row in read_csv(BASE / "summary_v19_p256_c_extremes.csv")
                                       if abs(float(row["cubic_perturbation"]) - C_MIN) < 1e-12)
                    a256 = float(v19_summary["a256"])
                    orbit, seed_parameter, seed_e256, seed_e128, phase_error = period_256_seed(
                        p64, p128, a256)
                    length = period // segments
                    guess_states = [orbit[index * length] for index in range(segments)]
                    q = np.asarray([value for state in guess_states for value in state] + [a256], dtype=float)
                    initial = validate(q, period, segments, C_MIN)
                    initial["seed_parameter"] = seed_parameter
                    initial["seed_error_p256"] = seed_e256
                    initial["seed_error_p128"] = seed_e128
                    initial["phase_recovery_error"] = phase_error
                branch = continue_branch(period, segments, q, c_values)
                if abs(branch[0]["a_flip"] - initial["a_flip"]) > 2e-7:
                    raise RuntimeError("continuação alterou a âncora inicial")
                branches[(period, segments)] = branch
                print(f"p={period} s={segments}: {len(branch)} pontos; "
                      f"a(-.01)={branch[0]['a_flip']:.12f}; "
                      f"a(+.01)={branch[-1]['a_flip']:.12f}", flush=True)
            except Exception as exc:
                failures.append({"period": period, "segments": segments,
                                 "last_stage": "anchor or c-continuation",
                                 "failure_type": type(exc).__name__, "failure": str(exc)})
                print(f"PARADA p={period} s={segments}: {type(exc).__name__}: {exc}", flush=True)

    transitions = [row for key in sorted(branches) for row in branches[key]]
    summaries: list[dict] = []
    for index, c in enumerate(c_values):
        by_period: dict[int, dict] = {}
        complete = True
        for period in PERIODS:
            pair = [branches[(period, segments)][index]
                    for segments in SEGMENTS if (period, segments) in branches]
            if len(pair) != 2 or abs(pair[0]["a_flip"] - pair[1]["a_flip"]) > 2e-7:
                complete = False
                break
            by_period[period] = next(row for row in pair if row["segments"] == 8)
        if not complete:
            continue
        a64, a128, a256 = (by_period[p]["a_flip"] for p in PERIODS)
        if not a64 < a128 < a256:
            failures.append({"period": 0, "segments": 0, "last_stage": f"ordering at c={c:+.4f}",
                             "failure_type": "BranchOrderingError",
                             "failure": f"a64={a64}, a128={a128}, a256={a256}"})
            continue
        summaries.append({"b": B, "cubic_perturbation": c, "a64": a64,
                          "a128": a128, "a256": a256,
                          "delta_64_128_256": (a128 - a64) / (a256 - a128),
                          "segment_spread_p64": abs(branches[(64, 8)][index]["a_flip"] - branches[(64, 16)][index]["a_flip"]),
                          "segment_spread_p128": abs(branches[(128, 8)][index]["a_flip"] - branches[(128, 16)][index]["a_flip"]),
                          "segment_spread_p256": abs(branches[(256, 8)][index]["a_flip"] - branches[(256, 16)][index]["a_flip"]),
                          "all_branches_validated": True})
    return transitions, summaries, failures


def main() -> None:
    transitions, summaries, failures = analyze()
    write_csv(BASE / "transitions_v20_p256_continuation.csv", transitions,
              "b,cubic_perturbation,period,segments,a_flip")
    write_csv(BASE / "summary_v20_p256_continuation.csv", summaries,
              "b,cubic_perturbation,a64,a128,a256,delta_64_128_256")
    write_csv(BASE / "failures_v20_p256_continuation.csv", failures,
              "period,segments,last_stage,failure_type,failure")
    print(f"{len(transitions)} pontos individuais; {len(summaries)} valores c completos; "
          f"{len(failures)} falhas registradas", flush=True)


if __name__ == "__main__":
    main()
