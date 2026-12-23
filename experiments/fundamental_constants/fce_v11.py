"""FCE v1.1: continuação em dissipação das bifurcações flip de Hénon."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v09 import (
    flip_residual, iterate, monodromy_matrix, periodic_orbit, solve_flip,
)
from experiments.fundamental_constants.fce_v10 import solve_flip_for_b


PERIODS = (1, 2, 4, 8, 16, 32, 64)
B_VALUES = tuple(round(value, 2) for value in np.arange(0.10, 0.401, 0.05))
B_ANCHOR = 0.30


def proper_divisors(period: int) -> tuple[int, ...]:
    return tuple(d for d in range(1, period) if period % d == 0)


def _anchor_solution(period: int) -> np.ndarray:
    if period <= 32:
        row = solve_flip_for_b(period, B_ANCHOR)
        return np.asarray((row["x0"], row["y0"], row["a_flip"]), dtype=float)
    row = solve_flip(period, B_ANCHOR, seed_parameter=1.0578)
    return np.asarray((row["x0"], row["y0"], row["a_flip"]), dtype=float)


def continue_one(period: int, b_values: tuple[float, ...] = B_VALUES,
                 anchor: float = B_ANCHOR) -> list[dict]:
    """Continua uma solução em b nos dois sentidos a partir de uma âncora."""
    if period not in PERIODS:
        raise ValueError(f"período deve pertencer a {PERIODS}")
    if anchor not in b_values:
        raise ValueError("a grade de b precisa conter a âncora")
    values = sorted({float(b) for b in b_values})
    if any(not 0.0 < b < 1.0 for b in values):
        raise ValueError("todos os valores de b devem estar em (0, 1)")
    anchor_solution = _anchor_solution(period)
    anchor_index = values.index(anchor)
    solutions: dict[float, np.ndarray] = {anchor: anchor_solution}

    for direction in (-1, 1):
        indices = range(anchor_index + direction, -1 if direction < 0 else len(values), direction)
        previous_b = anchor
        previous = anchor_solution.copy()
        for index in indices:
            target_b = values[index]
            # Passos internos menores evitam saltar de ramo em ciclos estreitos.
            nsteps = max(1, int(np.ceil(abs(target_b - previous_b) / 0.01)))
            for b in np.linspace(previous_b, target_b, nsteps + 1)[1:]:
                known = sorted(solutions)
                if len(known) >= 2:
                    if direction > 0:
                        b0, b1 = known[-2], known[-1]
                    else:
                        b0, b1 = known[1], known[0]
                    s0, s1 = solutions[b0], solutions[b1]
                    guess = s1 + (b - b1) * (s1 - s0) / (b1 - b0)
                else:
                    guess = previous.copy()
                result = root(flip_residual, guess, args=(period, float(b)), method="hybr",
                              options={"xtol": 1e-10, "maxfev": 10000})
                candidate = np.asarray(result.x, dtype=float)
                residual = float(np.linalg.norm(flip_residual(candidate, period, float(b))))
                if not result.success or residual > 3e-7 or not np.all(np.isfinite(candidate)):
                    result = root(flip_residual, previous, args=(period, float(b)), method="hybr",
                                  options={"xtol": 1e-10, "maxfev": 15000})
                    candidate = np.asarray(result.x, dtype=float)
                    residual = float(np.linalg.norm(flip_residual(candidate, period, float(b))))
                if not result.success or residual > 3e-7:
                    raise RuntimeError(f"continuação falhou em p={period}, b={b}: resíduo={residual:.3g}")
                solutions[float(b)] = candidate
                previous_b, previous = float(b), candidate

    rows = []
    for b in values:
        x, y, a = (float(v) for v in solutions[b])
        start = np.asarray((x, y))
        matrix, end = monodromy_matrix(start, a, b, period)
        closure = float(np.linalg.norm(end - start))
        residual = float(np.linalg.norm(flip_residual(solutions[b], period, b)))
        divisor_errors = [float(np.linalg.norm(iterate(start, a, b, d) - start))
                          for d in proper_divisors(period)]
        minimum = all(error > 1e-6 for error in divisor_errors)
        # Não calcular autovalores/determinante do produto longo: usar traço
        # e determinante analítico (-b)^p para testar o polinômio de Floquet.
        trace = float(np.trace(matrix))
        det_exact = (-b) ** period
        flip_error = abs(trace + det_exact + 1.0)
        if closure > 3e-7 or residual > 3e-7 or not minimum or flip_error > 3e-6:
            raise RuntimeError(f"validação falhou em p={period}, b={b}: closure={closure:.2g}, "
                               f"residual={residual:.2g}, mínimo={minimum}, flip={flip_error:.2g}")
        rows.append({"b": b, "period": period, "next_period": 2 * period,
                     "a_flip": a, "x0": x, "y0": y,
                     "closure_error": closure, "residual_norm": residual,
                     "trace_monodromy": trace, "determinant_analytic": det_exact,
                     "flip_condition_error": flip_error,
                     "minimum_period_verified": minimum,
                     "continuation_anchor": anchor})
    return rows


def analyze(periods: tuple[int, ...] = PERIODS,
            b_values: tuple[float, ...] = B_VALUES) -> tuple[list[dict], list[dict]]:
    transitions = []
    for period in periods:
        transitions.extend(continue_one(period, b_values))
    ratios = []
    for b in b_values:
        selected = sorted((r for r in transitions if r["b"] == b), key=lambda r: r["period"])
        for first, second, third in zip(selected, selected[1:], selected[2:]):
            earlier = second["a_flip"] - first["a_flip"]
            later = third["a_flip"] - second["a_flip"]
            if earlier <= 0 or later <= 0:
                raise RuntimeError(f"sequência não crescente em b={b}")
            ratios.append({"b": b, "from_period": first["period"],
                           "middle_period": second["period"], "to_period": third["period"],
                           "earlier_interval": earlier, "later_interval": later,
                           "delta_estimate": earlier / later})
    return transitions, ratios


def write_csv(path: Path, rows: list[dict]) -> None:
    if rows:
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("experiments/fundamental_constants"))
    parser.add_argument("--periods", type=int, nargs="+", default=list(PERIODS))
    args = parser.parse_args()
    transitions, ratios = analyze(tuple(args.periods))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "transitions_v11.csv", transitions)
    write_csv(args.output_dir / "ratios_v11.csv", ratios)
    print("FCE v1.1 — continuação em b do mapa de Hénon")
    for period in args.periods:
        subset = [r for r in transitions if r["period"] == period]
        print(f"p={period:>3}: {len(subset)} pontos, a_flip={subset[0]['a_flip']:.12f}..{subset[-1]['a_flip']:.12f}")
    for row in ratios:
        if row["from_period"] >= 4:
            print(f"b={row['b']:.2f} delta({row['from_period']},{row['middle_period']},{row['to_period']})={row['delta_estimate']:.9f}")
    print(f"{len(transitions)} soluções continuadas e validadas; CSV em {args.output_dir}")


if __name__ == "__main__":
    main()
