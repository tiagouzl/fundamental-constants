"""FCE v1.0: teste de robustez da cascata de Hénon para vários b."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v09 import (
    flip_residual,
    iterate,
    monodromy_matrix,
    periodic_orbit,
)


PERIODS = (1, 2, 4, 8, 16, 32)
B_VALUES = (0.1, 0.2, 0.3, 0.4)
# Parâmetros interiores das janelas estáveis, usados exclusivamente como
# sementes para obter órbitas periódicas iniciais antes da solução flip.
SEEDS = {
    0.1: {1: 0.60, 2: 1.00, 4: 1.20, 8: 1.25, 16: 1.259, 32: 1.2625},
    0.2: {1: 0.47, 2: 0.80, 4: 1.08, 8: 1.13, 16: 1.145, 32: 1.148},
    0.3: {1: 0.36, 2: 0.90, 4: 1.02, 8: 1.05, 16: 1.052, 32: 1.0573},
    0.4: {1: 0.26, 2: 0.60, 4: 0.90, 8: 0.98, 16: 0.987, 32: 0.9905},
}


def proper_divisors(period: int) -> tuple[int, ...]:
    return tuple(value for value in range(1, period) if period % value == 0)


def solve_flip_for_b(
    period: int,
    b: float,
    seed_parameter: float | None = None,
    burn: int = 60_000,
) -> dict[str, float | int | bool]:
    """Resolve e valida uma bifurcação flip para um b e período dados."""
    if period not in PERIODS:
        raise ValueError(f"período deve pertencer a {PERIODS}")
    if not 0.0 < b < 1.0:
        raise ValueError("b deve estar no intervalo (0, 1)")
    if seed_parameter is None:
        try:
            seed_parameter = SEEDS[b][period]
        except KeyError as exc:
            raise ValueError(f"sem semente definida para b={b}, período={period}") from exc

    cycle = periodic_orbit(seed_parameter, b, period, burn=burn)
    guess = np.asarray((cycle[0, 0], cycle[0, 1], seed_parameter + 1e-4))
    solution = root(
        flip_residual,
        guess,
        args=(period, b),
        method="hybr",
        options={"xtol": 1e-10, "maxfev": 6000},
    )
    x, y, a = (float(value) for value in solution.x)
    start = np.asarray((x, y))
    matrix, end = monodromy_matrix(start, a, b, period)
    residual_norm = float(np.linalg.norm(flip_residual(solution.x, period, b)))
    closure_error = float(np.linalg.norm(end - start))
    divisor_errors = {
        divisor: float(np.linalg.norm(iterate(start, a, b, divisor) - start))
        for divisor in proper_divisors(period)
    }
    minimum_period = all(error > 1e-6 for error in divisor_errors.values())
    eigenvalues = np.linalg.eigvals(matrix)
    critical_index = int(np.argmin(np.abs(eigenvalues + 1.0)))
    critical = complex(eigenvalues[critical_index])
    secondary = complex(eigenvalues[1 - critical_index])

    expected_det = (-b) ** period
    actual_det = float(np.linalg.det(matrix))
    # Para p>=16, o multiplicador secundário aproxima-se do limite de
    # precisão; não usamos o determinante numérico como critério de aceitação.
    determinant_checked = period <= 8
    determinant_relative_error = (
        abs(actual_det - expected_det) / max(abs(expected_det), 1e-300)
        if determinant_checked else float("nan")
    )
    determinant_ok = not determinant_checked or determinant_relative_error < 2e-5
    accepted = bool(
        solution.success
        and residual_norm < 2e-7
        and closure_error < 2e-7
        and minimum_period
        and abs(critical + 1.0) < 2e-5
        and determinant_ok
    )
    if not accepted:
        raise RuntimeError(
            f"flip rejeitado (b={b}, p={period}): success={solution.success}, "
            f"resíduo={residual_norm:.3g}, fechamento={closure_error:.3g}, "
            f"período mínimo={minimum_period}, lambda_c={critical}, "
            f"erro det={determinant_relative_error:.3g}"
        )

    return {
        "b": b,
        "period": period,
        "next_period": 2 * period,
        "a_flip": a,
        "x0": x,
        "y0": y,
        "closure_error": closure_error,
        "residual_norm": residual_norm,
        "critical_real": float(critical.real),
        "critical_imag": float(critical.imag),
        "secondary_real": float(secondary.real),
        "secondary_imag": float(secondary.imag),
        "secondary_abs": float(abs(secondary)),
        "secondary_abs_expected": float(b**period),
        "determinant": actual_det,
        "determinant_expected": expected_det,
        "determinant_relative_error": determinant_relative_error,
        "determinant_numerically_checked": determinant_checked,
        "minimum_period_verified": minimum_period,
        "solver_success": bool(solution.success),
    }


def analyze(b_values: tuple[float, ...] = B_VALUES) -> tuple[list[dict], list[dict], list[dict]]:
    transitions: list[dict] = []
    ratios: list[dict] = []
    for b in b_values:
        rows = [solve_flip_for_b(period, b) for period in PERIODS]
        transitions.extend(rows)
        for index in range(len(rows) - 2):
            first, second, third = rows[index : index + 3]
            earlier = float(second["a_flip"]) - float(first["a_flip"])
            later = float(third["a_flip"]) - float(second["a_flip"])
            if earlier <= 0.0 or later <= 0.0:
                raise RuntimeError(f"intervalos não crescentes para b={b}")
            ratios.append(
                {
                    "b": b,
                    "from_period": first["period"],
                    "middle_period": second["period"],
                    "to_period": third["period"],
                    "earlier_interval": earlier,
                    "later_interval": later,
                    "delta_estimate": earlier / later,
                }
            )
    summaries: list[dict] = []
    for first_period in (1, 2, 4, 8):
        selected = [
            row for row in ratios if row["from_period"] == first_period
        ]
        values = np.asarray([float(row["delta_estimate"]) for row in selected])
        summaries.append(
            {
                "from_period": first_period,
                "middle_period": 2 * first_period,
                "to_period": 4 * first_period,
                "b_count": len(values),
                "mean_delta": float(np.mean(values)),
                "std_delta": float(np.std(values)),
                "min_delta": float(np.min(values)),
                "max_delta": float(np.max(values)),
                "relative_range_percent": float(
                    100.0 * (np.max(values) - np.min(values)) / np.mean(values)
                ),
            }
        )
    return transitions, ratios, summaries


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("experiments/fundamental_constants"))
    args = parser.parse_args()
    transitions, ratios, summaries = analyze()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "transitions_v10.csv", transitions)
    write_csv(args.output_dir / "ratios_v10.csv", ratios)
    write_csv(args.output_dir / "summary_v10.csv", summaries)
    print("FCE v1.0 — robustez da cascata de Hénon sob variação de b")
    for row in summaries:
        print(
            f"p={row['from_period']:>2},{row['middle_period']:<2},{row['to_period']:<2} "
            f"média={row['mean_delta']:.9f} desvio={row['std_delta']:.6f} "
            f"faixa={row['min_delta']:.9f}..{row['max_delta']:.9f} "
            f"dispersão={row['relative_range_percent']:.3f}%"
        )
    print(f"{len(transitions)} bifurcações verificadas; CSV em {args.output_dir}")


if __name__ == "__main__":
    main()
