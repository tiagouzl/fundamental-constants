"""FCE v0.9: bifurcações flip no mapa de Hénon bidimensional."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import root


B_PARAMETER = 0.3
# Valores de partida para localizar ciclos estáveis; não são usados como resultados.
SEED_PARAMETERS = {1: 0.36, 2: 0.90, 4: 1.02, 8: 1.05,
                   16: 1.052, 32: 1.0573, 64: 1.0578}
PERIODS = tuple(SEED_PARAMETERS)


def step(state: np.ndarray, a: float, b: float) -> np.ndarray:
    x, y = state
    return np.asarray((1.0 - a * x * x + y, b * x), dtype=float)


def jacobian(state: np.ndarray, a: float, b: float) -> np.ndarray:
    x, _ = state
    return np.asarray(((-2.0 * a * x, 1.0), (b, 0.0)), dtype=float)


def iterate(state: np.ndarray, a: float, b: float, steps: int) -> np.ndarray:
    current = np.asarray(state, dtype=float).copy()
    for _ in range(steps):
        current = step(current, a, b)
        if not np.all(np.isfinite(current)):
            raise FloatingPointError("órbita não finita durante a iteração")
    return current


def periodic_orbit(a: float, b: float, period: int, burn: int = 80_000,
                   initial: tuple[float, float] = (0.1, 0.1)) -> np.ndarray:
    """Obtém uma órbita p-periódica aproximada após descartar o transiente."""
    state = iterate(np.asarray(initial), a, b, burn)
    orbit = []
    for _ in range(period):
        orbit.append(state.copy())
        state = step(state, a, b)
    return np.asarray(orbit)


def monodromy_matrix(state: np.ndarray, a: float, b: float,
                     period: int) -> tuple[np.ndarray, np.ndarray]:
    """Produto ordenado J(z[p-1])...J(z[0]) e estado após p passos."""
    current = np.asarray(state, dtype=float).copy()
    matrix = np.eye(2)
    for _ in range(period):
        matrix = jacobian(current, a, b) @ matrix
        current = step(current, a, b)
    return matrix, current


def flip_residual(unknowns: np.ndarray, period: int, b: float) -> np.ndarray:
    """Fechamento do ciclo + det(M + I)=0, equivalente a lambda=-1."""
    x, y, a = unknowns
    start = np.asarray((x, y), dtype=float)
    matrix, end = monodromy_matrix(start, float(a), b, period)
    # det(M)=(-b)^p exatamente; usar a identidade reduz cancelamento numérico.
    flip_condition = float(np.trace(matrix) + (-b) ** period + 1.0)
    return np.asarray((end[0] - x, end[1] - y, flip_condition))


def _proper_divisors(period: int) -> tuple[int, ...]:
    return tuple(value for value in range(1, period) if period % value == 0)


def solve_flip(period: int, b: float = B_PARAMETER,
               seed_parameter: float | None = None,
               burn: int = 80_000) -> dict[str, float | int | bool]:
    """Resolve diretamente o ciclo p e a condição de flip do seu Floquet."""
    if period not in PERIODS:
        raise ValueError(f"período deve pertencer a {PERIODS}")
    if not 0.0 < b < 1.0:
        raise ValueError("b deve estar no intervalo (0, 1) para este experimento")
    seed = SEED_PARAMETERS[period] if seed_parameter is None else seed_parameter
    cycle = periodic_orbit(seed, b, period, burn=burn)
    initial_guess = np.asarray((cycle[0, 0], cycle[0, 1], seed + 1e-4))
    solution = root(flip_residual, initial_guess, args=(period, b),
                    method="hybr", options={"xtol": 1e-10, "maxfev": 4000})
    x, y, a = (float(value) for value in solution.x)
    start = np.asarray((x, y))
    matrix, end = monodromy_matrix(start, a, b, period)
    residual_norm = float(np.linalg.norm(flip_residual(solution.x, period, b)))
    divisor_errors = {
        divisor: float(np.linalg.norm(iterate(start, a, b, divisor) - start))
        for divisor in _proper_divisors(period)
    }
    minimum_period = all(error > 1e-6 for error in divisor_errors.values())
    closure_error = float(np.linalg.norm(end - start))
    eigenvalues = np.linalg.eigvals(matrix)
    critical_index = int(np.argmin(np.abs(eigenvalues + 1.0)))
    critical = complex(eigenvalues[critical_index])
    secondary = complex(eigenvalues[1 - critical_index])
    expected_det = (-b) ** period
    actual_det = float(np.linalg.det(matrix))
    # A partir de p=32, det(M) fica abaixo da precisão relativa útil de
    # uma matriz 2x2 formada por produtos longos; não fingir que foi medido.
    determinant_relative_error = (
        abs(actual_det - expected_det) / max(abs(expected_det), 1e-300)
        if period <= 16 else float("nan")
    )
    determinant_check = period > 16 or determinant_relative_error < 2e-5
    accepted = bool(solution.success and residual_norm < 2e-7 and
                    closure_error < 2e-7 and minimum_period and
                    abs(critical + 1.0) < 2e-5 and determinant_check)
    if not accepted:
        raise RuntimeError(
            f"solução p={period} rejeitada: success={solution.success}, "
            f"resíduo={residual_norm:.3g}, fechamento={closure_error:.3g}, "
            f"período mínimo={minimum_period}, lambda={critical}, "
            f"erro det={determinant_relative_error:.3g}"
        )
    return {
        "period": period,
        "next_period": 2 * period,
        "b": b,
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
        "secondary_abs_expected": float(b ** period),
        "determinant": actual_det,
        "determinant_expected": expected_det,
        "determinant_relative_error": determinant_relative_error,
        "determinant_numerically_checked": period <= 16,
        "minimum_period_verified": minimum_period,
        "solver_success": bool(solution.success),
    }


def analyze(b: float = B_PARAMETER, periods: tuple[int, ...] = PERIODS
             ) -> tuple[list[dict], list[dict], list[dict]]:
    transitions = [solve_flip(period, b) for period in periods]
    ratios: list[dict] = []
    for index in range(len(transitions) - 2):
        first, second, third = transitions[index:index + 3]
        earlier = float(second["a_flip"]) - float(first["a_flip"])
        later = float(third["a_flip"]) - float(second["a_flip"])
        if earlier <= 0.0 or later <= 0.0:
            raise RuntimeError("sequência de bifurcações não é estritamente crescente")
        ratios.append({
            "b": b,
            "from_period": first["period"],
            "middle_period": second["period"],
            "to_period": third["period"],
            "earlier_interval": earlier,
            "later_interval": later,
            "delta_estimate": earlier / later,
        })
    return transitions, ratios, transitions


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--b", type=float, default=B_PARAMETER)
    parser.add_argument("--output-dir", type=Path,
                        default=Path("experiments/fundamental_constants"))
    args = parser.parse_args()
    transitions, ratios, floquet = analyze(args.b)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "transitions_v09.csv", transitions)
    write_csv(args.output_dir / "ratios_v09.csv", ratios)
    write_csv(args.output_dir / "floquet_v09.csv", floquet)
    print("FCE v0.9 — mapa de Hénon: bifurcações flip por continuação numérica")
    for row in transitions:
        print(f"p={row['period']:>2}→{row['next_period']:<3} "
              f"a={row['a_flip']:.12f}  lambda_c={row['critical_real']:.9f} "
              f"lambda_2={row['secondary_real']:.3e} "
              f"erro_det={row['determinant_relative_error']:.2e}")
    for row in ratios:
        print(f"delta(p={row['from_period']},{row['middle_period']},"
              f"{row['to_period']})={row['delta_estimate']:.9f}")
    print(f"CSV gravados em {args.output_dir}")


if __name__ == "__main__":
    main()
