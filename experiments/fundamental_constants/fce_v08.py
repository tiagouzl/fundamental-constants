"""FCE v0.8: cascata de duplicação em mapas logísticos heterogêneos e assimétricos."""
from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class CoupledCase:
    name: str
    fixed_parameter: float
    forward_coupling: float
    reverse_coupling: float


CASES = (
    CoupledCase("heterogeneous_weak", 3.2, 0.03, 0.01),
    CoupledCase("heterogeneous_medium", 3.2, 0.05, 0.02),
    CoupledCase("heterogeneous_shifted", 3.15, 0.03, 0.01),
)


def step(x: float, y: float, parameter: float, case: CoupledCase) -> tuple[float, float]:
    """Dois mapas logísticos distintos com acoplamento difusivo direcionado."""
    fx = parameter * x * (1.0 - x)
    fy = case.fixed_parameter * y * (1.0 - y)
    return (
        (1.0 - case.forward_coupling) * fx + case.forward_coupling * fy,
        case.reverse_coupling * fx + (1.0 - case.reverse_coupling) * fy,
    )


def _classify_scalar(parameter: float, case: CoupledCase, burn: int = 20_000,
                     tolerance: float = 1e-8) -> int:
    x, y = 0.231, 0.719
    for _ in range(burn):
        x, y = step(x, y, parameter, case)
    orbit = np.empty((64, 2), dtype=float)
    for index in range(len(orbit)):
        x, y = step(x, y, parameter, case)
        orbit[index] = (x, y)
    for period in (2, 4, 8, 16, 32):
        if float(np.max(np.abs(orbit[period:] - orbit[:-period]))) < tolerance:
            return period
    return 0


def _scan_periods(case: CoupledCase, lower: float, upper: float,
                  points: int = 1601, burn: int = 20_000) -> tuple[np.ndarray, np.ndarray]:
    """Varredura vetorizada para localizar janelas periódicas e transições."""
    parameters = np.linspace(lower, upper, points)
    x = np.full(points, 0.231, dtype=float)
    y = np.full(points, 0.719, dtype=float)
    for _ in range(burn):
        fx = parameters * x * (1.0 - x)
        fy = case.fixed_parameter * y * (1.0 - y)
        x, y = ((1.0 - case.forward_coupling) * fx + case.forward_coupling * fy,
                case.reverse_coupling * fx + (1.0 - case.reverse_coupling) * fy)
    orbit = np.empty((64, points, 2), dtype=float)
    for index in range(64):
        fx = parameters * x * (1.0 - x)
        fy = case.fixed_parameter * y * (1.0 - y)
        x, y = ((1.0 - case.forward_coupling) * fx + case.forward_coupling * fy,
                case.reverse_coupling * fx + (1.0 - case.reverse_coupling) * fy)
        orbit[index, :, 0] = x
        orbit[index, :, 1] = y
    labels = np.zeros(points, dtype=int)
    for period in (2, 4, 8, 16, 32):
        residual = np.max(np.abs(orbit[period:] - orbit[:-period]), axis=(0, 2))
        labels[(labels == 0) & (residual < 1e-8)] = period
    return parameters, labels


def _transition_bracket(parameters: np.ndarray, labels: np.ndarray,
                        period: int) -> tuple[float, float]:
    candidates = np.flatnonzero((labels[:-1] == period) & (labels[1:] == 2 * period))
    if not len(candidates):
        raise RuntimeError(f"transição {period}->{2 * period} não localizada na varredura")
    index = int(candidates[0])
    return float(parameters[index]), float(parameters[index + 1])


def _refine_transition(left: float, right: float, period: int,
                       case: CoupledCase, iterations: int = 28) -> float:
    """Refina a perda de estabilidade do ciclo p em favor do ciclo 2p."""
    if _classify_scalar(left, case) != period or _classify_scalar(right, case) != 2 * period:
        raise RuntimeError(f"colchete não confirma a transição {period}->{2 * period}")
    for _ in range(iterations):
        middle = (left + right) / 2.0
        observed = _classify_scalar(middle, case)
        if observed == period:
            left = middle
        else:
            # Na faixa crítica o transiente pode não convergir dentro do limite;
            # ela é atribuída ao lado 2p, mantendo o colchete conservador.
            right = middle
    return (left + right) / 2.0


def analyze_case(case: CoupledCase, lower: float = 2.8, upper: float = 3.65,
                 scan_points: int = 1601) -> tuple[list[dict], list[dict]]:
    parameters, labels = _scan_periods(case, lower, upper, scan_points)
    roots: list[tuple[int, float, float]] = []
    for period in (2, 4, 8):
        bracket = _transition_bracket(parameters, labels, period)
        root = _refine_transition(*bracket, period, case)
        roots.append((period, root, bracket[1] - bracket[0]))

    transitions = []
    for period, root, bracket_width in roots:
        transitions.append({
            "case": case.name,
            "fixed_parameter": case.fixed_parameter,
            "forward_coupling": case.forward_coupling,
            "reverse_coupling": case.reverse_coupling,
            "from_period": period,
            "to_period": 2 * period,
            "transition_parameter": root,
            "initial_bracket_width": bracket_width,
        })
    intervals = [roots[index + 1][1] - roots[index][1] for index in range(2)]
    ratios = [{
        "case": case.name,
        "ratio_level": index + 1,
        "delta_estimate": intervals[index] / intervals[index + 1],
        "earlier_interval": intervals[index],
        "later_interval": intervals[index + 1],
    } for index in range(len(intervals) - 1)]
    return transitions, ratios



def floquet_multipliers(parameter: float, period: int, case: CoupledCase,
                        burn: int = 100_000) -> tuple[float, float]:
    """Multiplicadores do ciclo periódico via produto dos Jacobianos locais."""
    x, y = 0.231, 0.719
    for _ in range(burn):
        x, y = step(x, y, parameter, case)
    orbit = []
    for _ in range(period):
        orbit.append((x, y))
        x, y = step(x, y, parameter, case)
    monodromy = np.eye(2)
    for x, y in orbit:
        dx = parameter * (1.0 - 2.0 * x)
        dy = case.fixed_parameter * (1.0 - 2.0 * y)
        jacobian = np.asarray([
            [(1.0 - case.forward_coupling) * dx, case.forward_coupling * dy],
            [case.reverse_coupling * dx, (1.0 - case.reverse_coupling) * dy],
        ])
        monodromy = jacobian @ monodromy
    eigenvalues = np.linalg.eigvals(monodromy)
    ordered = sorted((complex(value) for value in eigenvalues),
                     key=lambda value: abs(value), reverse=True)
    return float(ordered[0].real), abs(ordered[1])


def run_experiment(scan_points: int = 1601) -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    transitions: list[dict] = []
    ratios: list[dict] = []
    stability: list[dict] = []
    for case in CASES:
        case_transitions, case_ratios = analyze_case(case, scan_points=scan_points)
        transitions.extend(case_transitions)
        ratios.extend(case_ratios)
        for row in case_transitions:
            period = int(row["from_period"])
            probe = float(row["transition_parameter"]) - 1e-4
            critical, secondary = floquet_multipliers(probe, period, case)
            stability.append({
                "case": case.name, "period": period, "probe_parameter": probe,
                "critical_multiplier": critical,
                "secondary_multiplier_abs": secondary,
            })
    values = np.asarray([row["delta_estimate"] for row in ratios], dtype=float)
    summary = [{
        "cases": len(values),
        "mean_delta_estimate": float(np.mean(values)),
        "std_delta_estimate": float(np.std(values, ddof=1)),
        "min_delta_estimate": float(np.min(values)),
        "max_delta_estimate": float(np.max(values)),
        "relative_spread": float((np.max(values) - np.min(values)) / np.mean(values)),
    }]
    return transitions, ratios, summary, stability


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan-points", type=int, default=1601)
    parser.add_argument("--output-dir", type=Path, default=Path("experiments/fundamental_constants"))
    args = parser.parse_args()
    transitions, ratio_rows, summary_rows, stability_rows = run_experiment(args.scan_points)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for filename, rows in (("transitions_v08.csv", transitions),
                           ("ratios_v08.csv", ratio_rows),
                           ("summary_v08.csv", summary_rows),
                           ("floquet_v08.csv", stability_rows)):
        with (args.output_dir / filename).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    print("FCE v0.8 — mapas heterogêneos e acoplamento assimétrico")
    for row in transitions:
        print(f"{row['case']} {row['from_period']}→{row['to_period']}: "
              f"r={row['transition_parameter']:.10f}")
    estimates = [row for row in ratio_rows if "delta_estimate" in row]
    for row in estimates:
        print(f"{row['case']} δ_estimada={row['delta_estimate']:.8f}")
    for row in stability_rows:
        print(f"{row['case']} p={row['period']}: lambda crítico="
              f"{row['critical_multiplier']:.6f}; "
              f"|lambda secundário|={row['secondary_multiplier_abs']:.6f}")
    summary = summary_rows[0]
    print(f"média={summary['mean_delta_estimate']:.8f}; "
          f"dispersão relativa={summary['relative_spread']:.3%}")
    print(f"Resultados: {args.output_dir}/transitions_v08.csv, ratios_v08.csv e summary_v08.csv e floquet_v08.csv")


if __name__ == "__main__":
    main()
