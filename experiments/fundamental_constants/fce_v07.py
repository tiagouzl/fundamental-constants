"""FCE v0.7: cascata de duplicação em mapas acoplados com direção transversal."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import numpy as np

from experiments.fundamental_constants.fce_v01 import MapDefinition
from experiments.fundamental_constants.fce_v06 import _analyze_corrected


def logistic(x: float, r: float) -> float:
    return r * x * (1.0 - x)


def coupled_step(x: float, y: float, r: float, coupling: float) -> tuple[float, float]:
    """Dois mapas logísticos idênticos, acoplados por difusão simétrica."""
    fx, fy = logistic(x, r), logistic(y, r)
    return ((1.0 - coupling) * fx + coupling * fy,
            coupling * fx + (1.0 - coupling) * fy)


def simulate(r: float, coupling: float, initial: tuple[float, float],
             steps: int) -> tuple[float, float]:
    x, y = initial
    for _ in range(steps):
        x, y = coupled_step(x, y, r, coupling)
    return x, y


def _period_orbit(r: float, period: int, burn: int = 30_000) -> np.ndarray:
    x = 0.123456789
    for _ in range(burn):
        x = logistic(x, r)
    orbit = []
    for _ in range(period):
        orbit.append(x)
        x = logistic(x, r)
    return np.asarray(orbit, dtype=float)


def _period_multiplier(orbit: np.ndarray, r: float) -> float:
    return float(np.prod(r * (1.0 - 2.0 * orbit)))


def run_experiment(doublings: int = 6, scan_points: int = 20_000,
                   couplings: tuple[float, ...] = (0.05, 0.2, 0.45)) -> tuple[list[dict], list[dict]]:
    definition = MapDefinition("logistic_diagonal", logistic, 2.0, 4.0, 2.0)
    cascade = _analyze_corrected(definition, doublings=doublings, scan_points=scan_points)
    parameters = [float(row["parameter"]) for row in cascade]
    rows: list[dict] = []
    transverse: list[dict] = []

    for index, row in enumerate(cascade):
        period = int(row["period"])
        ratio = float(row["delta_ratio"])
        for coupling in couplings:
            # A point on the diagonal must reproduce the scalar logistic map.
            x, y = 0.314159, 0.314159
            for _ in range(80):
                x, y = coupled_step(x, y, parameters[index], coupling)
            scalar = 0.314159
            for _ in range(80):
                scalar = logistic(scalar, parameters[index])
            diagonal_error = max(abs(x - scalar), abs(y - scalar))
            rows.append({"period": period, "coupling": coupling,
                         "parameter": parameters[index], "delta_ratio": ratio,
                         "diagonal_error": diagonal_error})

        if 2 <= index < len(parameters) - 1:
            # Avalia a estabilidade da órbita de período p dentro da janela
            # entre sua superestável e a superestável seguinte (período 2p).
            probe_r = (parameters[index] + parameters[index + 1]) / 2.0
            orbit = _period_orbit(probe_r, period)
            longitudinal = _period_multiplier(orbit, probe_r)
            for coupling in couplings:
                transverse_multiplier = ((1.0 - 2.0 * coupling) ** period) * longitudinal
                transverse.append({
                    "period": period, "coupling": coupling, "probe_parameter": probe_r,
                    "longitudinal_multiplier": longitudinal,
                    "transverse_multiplier": transverse_multiplier,
                    "transverse_stable": abs(transverse_multiplier) < 1.0,
                })

    return rows, transverse


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--doublings", type=int, default=6)
    parser.add_argument("--scan-points", type=int, default=20_000)
    parser.add_argument("--output-dir", type=Path,
                        default=Path("experiments/fundamental_constants"))
    args = parser.parse_args()
    rows, transverse = run_experiment(args.doublings, args.scan_points)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, data in (("results_coupled_v07.csv", rows),
                       ("transverse_stability_v07.csv", transverse)):
        with (args.output_dir / name).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
    print("FCE v0.7 — mapas logísticos acoplados")
    for coupling in (0.05, 0.2, 0.45):
        errors = [r["diagonal_error"] for r in rows if r["coupling"] == coupling]
        stable = [r for r in transverse if r["coupling"] == coupling]
        print(f"acoplamento={coupling:.2f}: erro diagonal máximo={max(errors):.3e}; "
              f"estabilidade transversal={sum(r['transverse_stable'] for r in stable)}/{len(stable)}")
    print(f"Resultados: {args.output_dir}/results_coupled_v07.csv")
    print(f"Estabilidade: {args.output_dir}/transverse_stability_v07.csv")


if __name__ == "__main__":
    main()
