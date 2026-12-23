"""FCE v0.3: classificação local da ordem crítica e controles de robustez.

A classificação usa apenas amostras locais da forma do mapa, sem calcular
órbitas nem consultar constantes de universalidade. A segunda etapa compara
razões dinâmicas em famílias com diferentes ordens críticas.
"""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from experiments.fundamental_constants.fce_v01 import (
    MapDefinition,
    analyze_map,
)


@dataclass(frozen=True)
class CriticalFamily:
    order: int
    perturbation: float = 0.0

    def __call__(self, x: float, parameter: float) -> float:
        y = 2.0 * x - 1.0
        return parameter * (1.0 - y**self.order + self.perturbation * y ** (self.order + 2))


def estimate_critical_order(
    function: CriticalFamily,
    radii: np.ndarray | None = None,
    relative_noise: float = 0.0,
    seed: int = 1729,
) -> float:
    """Estima a ordem local via inclinação log-log do déficit simétrico.

    Usa avaliações em ambos os lados do máximo. Ruído é aplicado às
    observações do valor do mapa, não à dinâmica iterada.
    """
    if radii is None:
        # Com ruído, exclui escalas em que o déficit crítico fica abaixo do piso
        # de observação; isso é particularmente importante para máximos de ordem alta.
        lower_radius = 0.02 if relative_noise >= 1e-10 else 0.003
        radii = np.geomspace(lower_radius, 0.08, 28)
    if np.any(radii <= 0) or relative_noise < 0:
        raise ValueError("radii devem ser positivos e ruído não negativo")

    rng = np.random.default_rng(seed)
    center = function(0.5, 1.0)
    offsets: list[float] = []
    deficits: list[float] = []
    for radius in radii:
        left = function(0.5 - float(radius), 1.0)
        right = function(0.5 + float(radius), 1.0)
        if relative_noise:
            sigma = relative_noise * center
            left += float(rng.normal(0.0, sigma))
            right += float(rng.normal(0.0, sigma))
        # Média simétrica reduz termos ímpares e ruído independente.
        deficit = center - (left + right) / 2.0
        if deficit > 0:
            offsets.append(math.log(2.0 * float(radius)))
            deficits.append(math.log(deficit / center))
    if len(offsets) < 6:
        raise ValueError("pontos locais insuficientes acima do piso de ruído")
    slope, _ = np.polyfit(np.asarray(offsets), np.asarray(deficits), 1)
    return float(slope)


def classify_critical_order(estimate: float, candidates: tuple[int, ...] = (2, 4, 6, 8)) -> int:
    if not math.isfinite(estimate):
        raise ValueError("estimativa deve ser finita")
    return min(candidates, key=lambda order: abs(order - estimate))


def make_definition(order: int, perturbation: float = 0.0) -> MapDefinition:
    family = CriticalFamily(order=order, perturbation=perturbation)
    return MapDefinition(
        name=f"order_{order}_eps_{perturbation:g}",
        function=family,
        lower=0.5,
        upper=1.0,
        first_superstable=0.5,
    )


def run_local_classification(relative_noise: float = 0.0) -> list[dict[str, float | int | str]]:
    rows = []
    for order in (2, 4, 6):
        for perturbation in (0.0, 0.12):
            family = CriticalFamily(order, perturbation)
            estimate = estimate_critical_order(family, relative_noise=relative_noise)
            rows.append({
                "order_actual": order,
                "perturbation": perturbation,
                "relative_observation_noise": relative_noise,
                "estimated_order": estimate,
                "classified_order": classify_critical_order(estimate),
                "correct": classify_critical_order(estimate) == order,
            })
    return rows


def run_dynamical_comparison(doublings: int = 6, scan_points: int = 30_000):
    rows = []
    for order in (2, 4, 6):
        for perturbation in (0.0, 0.12):
            definition = make_definition(order, perturbation)
            rows.extend(analyze_map(definition, doublings, scan_points))
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--noise", type=float, default=0.0, help="ruído relativo nas observações locais")
    parser.add_argument("--doublings", type=int, default=6)
    parser.add_argument("--scan-points", type=int, default=30_000)
    parser.add_argument("--output-dir", type=Path, default=Path("experiments/fundamental_constants"))
    parser.add_argument("--local-only", action="store_true")
    args = parser.parse_args()

    local = run_local_classification(args.noise)
    print("FCE v0.3 — classificação local, sem constantes de referência")
    for row in local:
        print(
            f"ordem real={row['order_actual']} perturbação={row['perturbation']:.2f} "
            f"estimada={row['estimated_order']:.4f} classe={row['classified_order']} "
            f"correta={row['correct']}"
        )
    write_csv(args.output_dir / "results_local_classification_v03.csv", local)

    if not args.local_only:
        dynamic = run_dynamical_comparison(args.doublings, args.scan_points)
        write_csv(args.output_dir / "results_dynamics_v03.csv", dynamic)
        print("\nRazões dinâmicas finais:")
        for order in (2, 4, 6):
            for perturbation in (0.0, 0.12):
                name = f"order_{order}_eps_{perturbation:g}"
                selected = [row for row in dynamic if row["map"] == name]
                print(f"ordem {order}, epsilon={perturbation:.2f}: {selected[-1]['delta_ratio']:.10f}")


if __name__ == "__main__":
    main()
