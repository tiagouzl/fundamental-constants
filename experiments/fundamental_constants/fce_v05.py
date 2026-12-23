"""FCE v0.5: previsão cega de classe a partir de perfis transcendentes."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from experiments.fundamental_constants.fce_v01 import MapDefinition, analyze_map
from experiments.fundamental_constants.fce_v04 import Discovery, discover_order


def transcendental_profile(x: float, order: int, asymmetry: float = 0.0) -> float:
    """Perfil unimodal transcendente com déficit local de ordem par escolhida.

    q=1-cos(pi*(2x-1)/2) ~ C*(x-1/2)^2; q**(order/2)
    produz déficit local de ordem 'order'. A assimetria multiplica o
    déficit por fator suave e positivo, sem alterar seu termo dominante.
    """
    if order not in (2, 4, 6):
        raise ValueError("ordem suportada: 2, 4 ou 6")
    y = 2.0 * x - 1.0
    q = 1.0 - math.cos(math.pi * y / 2.0)
    modulation = 1.0 + asymmetry * y
    return 1.0 - (q ** (order / 2.0)) * modulation


def make_profile(order: int, asymmetry: float = 0.0):
    """Entrega ao detector somente uma função escalar, sem metadados."""
    return lambda x: transcendental_profile(x, order, asymmetry)


def make_map(order: int, asymmetry: float = 0.0) -> MapDefinition:
    def function(x: float, r: float) -> float:
        return r * transcendental_profile(x, order, asymmetry)

    suffix = "symmetric" if asymmetry == 0 else f"asym_{asymmetry:g}"
    return MapDefinition(
        name=f"transcendental_order{order}_{suffix}",
        function=function,
        lower=0.5,
        upper=1.0,
        first_superstable=0.5,
    )


def run_blind_experiment(
    doublings: int = 6,
    scan_points: int = 30_000,
    grid_size: int = 4001,
) -> list[dict[str, float | int | str]]:
    rows = []
    # O detector recebe apenas a função e domínio. A ordem só é usada
    # posteriormente para construir o sistema dinâmico independente.
    for order in (2, 4, 6):
        for asymmetry in (0.0, 0.18):
            profile = make_profile(order, asymmetry)
            discovery: Discovery = discover_order(
                profile, domain=(0.0, 1.0), grid_size=grid_size
            )
            definition = make_map(order, asymmetry)
            dynamic = analyze_map(
                definition, doublings=doublings, scan_points=scan_points
            )
            finite_ratios = [
                float(item["delta_ratio"])
                for item in dynamic
                if math.isfinite(float(item["delta_ratio"]))
            ]
            rows.append({
                "case": definition.name,
                "predicted_order": discovery.classified_order,
                "estimated_order": discovery.estimated_order,
                "critical_point": discovery.critical_point,
                "fit_r_squared": discovery.fit_r_squared,
                "dynamic_ratio_last": finite_ratios[-1],
                "dynamic_ratio_count": len(finite_ratios),
                "status": "prediction_matches_constructed_family"
                if discovery.classified_order == order else "prediction_mismatch",
            })
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--doublings", type=int, default=6)
    parser.add_argument("--scan-points", type=int, default=30_000)
    parser.add_argument("--grid-size", type=int, default=4001)
    parser.add_argument(
        "--output", type=Path,
        default=Path("experiments/fundamental_constants/results_blind_v05.csv"),
    )
    args = parser.parse_args()
    rows = run_blind_experiment(args.doublings, args.scan_points, args.grid_size)
    for row in rows:
        print(
            f"{row['case']}: previsão={row['predicted_order']}, "
            f"ordem_estimada={row['estimated_order']:.4f}, "
            f"x*={row['critical_point']:.6f}, "
            f"R²={row['fit_r_squared']:.6f}, "
            f"última_razão_dinâmica={row['dynamic_ratio_last']:.8f}, "
            f"{row['status']}"
        )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"\nResultados gravados em {args.output}")


if __name__ == "__main__":
    main()
