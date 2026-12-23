"""Fundamental Constants Engine v0.2: detector de universalidade de Feigenbaum.

O motor não recebe o valor de delta. Ele estima parâmetros superestáveis
por retorno do ponto crítico e calcula razões adimensionais entre intervalos.
"""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np

Map = Callable[[float, float], float]


@dataclass(frozen=True)
class MapDefinition:
    name: str
    function: Map
    lower: float
    upper: float
    first_superstable: float


def quadratic_map(x: float, r: float) -> float:
    return r * x * (1.0 - x)


def sine_map(x: float, r: float) -> float:
    return r * math.sin(math.pi * x)


def quartic_map(x: float, r: float) -> float:
    """Mapa com máximo crítico quarticamente plano em x=1/2."""
    return r * (1.0 - (2.0 * x - 1.0) ** 4)


MAPS = {
    "quadratic": MapDefinition("quadratic", quadratic_map, 2.0, 4.0, 2.0),
    "sine": MapDefinition("sine", sine_map, 0.5, 1.0, 0.5),
    "quartic": MapDefinition("quartic", quartic_map, 0.5, 1.0, 0.5),
}


def iterate(function: Map, x0: float, parameter: float, steps: int) -> float:
    x = x0
    for _ in range(steps):
        x = function(x, parameter)
    return x


def return_error(definition: MapDefinition, parameter: float, period: int) -> float:
    return iterate(definition.function, 0.5, parameter, period) - 0.5


def bisect_root(
    definition: MapDefinition,
    period: int,
    left: float,
    right: float,
    iterations: int = 60,
) -> float:
    f_left = return_error(definition, left, period)
    f_right = return_error(definition, right, period)
    if f_left == 0.0:
        return left
    if f_right == 0.0:
        return right
    if f_left * f_right > 0.0:
        raise ValueError("intervalo não contém uma mudança de sinal")
    for _ in range(iterations):
        middle = (left + right) / 2.0
        f_middle = return_error(definition, middle, period)
        if f_middle == 0.0:
            return middle
        if f_left * f_middle <= 0.0:
            right, f_right = middle, f_middle
        else:
            left, f_left = middle, f_middle
    return (left + right) / 2.0


def find_superstable_parameter(
    definition: MapDefinition,
    period: int,
    previous: float,
    scan_points: int = 50_000,
) -> float:
    """Localiza a primeira órbita superestável de período exato informado.

    O ponto crítico x=1/2 deve retornar a si mesmo após `period` iterações.
    Raízes de período divisor são descartadas verificando o meio-período.
    """
    if period < 2 or period & (period - 1):
        raise ValueError("period deve ser uma potência de dois >= 2")
    start = previous + (definition.upper - definition.lower) * 1e-8
    parameters = np.linspace(start, definition.upper, scan_points)
    left = float(parameters[0])
    f_left = return_error(definition, left, period)
    for candidate in parameters[1:]:
        right = float(candidate)
        f_right = return_error(definition, right, period)
        if f_left * f_right <= 0.0:
            midpoint = (left + right) / 2.0
            divisor_error = abs(return_error(definition, midpoint, period // 2))
            if divisor_error > 1e-8:
                return bisect_root(definition, period, left, right)
        left, f_left = right, f_right
    raise RuntimeError(
        f"não foi encontrada órbita superestável de período {period} "
        f"para o mapa {definition.name}"
    )


def analyze_map(
    definition: MapDefinition,
    doublings: int = 6,
    scan_points: int = 50_000,
) -> list[dict[str, float | int | str]]:
    if doublings < 2:
        raise ValueError("doublings deve ser >= 2 para calcular razões")
    parameters = [definition.first_superstable]
    for exponent in range(1, doublings + 1):
        period = 2**exponent
        parameters.append(
            find_superstable_parameter(
                definition, period, parameters[-1], scan_points
            )
        )

    rows: list[dict[str, float | int | str]] = []
    for index, parameter in enumerate(parameters):
        period = 2**index
        row: dict[str, float | int | str] = {
            "map": definition.name,
            "period": period,
            "parameter": parameter,
        }
        if index >= 2:
            previous_gap = parameters[index - 1] - parameters[index - 2]
            current_gap = parameter - parameters[index - 1]
            row["delta_ratio"] = previous_gap / current_gap
        else:
            row["delta_ratio"] = float("nan")
        rows.append(row)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--doublings", type=int, default=6)
    parser.add_argument("--scan-points", type=int, default=50_000)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()

    all_rows = []
    print("Fundamental Constants Engine v0.2")
    print("Alvo desconhecido pelo detector: nenhuma constante delta é usada.")
    for definition in MAPS.values():
        rows = analyze_map(definition, args.doublings, args.scan_points)
        all_rows.extend(rows)
        print(f"\nMapa: {definition.name}")
        for row in rows:
            ratio = row["delta_ratio"]
            ratio_text = "—" if math.isnan(float(ratio)) else f"{float(ratio):.10f}"
            print(
                f"período={int(row['period']):>3}  "
                f"r={float(row['parameter']):.12f}  "
                f"razão={ratio_text}"
            )

    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        with args.csv.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(all_rows[0]))
            writer.writeheader()
            writer.writerows(all_rows)
        print(f"\nDados gravados em {args.csv}")


if __name__ == "__main__":
    main()
