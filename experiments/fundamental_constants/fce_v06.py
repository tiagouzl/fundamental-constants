"""FCE v0.6: teste de universalidade sob deformações globais suaves aleatórias."""
from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

from experiments.fundamental_constants.fce_v01 import MapDefinition, return_error
from experiments.fundamental_constants.fce_v04 import discover_order


def smooth_envelope(y: float, coefficients: tuple[float, ...]) -> float:
    """Envelope positivo e não polinomial, com forma global controlada."""
    a, b, c, d, phase, frequency = coefficients
    modulation = (
        0.20
        + 0.055 * math.sin(frequency * y + phase)
        + 0.040 * math.cos((frequency + 1.7) * y - phase * 0.7)
        + 0.025 * math.tanh(a * y + b * y * y)
        + 0.020 * math.exp(-c * (y - d) ** 2)
    )
    # h=1 nas bordas e permanece positivo. Assim g(0)=g(1)=0
    # e o mapa conserva o intervalo [0,1].
    return math.exp(-(1.0 - y * y) * modulation)


def make_case(order: int, seed: int):
    """Retorna perfil sem metadados acessíveis ao detector e mapa de referência."""
    if order not in (2, 4, 6):
        raise ValueError("ordem deve ser 2, 4 ou 6")
    rng = np.random.default_rng(seed)
    coeff = (
        float(rng.uniform(-1.0, 1.0)),
        float(rng.uniform(-0.5, 0.8)),
        float(rng.uniform(0.5, 2.5)),
        float(rng.uniform(-0.5, 0.5)),
        float(rng.uniform(-math.pi, math.pi)),
        float(rng.uniform(2.0, 5.0)),
    )

    def profile(x: float) -> float:
        y = 2.0 * x - 1.0
        q = 1.0 - math.cos(math.pi * y / 2.0)
        return 1.0 - (q ** (order / 2.0)) * smooth_envelope(y, coeff)

    def dynamic_map(x: float, r: float) -> float:
        return r * profile(x)

    name = f"random_smooth_order{order}_seed{seed}"
    definition = MapDefinition(name, dynamic_map, 0.5, 1.0, 0.5)
    return profile, definition



def _bisect(function, left: float, right: float, iterations: int = 64) -> float:
    fl = function(left)
    fr = function(right)
    if fl == 0.0:
        return left
    if fr == 0.0:
        return right
    if fl * fr > 0.0:
        raise ValueError("intervalo sem mudança de sinal")
    for _ in range(iterations):
        middle = (left + right) / 2.0
        fm = function(middle)
        if fm == 0.0:
            return middle
        if fl * fm <= 0.0:
            right, fr = middle, fm
        else:
            left, fl = middle, fm
    return (left + right) / 2.0


def _find_exact_superstable(definition: MapDefinition, period: int,
                            previous: float, scan_points: int) -> float:
    """Busca raiz e só então rejeita períodos divisores (correção independente)."""
    start = previous + (definition.upper - definition.lower) * 1e-8
    parameters = np.linspace(start, definition.upper, scan_points)
    fn = lambda r: return_error(definition, float(r), period)
    left = float(parameters[0])
    f_left = fn(left)
    for candidate in parameters[1:]:
        right = float(candidate)
        f_right = fn(right)
        if f_left * f_right <= 0.0:
            root = _bisect(fn, left, right)
            divisor = abs(return_error(definition, root, period // 2))
            if divisor > 1e-7:
                return root
        left, f_left = right, f_right
    raise RuntimeError(
        f"sem órbita superestável exata de período {period} para {definition.name}"
    )


def _analyze_corrected(definition: MapDefinition, doublings: int,
                       scan_points: int) -> list[dict[str, float | int | str]]:
    parameters = [definition.first_superstable]
    for exponent in range(1, doublings + 1):
        parameters.append(_find_exact_superstable(
            definition, 2 ** exponent, parameters[-1], scan_points
        ))
    rows = []
    for index, parameter in enumerate(parameters):
        ratio = float("nan")
        if index >= 2:
            ratio = ((parameters[index - 1] - parameters[index - 2]) /
                     (parameter - parameters[index - 1]))
        rows.append({"period": 2 ** index, "parameter": parameter,
                     "delta_ratio": ratio})
    return rows


def run_ensemble(
    seeds: int = 5,
    first_seed: int = 100,
    doublings: int = 6,
    scan_points: int = 20_000,
    grid_size: int = 4001,
) -> tuple[list[dict[str, float | int | str]], list[dict[str, float | int]], list[dict[str, float | int]]]:
    rows: list[dict[str, float | int | str]] = []
    grouped: dict[int, list[float]] = defaultdict(list)
    by_level: dict[tuple[int, int], list[float]] = defaultdict(list)
    for order in (2, 4, 6):
        for offset in range(seeds):
            seed = first_seed + offset
            profile, definition = make_case(order, seed)
            shape_x = np.linspace(0.0, 1.0, 4001)
            shape_y = np.asarray([profile(float(x)) for x in shape_x])
            if (np.any(np.diff(shape_y[:2001]) < -1e-10)
                    or np.any(np.diff(shape_y[2000:]) > 1e-10)):
                raise ValueError(f"perfil não unimodal: {definition.name}")
            discovery = discover_order(profile, domain=(0.0, 1.0), grid_size=grid_size)
            dynamic = _analyze_corrected(definition, doublings=doublings, scan_points=scan_points)
            ratios = [
                float(row["delta_ratio"])
                for row in dynamic
                if math.isfinite(float(row["delta_ratio"]))
            ]
            last_ratio = ratios[-1]
            grouped[order].append(last_ratio)
            ratio_levels = {
                int(row["period"]): float(row["delta_ratio"])
                for row in dynamic if math.isfinite(float(row["delta_ratio"]))
            }
            for period, ratio in ratio_levels.items():
                by_level[(order, period)].append(ratio)
            rows.append({
                "case": definition.name,
                "expected_order": order,
                "predicted_order": discovery.classified_order,
                "estimated_order": discovery.estimated_order,
                "critical_point": discovery.critical_point,
                "fit_r_squared": discovery.fit_r_squared,
                "last_dynamic_ratio": last_ratio,
                "dynamic_ratio_spread": max(ratios) - min(ratios),
                **{f"ratio_period_{period}": ratio for period, ratio in ratio_levels.items()},
                "status": "classified" if discovery.classified_order == order else "misclassified",
            })

    summary = []
    for order, values in sorted(grouped.items()):
        array = np.asarray(values, dtype=float)
        summary.append({
            "order": order,
            "cases": len(values),
            "mean_last_ratio": float(np.mean(array)),
            "std_last_ratio": float(np.std(array, ddof=1)) if len(array) > 1 else 0.0,
            "min_last_ratio": float(np.min(array)),
            "max_last_ratio": float(np.max(array)),
            "relative_spread": float((np.max(array) - np.min(array)) / abs(np.mean(array))),
        })
    convergence = []
    for (order, period), values in sorted(by_level.items()):
        array = np.asarray(values, dtype=float)
        mean = float(np.mean(array))
        std = float(np.std(array, ddof=1)) if len(array) > 1 else 0.0
        convergence.append({
            "order": order,
            "period": period,
            "cases": len(values),
            "mean_ratio": mean,
            "std_ratio": std,
            "coefficient_of_variation": std / abs(mean) if mean else float("inf"),
            "min_ratio": float(np.min(array)),
            "max_ratio": float(np.max(array)),
        })
    return rows, summary, convergence


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seeds", type=int, default=5)
    parser.add_argument("--first-seed", type=int, default=100)
    parser.add_argument("--doublings", type=int, default=6)
    parser.add_argument("--scan-points", type=int, default=20_000)
    parser.add_argument("--grid-size", type=int, default=4001)
    parser.add_argument("--output-dir", type=Path, default=Path("experiments/fundamental_constants"))
    args = parser.parse_args()
    rows, summary, convergence = run_ensemble(args.seeds, args.first_seed, args.doublings, args.scan_points, args.grid_size)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for filename, data in (("results_ensemble_v06.csv", rows), ("summary_ensemble_v06.csv", summary),
                           ("convergence_ensemble_v06.csv", convergence)):
        with (args.output_dir / filename).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
    print("FCE v0.6 — ensemble de deformações suaves")
    for item in summary:
        print(
            f"ordem={item['order']}: n={item['cases']}, "
            f"média={item['mean_last_ratio']:.8f}, "
            f"desvio={item['std_last_ratio']:.8f}, "
            f"intervalo=[{item['min_last_ratio']:.8f}, {item['max_last_ratio']:.8f}], "
            f"dispersão relativa={item['relative_spread']:.3%}"
        )
    correct = sum(row["status"] == "classified" for row in rows)
    print(f"\nClassificações corretas: {correct}/{len(rows)}")
    print("Convergência entre perfis por nível de período:")
    for item in convergence:
        print(
            f"  ordem={item['order']} período={item['period']}: "
            f"média={item['mean_ratio']:.8f}, CV={item['coefficient_of_variation']:.3%}"
        )
    print(f"Resultados: {args.output_dir}/results_ensemble_v06.csv")
    print(f"Resumo: {args.output_dir}/summary_ensemble_v06.csv")
    print(f"Convergência: {args.output_dir}/convergence_ensemble_v06.csv")


if __name__ == "__main__":
    main()
