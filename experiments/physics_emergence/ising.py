"""Experimento de emergência: transição de fase no modelo de Ising 2D.

O modelo é adimensional: K = J/(k_B T). Não tenta derivar constantes
fundamentais; testa se comportamento macroscópico emerge de regras locais.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import numpy as np

K_CRITICAL_EXACT = 0.5 * math.log(1.0 + math.sqrt(2.0))


def _one_replica(
    size: int,
    coupling: float,
    burn_in: int,
    samples: int,
    sample_every: int,
    seed: int,
) -> dict[str, float]:
    rng = np.random.default_rng(seed)
    spins = rng.choice(np.array([-1, 1], dtype=np.int8), size=(size, size))
    rows, cols = np.indices((size, size))
    checkerboard = (rows + cols) % 2 == 0
    other_color = ~checkerboard
    acceptance = np.exp(-2.0 * coupling * np.array([0, 1, 2, 3, 4]))

    def sweep() -> None:
        for mask in (checkerboard, other_color):
            neighbors = (
                np.roll(spins, 1, axis=0)
                + np.roll(spins, -1, axis=0)
                + np.roll(spins, 1, axis=1)
                + np.roll(spins, -1, axis=1)
            )
            delta_energy = 2 * spins * neighbors
            favorable = delta_energy <= 0
            probability = acceptance[np.abs(neighbors)]
            flip = mask & (favorable | (rng.random((size, size)) < probability))
            spins[flip] *= -1

    def measure() -> tuple[float, float]:
        magnetization = float(np.mean(spins))
        neighbor_sum = (
            np.roll(spins, 1, axis=0)
            + np.roll(spins, -1, axis=0)
            + np.roll(spins, 1, axis=1)
            + np.roll(spins, -1, axis=1)
        )
        energy = -0.5 * float(np.mean(spins * neighbor_sum))
        return magnetization, energy

    for _ in range(burn_in):
        sweep()

    magnetizations = np.empty(samples, dtype=np.float64)
    energies = np.empty(samples, dtype=np.float64)
    for index in range(samples):
        for _ in range(sample_every):
            sweep()
        magnetizations[index], energies[index] = measure()

    abs_m = np.abs(magnetizations)
    mean_m = float(np.mean(magnetizations))
    mean_abs_m = float(np.mean(abs_m))
    mean_m2 = float(np.mean(magnetizations**2))
    mean_m4 = float(np.mean(magnetizations**4))
    mean_e = float(np.mean(energies))
    mean_e2 = float(np.mean(energies**2))
    binder = 1.0 - mean_m4 / (3.0 * mean_m2**2) if mean_m2 else 0.0
    n_sites = size**2

    return {
        "mean_abs_m": mean_abs_m,
        "chi_abs": n_sites * (mean_m2 - mean_abs_m**2),
        "chi_connected": n_sites * (mean_m2 - mean_m**2),
        "binder_U4": binder,
        "energy_per_spin": mean_e,
        "specific_heat_over_kB": coupling**2 * n_sites * (mean_e2 - mean_e**2),
    }


def simulate(
    size: int,
    coupling: float,
    burn_in: int,
    samples: int,
    seed: int,
    replicas: int = 4,
    sample_every: int = 4,
) -> dict[str, float | int]:
    """Executa réplicas independentes e agrega observáveis e erro entre réplicas.

    coupling é K = J/(k_B T), não uma temperatura dimensional. Cada varredura
    atualiza os dois sub-reticulados; medições são separadas por sample_every
    varreduras para reduzir (não eliminar) autocorrelação.
    """
    if size < 4 or size % 2:
        raise ValueError("size deve ser par e >= 4 para a atualização xadrez")
    if coupling <= 0 or burn_in < 0 or samples < 2:
        raise ValueError("coupling deve ser positivo; burn_in >= 0; samples >= 2")
    if replicas < 2 or sample_every < 1:
        raise ValueError("replicas deve ser >= 2 e sample_every >= 1")

    replica_results = [
        _one_replica(
            size=size,
            coupling=coupling,
            burn_in=burn_in,
            samples=samples,
            sample_every=sample_every,
            seed=seed + replica * 1_000_003,
        )
        for replica in range(replicas)
    ]
    keys = replica_results[0]
    result: dict[str, float | int] = {
        "size": size,
        "K": coupling,
        "replicas": replicas,
        "samples_per_replica": samples,
        "sample_every": sample_every,
    }
    for key in keys:
        values = np.array([replica[key] for replica in replica_results])
        result[key] = float(np.mean(values))
        result[f"{key}_se"] = float(np.std(values, ddof=1) / math.sqrt(replicas))
    return result


def run_sweep(args: argparse.Namespace) -> list[dict[str, float | int]]:
    couplings = np.linspace(args.k_min, args.k_max, args.k_steps)
    results = []
    for size in args.sizes:
        for index, coupling in enumerate(couplings):
            result = simulate(
                size=size,
                coupling=float(coupling),
                burn_in=args.burn_in,
                samples=args.samples,
                seed=args.seed + size * 1009 + index,
                replicas=args.replicas,
                sample_every=args.sample_every,
            )
            results.append(result)
            print(
                f"L={size:>3} K={coupling:.5f} "
                f"|m|={result['mean_abs_m']:.4f}±{result['mean_abs_m_se']:.4f} "
                f"chi_abs={result['chi_abs']:.3f} "
                f"U4={result['binder_U4']:.4f}±{result['binder_U4_se']:.4f} "
                f"C/kB={result['specific_heat_over_kB']:.3f}"
            )
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=[12, 16, 24, 32])
    parser.add_argument("--k-min", type=float, default=0.432)
    parser.add_argument("--k-max", type=float, default=0.450)
    parser.add_argument("--k-steps", type=int, default=7)
    parser.add_argument("--burn-in", type=int, default=800)
    parser.add_argument("--samples", type=int, default=500)
    parser.add_argument("--replicas", type=int, default=4)
    parser.add_argument("--sample-every", type=int, default=4)
    parser.add_argument("--seed", type=int, default=20261220)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()

    print("Modelo de Ising 2D — estudo de escala e transição de fase")
    print(f"K crítico exato (referência): {K_CRITICAL_EXACT:.10f}")
    print("Erros exibidos: erro-padrão entre réplicas independentes.")
    print("K = J/(k_B T); grandeza adimensional, não é a constante de Planck.")
    results = run_sweep(args)
    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        with args.csv.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(results[0]))
            writer.writeheader()
            writer.writerows(results)
        print(f"Resultados gravados em: {args.csv}")


if __name__ == "__main__":
    main()
