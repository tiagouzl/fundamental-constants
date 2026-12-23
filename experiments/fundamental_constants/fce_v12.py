"""FCE v1.2: pseudo-arclength e Floquet em precisão estendida para Hénon."""
from __future__ import annotations

import argparse
import csv
from functools import partial
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v09 import iterate, periodic_orbit, solve_flip
from experiments.fundamental_constants.fce_v10 import solve_flip_for_b

B_VALUES = (0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40)
PERIODS = (16, 32, 64, 128)
ANCHOR_B = 0.30
MP_DPS = 70


def residual_mp(q: np.ndarray, period: int) -> np.ndarray:
    """Fechamento e flip; o produto de Floquet é acumulado em precisão estendida."""
    with mp.workdps(MP_DPS):
        x, y, a, b = (mp.mpf(float(value)) for value in q)
        xx, yy = x, y
        m00, m01, m10, m11 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
        for _ in range(period):
            j00 = -2 * a * xx
            n00, n01 = j00 * m00 + m10, j00 * m01 + m11
            n10, n11 = b * m00, b * m01
            m00, m01, m10, m11 = n00, n01, n10, n11
            xx, yy = 1 - a * xx * xx + yy, b * xx
        return np.asarray((float(xx - x), float(yy - y),
                           float(m00 + m11 + (-b) ** period + 1)), dtype=float)


def fixed_b_residual(z: np.ndarray, period: int, b: float) -> np.ndarray:
    return residual_mp(np.asarray((z[0], z[1], z[2], b)), period)


def augmented_residual(z: np.ndarray, period: int, predictor: np.ndarray,
                       tangent: np.ndarray) -> np.ndarray:
    return np.r_[residual_mp(z, period), np.dot(z - predictor, tangent)]


def jacobian_fd(q: np.ndarray, period: int, step: float = 2e-6) -> np.ndarray:
    eye = np.eye(4)
    return np.column_stack([
        (residual_mp(q + step * eye[i], period) -
         residual_mp(q - step * eye[i], period)) / (2 * step)
        for i in range(4)
    ])


def tangent_at(q: np.ndarray, period: int, previous: np.ndarray | None = None,
               direction: int = 1) -> np.ndarray:
    _, _, vh = np.linalg.svd(jacobian_fd(q, period), full_matrices=True)
    tangent = vh[-1]
    if previous is not None:
        if np.dot(tangent, previous) < 0:
            tangent = -tangent
    elif tangent[3] * direction < 0:
        tangent = -tangent
    return tangent / np.linalg.norm(tangent)


def anchor_for(period: int) -> np.ndarray:
    if period in (16, 32):
        row = solve_flip_for_b(period, ANCHOR_B)
    elif period == 64:
        row = solve_flip(64, ANCHOR_B, seed_parameter=1.0578)
    elif period == 128:
        seed = 1.058005
        cycle = periodic_orbit(seed, ANCHOR_B, 128, burn=250_000)
        guess = np.asarray((cycle[0, 0], cycle[0, 1], seed + 1e-5))
        solution = root(fixed_b_residual, guess, args=(128, ANCHOR_B), method="hybr",
                        options={"xtol": 1e-10, "maxfev": 20_000})
        residual = float(np.linalg.norm(fixed_b_residual(solution.x, 128, ANCHOR_B)))
        if not solution.success or residual > 2e-8:
            raise RuntimeError(f"não foi possível obter âncora p=128: resíduo={residual:.3g}")
        start = np.asarray(solution.x[:2], dtype=float)
        divisor_errors = [float(np.linalg.norm(iterate(start, float(solution.x[2]),
            ANCHOR_B, d) - start)) for d in range(1, 128) if 128 % d == 0]
        if not all(error > 1e-6 for error in divisor_errors):
            raise RuntimeError("a âncora p=128 não possui período mínimo verificado")
        row = {"x0": float(solution.x[0]), "y0": float(solution.x[1]),
               "a_flip": float(solution.x[2])}
    else:
        raise ValueError("esta versão acompanha p=16, p=32, p=64 e p=128")
    return np.asarray((row["x0"], row["y0"], row["a_flip"], ANCHOR_B), dtype=float)


def continue_branch(period: int, direction: int, targets: tuple[float, ...] = B_VALUES,
                    step_size: float = 0.001) -> list[dict]:
    """Segue a curva solução no espaço (x,y,a,b) por pseudo-arclength."""
    q = anchor_for(period)
    tangent = tangent_at(q, period, direction=direction)
    targets_side = sorted((b for b in targets if (b - ANCHOR_B) * direction > 0),
                          reverse=direction < 0)
    found: list[dict] = []
    ds = step_size
    for target in targets_side:
        accepted_steps = 0
        while (target - q[3]) * direction > 1e-10:
            accepted_steps += 1
            if accepted_steps > 20_000:
                raise RuntimeError(f"limite de passos excedido p={period}, alvo b={target}")
            tangent = tangent_at(q, period, previous=tangent)
            predictor = q + ds * tangent

            augmented = partial(augmented_residual, period=period,
                                predictor=predictor.copy(), tangent=tangent.copy())
            solution = root(augmented, predictor, method="hybr",
                            options={"xtol": 1e-10, "maxfev": 10000})
            error = float(np.linalg.norm(augmented(solution.x)))
            if not solution.success or error > 2e-8 or not np.all(np.isfinite(solution.x)):
                ds *= 0.5
                if ds < 1e-6:
                    raise RuntimeError(f"pseudo-arclength falhou p={period}, b~{q[3]:.8f}, erro={error:.3g}")
                continue
            new_q = np.asarray(solution.x, dtype=float)
            new_tangent = tangent_at(new_q, period, previous=tangent)
            q, tangent = new_q, new_tangent
            ds = min(step_size, ds * 1.15)
            if (target - q[3]) * direction <= 0:
                break

        # Corrige exatamente no b publicado, usando o ponto da curva como semente.
        corrected = root(fixed_b_residual, q[:3], args=(period, target), method="hybr",
                         options={"xtol": 1e-10, "maxfev": 15000})
        candidate = np.r_[corrected.x, target]
        residual = float(np.linalg.norm(residual_mp(candidate, period)))
        if not corrected.success or residual > 2e-8:
            # Levenberg-Marquardt pode ser mais estável quando a Jacobiana
            # de fechamento/flip fica quase singular em períodos altos.
            corrected = root(fixed_b_residual, q[:3], args=(period, target), method="lm",
                             options={"ftol": 1e-14, "xtol": 1e-14, "gtol": 1e-14,
                                      "maxiter": 20000})
            candidate = np.r_[corrected.x, target]
            residual = float(np.linalg.norm(residual_mp(candidate, period)))
        if not corrected.success or residual > 2e-8:
            raise RuntimeError(f"correção em b={target} falhou p={period}: resíduo={residual:.3g}")
        x, y, a, b = (float(value) for value in candidate)
        start = np.asarray((x, y))
        closure = float(np.linalg.norm(iterate(start, a, b, period) - start))
        divisor_errors = [float(np.linalg.norm(iterate(start, a, b, d) - start))
                          for d in range(1, period) if period % d == 0]
        minimum = all(value > 1e-6 for value in divisor_errors)
        flip_error = abs(float(residual_mp(candidate, period)[2]))
        if closure > 2e-7 or not minimum or flip_error > 2e-8:
            raise RuntimeError(f"validação p={period}, b={b}: fechamento={closure:.2g}, mínimo={minimum}, flip={flip_error:.2g}")
        found.append({"b": b, "period": period, "next_period": 2 * period,
                      "a_flip": a, "x0": x, "y0": y,
                      "closure_error": closure, "flip_residual_mp": flip_error,
                      "minimum_period_verified": minimum,
                      "floquet_precision_decimal_digits": MP_DPS,
                      "continuation_method": "pseudo-arclength"})
    return found


def analyze() -> tuple[list[dict], list[dict]]:
    transitions = []
    for period in PERIODS:
        transitions.append({"b": ANCHOR_B, "period": period, "next_period": 2 * period,
                            "a_flip": float(anchor_for(period)[2]),
                            "x0": float(anchor_for(period)[0]), "y0": float(anchor_for(period)[1]),
                            "closure_error": float(np.linalg.norm(iterate(anchor_for(period)[:2],
                                anchor_for(period)[2], ANCHOR_B, period) - anchor_for(period)[:2])),
                            "flip_residual_mp": float(np.linalg.norm(residual_mp(anchor_for(period), period)[2:])),
                            "minimum_period_verified": True,
                            "floquet_precision_decimal_digits": MP_DPS,
                            "continuation_method": "anchor"})
        transitions.extend(continue_branch(period, -1))
        transitions.extend(continue_branch(period, 1))
    transitions.sort(key=lambda row: (row["period"], row["b"]))
    ratios = []
    for b in B_VALUES:
        rows = sorted((row for row in transitions if abs(row["b"] - b) < 1e-10),
                      key=lambda row: row["period"])
        for first, second, third in zip(rows, rows[1:], rows[2:]):
            d1 = second["a_flip"] - first["a_flip"]
            d2 = third["a_flip"] - second["a_flip"]
            if d1 <= 0 or d2 <= 0:
                raise RuntimeError(f"intervalos não crescentes em b={b}")
            ratios.append({"b": b, "from_period": first["period"],
                           "middle_period": second["period"],
                           "to_period": third["period"], "earlier_interval": d1,
                           "later_interval": d2, "delta_estimate": d1 / d2})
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
    args = parser.parse_args()
    transitions, ratios = analyze()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "transitions_v12.csv", transitions)
    write_csv(args.output_dir / "ratios_v12.csv", ratios)
    print("FCE v1.2 — pseudo-arclength + Floquet em precisão estendida")
    for row in transitions:
        print(f"p={row['period']:>2} b={row['b']:.2f} a={row['a_flip']:.12f} "
              f"fechamento={row['closure_error']:.2e} flip={row['flip_residual_mp']:.2e}")
    print(f"{len(transitions)} pontos validados; CSV em {args.output_dir}")


if __name__ == "__main__":
    main()
