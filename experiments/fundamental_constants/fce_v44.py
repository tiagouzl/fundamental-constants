"""FCE v4.4: grade de eta intermediarios nos periodos 1024 e 2048.

Mapa: x' = 1-a*x^2+c*x^3+y; y' = b*x+eta*y, com b=0.30, c=0.
Condicao de flip: tr(M)+det(M)+1=0, M = monodromia da orbita periodica.

As v4.2/v4.3 validaram os periodos 1024/2048 apenas nos extremos
eta=+-0.30. Esta versao preenche a grade intermediaria
eta = +-0.02, +-0.05, +-0.10, +-0.20, cuja base p512 ja estava validada
nas v3.6-v3.9, com o mesmo metodo: semeadura direta na janela estavel
(a extrapolado da cascata com a razao de Feigenbaum), corretor
multiple-shooting e auditoria segmentada em mpmath
(audit_segmented_mp.py). Para cada eta, o p2048 e semeado a partir do
p1024 recem-validado.

Criterios de aceitacao (os mesmos das v4.1-v4.3): fechamento, shooting e
flip abaixo de 3e-7; menor retorno por divisor proprio acima de 1e-6;
spread entre reconstrucoes (metade/dobro de segmentos) abaixo de 2e-7
em `a`.
"""

from __future__ import annotations

import csv
from pathlib import Path

import mpmath as mp
import numpy as np

from experiments.fundamental_constants import fce_v41 as v41
from experiments.fundamental_constants.audit_segmented_mp import (
    audit_segmented,
    audit_single_shooting,
)

BASE = Path("experiments/fundamental_constants")
B, C = 0.30, 0.0
# eta -> versao da base p512 validada (v3.6-v3.9)
ETA_SOURCES = {
    -0.02: 36, 0.02: 36,
    -0.05: 37, 0.05: 37,
    -0.10: 38, 0.10: 38,
    -0.20: 39, 0.20: 39,
}
LEVELS = ((1024, 16), (2048, 32))  # (periodo, segmentos do corretor)
BURN_IN = 1_000_000
FEIGENBAUM = 4.66920160910299


def load_prior(eta):
    version = ETA_SOURCES[eta]
    with (BASE / f"summary_v{version}_memory.csv").open(newline="", encoding="utf-8") as h:
        summary = next(r for r in csv.DictReader(h) if abs(float(r["eta"]) - eta) < 1e-12)
    with (BASE / f"audits_v{version}_memory.csv").open(newline="", encoding="utf-8") as h:
        audit512 = next(
            r for r in csv.DictReader(h)
            if abs(float(r["eta"]) - eta) < 1e-12 and r["period"] == "512"
        )
    return summary, audit512


def seed(eta, period, segments, a_prev2, a_prev, start_prev):
    a_est = a_prev + (a_prev - a_prev2) / FEIGENBAUM
    a_seed = a_prev + 0.6 * (a_est - a_prev)
    x, y = float(start_prev[0]), float(start_prev[1])
    for _ in range(BURN_IN):
        x, y = 1.0 - a_seed * x * x + y, B * x + eta * y
    state = np.asarray([x, y])
    if not np.all(np.isfinite(state)):
        raise FloatingPointError("semente divergiu")
    states, s = [], state.copy()
    length = period // segments
    for _ in range(segments):
        states.append(s.copy())
        s = v41.iterate(s, a_seed, eta, length)
    closure = float(np.linalg.norm(s - state))
    half = float(np.linalg.norm(v41.iterate(state, a_seed, eta, period // 2) - state))
    if closure > 2e-2 or half < 1e-6:
        raise RuntimeError(
            f"semente p{period} eta={eta:+.4f} invalida: "
            f"fechamento={closure:.2g}, retorno metade={half:.2g}"
        )
    q = np.asarray([v for st in states for v in st] + [a_seed])
    return q, a_seed, closure, half


def metrics(q, eta, period, segments):
    a = float(q[-1])
    qs = [repr(float(v)) for v in q[:-1]]
    seg = audit_segmented(qs, repr(a), repr(B), repr(C), repr(eta), period, segments)
    single = audit_single_shooting(qs, repr(a), repr(B), repr(C), repr(eta), period)
    start = np.asarray(q[:2], dtype=float)
    closure = float(np.linalg.norm(v41.iterate(start, a, eta, period) - start))
    divisors = tuple(d for d in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024) if d < period)
    returns = {
        d: float(np.linalg.norm(v41.iterate(start, a, eta, d) - start)) for d in divisors
    }
    shoot = float(np.linalg.norm(v41.residual_numba(q, period, eta, segments, B, C)))
    flip = float(seg["flip_residual"])
    if closure > 3e-7 or shoot > 3e-7 or min(returns.values()) <= 1e-6 or flip > 3e-7:
        raise RuntimeError(
            f"auditoria p{period} eta={eta:+.4f}: closure={closure:.2g}, "
            f"shooting={shoot:.2g}, flip={flip:.2g}, "
            f"primitive={min(returns.values()):.2g}"
        )
    det_prod = seg["det_product"]
    return {
        "closure_error": closure,
        "shooting_residual": shoot,
        "flip_residual_mp": flip,
        "flip_residual_mp_single": float(single["flip_residual"]),
        "segment_continuity_mp": float(seg["continuity"]),
        "monodromy_det_log10": float(mp.log10(abs(det_prod))) if det_prod != 0 else float("-inf"),
        "minimum_divisor_return": min(returns.values()),
        "return_half": returns[period // 2],
        "minimum_period_verified": True,
    }


def solve_level(eta, period, segments, a_prev2, a_prev, start_prev):
    q_seed, a_seed, seed_closure, seed_half = seed(
        eta, period, segments, a_prev2, a_prev, start_prev
    )
    q_main, correction = v41.correct(q_seed, period, eta, segments)
    m_main = metrics(q_main, eta, period, segments)
    a_main = float(q_main[-1])

    half_segments = segments // 2
    orbit, state = [], np.asarray(q_main[:2], dtype=float)
    for _ in range(half_segments):
        orbit.extend(state.tolist())
        state = v41.iterate(state, a_main, eta, period // half_segments)
    q_half, correction_half = v41.correct(
        np.asarray(orbit + [a_main]), period, eta, half_segments
    )
    m_half = metrics(q_half, eta, period, half_segments)
    a_half = float(q_half[-1])
    spread = abs(a_half - a_main)
    if spread > 2e-7:
        raise RuntimeError(
            f"auditoria {half_segments}/{segments} divergente p{period}, "
            f"eta={eta}: {spread:.3g}"
        )
    row = {
        "eta": eta, "b": B, "c": C, "period": period, "segments": segments,
        "a_flip": a_main, "seed_parameter": a_seed,
        "seed_closure": seed_closure, "seed_return_half": seed_half,
        "correction_residual": correction, "segment_spread": spread, **m_main,
    }
    row.update({f"q_{i:02d}": float(v) for i, v in enumerate(q_main[:-1])})
    audit = {
        "eta": eta, "period": period, "status": "validated", **row,
        "a_flip_halfseg": a_half, "correction_halfseg": correction_half,
        **{f"{k}_halfseg": v for k, v in m_half.items()},
    }
    return a_main, q_main[:2], row, audit


def run():
    transitions, audits, summaries, failures = [], [], [], []
    for eta in sorted(ETA_SOURCES):
        try:
            summary, audit512 = load_prior(eta)
            a = {256: float(summary["a256"]), 512: float(summary["a512"])}
            start = [float(audit512["q_00"]), float(audit512["q_01"])]
            for period, segments in LEVELS:
                a[period], start, row, audit = solve_level(
                    eta, period, segments, a[period // 4], a[period // 2], start
                )
                transitions.append(row)
                audits.append(audit)
                print(
                    f"eta={eta:+.3f} p{period}: a={a[period]:.16f}, "
                    f"flip_seg={row['flip_residual_mp']:.2e}, "
                    f"spread={row['segment_spread']:.2e}",
                    flush=True,
                )
            d1 = (a[512] - a[256]) / (a[1024] - a[512])
            d2 = (a[1024] - a[512]) / (a[2048] - a[1024])
            summaries.append({
                "eta": eta, "a256": a[256], "a512": a[512],
                "a1024": a[1024], "a2048": a[2048],
                "delta256_512_1024": d1,
                "relative_to_feigenbaum_pct_1024": (d1 / FEIGENBAUM - 1) * 100,
                "delta512_1024_2048": d2,
                "relative_to_feigenbaum_pct_2048": (d2 / FEIGENBAUM - 1) * 100,
            })
            print(
                f"eta={eta:+.3f}: delta1024={d1:.12f} ({(d1 / FEIGENBAUM - 1) * 100:+.6f}%) "
                f"delta2048={d2:.12f} ({(d2 / FEIGENBAUM - 1) * 100:+.6f}%)",
                flush=True,
            )
        except (RuntimeError, FloatingPointError, StopIteration, KeyError, ValueError) as exc:
            failures.append({"eta": eta, "error": str(exc)})
            print(f"eta={eta:+.3f}: FALHA {exc}", flush=True)

    for name, data in (
        ("transitions_v44_eta_grid.csv", transitions),
        ("audits_v44_eta_grid.csv", audits),
        ("summary_v44_eta_grid.csv", summaries),
        ("failures_v44_eta_grid.csv", failures),
    ):
        fields = list(dict.fromkeys(k for row in data for k in row)) or ["eta", "error"]
        with (BASE / name).open("w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=fields)
            w.writeheader()
            w.writerows(data)
    print(
        f"CONCLUIDO: {len(summaries)}/{len(ETA_SOURCES)} eta; "
        f"{len(audits)} auditorias; falhas={len(failures)}",
        flush=True,
    )


if __name__ == "__main__":
    run()
