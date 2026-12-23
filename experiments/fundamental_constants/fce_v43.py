"""FCE v4.3: periodo 2048 sob memoria transversal eta=+-0.30 (mapa de Henon).

Mapa: x' = 1-a*x^2+c*x^3+y; y' = b*x+eta*y, com b=0.30, c=0.
Condicao de flip: tr(M)+det(M)+1=0, M = monodromia da orbita periodica.

Mesmo metodo da v4.2, um nivel acima na cascata:
  1. Semeadura direta: a_2048 e extrapolado da cascata validada
     (a512, a1024 da v4.2) com a razao de Feigenbaum, a semente e colocada
     dentro da janela estavel do periodo 2048
     (a1024 + 0.6*(a2048_est-a1024)) e um burn-in a partir da orbita p1024
     converge para a orbita estavel de periodo 2048. O corretor
     multiple-shooting (32 segmentos de 64 passos) fecha a solucao com `a`
     livre e a condicao de flip como equacao; a reconstrucao independente
     usa 16 segmentos.
  2. Auditoria segmentada em mpmath (audit_segmented_mp.py), como na v4.2.
     No periodo 2048 ela deixa de ser opcional: o flip single shooting ja
     degrada para ~1e-7, perto do limite de aceitacao, enquanto o
     segmentado fica em ~2e-11.

Criterios de aceitacao (os mesmos da v4.1): fechamento, shooting e flip
abaixo de 3e-7; menor retorno por divisor proprio acima de 1e-6; spread
entre reconstrucoes de 16 e 32 segmentos abaixo de 2e-7 em `a`.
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
ETAS = (-0.30, 0.30)
PERIOD = 2048
SEGMENTS = 32
BURN_IN = 1_000_000
FEIGENBAUM = 4.66920160910299


def load_prior(eta):
    with (BASE / "summary_v42_p1024.csv").open(newline="", encoding="utf-8") as h:
        summary = next(r for r in csv.DictReader(h) if abs(float(r["eta"]) - eta) < 1e-12)
    with (BASE / "audits_v42_p1024.csv").open(newline="", encoding="utf-8") as h:
        audit1024 = next(
            r for r in csv.DictReader(h)
            if abs(float(r["eta"]) - eta) < 1e-12 and r["period"] == "1024"
        )
    return summary, audit1024


def seed(eta, a512, a1024, start1024):
    a2048_est = a1024 + (a1024 - a512) / FEIGENBAUM
    a_seed = a1024 + 0.6 * (a2048_est - a1024)
    state = np.asarray(start1024, dtype=float)
    x, y = float(state[0]), float(state[1])
    for _ in range(BURN_IN):
        x, y = 1.0 - a_seed * x * x + y, B * x + eta * y
    state = np.asarray([x, y])
    if not np.all(np.isfinite(state)):
        raise FloatingPointError("semente divergiu")
    states, s = [], state.copy()
    length = PERIOD // SEGMENTS
    for _ in range(SEGMENTS):
        states.append(s.copy())
        s = v41.iterate(s, a_seed, eta, length)
    closure = float(np.linalg.norm(s - state))
    half = float(np.linalg.norm(v41.iterate(state, a_seed, eta, PERIOD // 2) - state))
    if closure > 2e-2 or half < 1e-6:
        raise RuntimeError(
            f"semente p{PERIOD} eta={eta:+.4f} invalida: "
            f"fechamento={closure:.2g}, retorno metade={half:.2g}"
        )
    q = np.asarray([v for st in states for v in st] + [a_seed])
    return q, a_seed, closure, half


def metrics(q, eta, segments):
    a = float(q[-1])
    qs = [repr(float(v)) for v in q[:-1]]
    seg = audit_segmented(qs, repr(a), repr(B), repr(C), repr(eta), PERIOD, segments)
    single = audit_single_shooting(qs, repr(a), repr(B), repr(C), repr(eta), PERIOD)
    start = np.asarray(q[:2], dtype=float)
    closure = float(np.linalg.norm(v41.iterate(start, a, eta, PERIOD) - start))
    returns = {
        d: float(np.linalg.norm(v41.iterate(start, a, eta, d) - start))
        for d in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024)
    }
    shoot = float(np.linalg.norm(v41.residual_numba(q, PERIOD, eta, segments, B, C)))
    flip = float(seg["flip_residual"])
    if closure > 3e-7 or shoot > 3e-7 or min(returns.values()) <= 1e-6 or flip > 3e-7:
        raise RuntimeError(
            f"auditoria p{PERIOD} eta={eta:+.4f}: closure={closure:.2g}, "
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
        "return_half": returns[PERIOD // 2],
        "minimum_period_verified": True,
    }


def run():
    transitions, audits, summaries, failures = [], [], [], []
    for eta in ETAS:
        try:
            summary, audit1024 = load_prior(eta)
            a512, a1024 = float(summary["a512"]), float(summary["a1024"])
            start1024 = [float(audit1024["q_00"]), float(audit1024["q_01"])]
            q_seed, a_seed, seed_closure, seed_half = seed(eta, a512, a1024, start1024)
            q32, correction = v41.correct(q_seed, PERIOD, eta, SEGMENTS)
            m32 = metrics(q32, eta, SEGMENTS)
            a32 = float(q32[-1])

            # Reconstrucao independente em 16 segmentos.
            orbit, state = [], np.asarray(q32[:2], dtype=float)
            for _ in range(16):
                orbit.extend(state.tolist())
                state = v41.iterate(state, a32, eta, PERIOD // 16)
            q16, correction16 = v41.correct(np.asarray(orbit + [a32]), PERIOD, eta, 16)
            m16 = metrics(q16, eta, 16)
            a16 = float(q16[-1])
            spread = abs(a16 - a32)
            if spread > 2e-7:
                raise RuntimeError(
                    f"auditoria 16/32 divergente p{PERIOD}, eta={eta}: {spread:.3g}"
                )

            row = {
                "eta": eta, "b": B, "c": C, "period": PERIOD,
                "a_flip_32seg": a32, "seed_parameter": a_seed,
                "seed_closure": seed_closure, "seed_return_half": seed_half,
                "correction_residual": correction, "segment_spread": spread, **m32,
            }
            row.update({f"q_{i:02d}": float(v) for i, v in enumerate(q32[:-1])})
            transitions.append(row)
            audits.append({
                "eta": eta, "period": PERIOD, "status": "validated", **row,
                "a_flip_16seg": a16, "correction_16seg": correction16,
                **{f"{k}_16seg": v for k, v in m16.items()},
            })
            delta = (a1024 - a512) / (a32 - a1024)
            summaries.append({
                "eta": eta, "a512": a512, "a1024": a1024, "a2048": a32,
                "delta512_1024_2048": delta,
                "relative_to_feigenbaum_pct": (delta / FEIGENBAUM - 1) * 100,
            })
            print(
                f"eta={eta:+.3f} p{PERIOD}: a={a32:.16f}, 16/32={spread:.2e}, "
                f"flip_seg={m32['flip_residual_mp']:.2e}, "
                f"delta={delta:.12f} ({(delta / FEIGENBAUM - 1) * 100:+.6f}%)",
                flush=True,
            )
        except (RuntimeError, FloatingPointError, StopIteration, KeyError, ValueError) as exc:
            # registra a falha sem apagar as demais
            failures.append({"eta": eta, "period": PERIOD, "error": str(exc)})
            print(f"eta={eta:+.3f} p{PERIOD}: FALHA {exc}", flush=True)

    for name, data in (
        ("transitions_v43_p2048.csv", transitions),
        ("audits_v43_p2048.csv", audits),
        ("summary_v43_p2048.csv", summaries),
        ("failures_v43_p2048.csv", failures),
    ):
        fields = list(dict.fromkeys(k for row in data for k in row)) or [
            "eta", "period", "error",
        ]
        with (BASE / name).open("w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=fields)
            w.writeheader()
            w.writerows(data)
    print(
        f"CONCLUIDO: {len(summaries)}/{len(ETAS)} eta; "
        f"{len(audits)} auditorias; falhas={len(failures)}",
        flush=True,
    )


if __name__ == "__main__":
    run()
