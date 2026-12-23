"""FCE v4.2: periodo 1024 sob memoria transversal eta=+-0.30 (mapa de Henon).

Mapa: x' = 1-a*x^2+c*x^3+y; y' = b*x+eta*y, com b=0.30, c=0.
Condicao de flip: tr(M)+det(M)+1=0, M = monodromia da orbita periodica.

Diferenca para a v4.1 (que nao validou o periodo 1024):
  1. Semeadura direta em vez de continuacao em eta: a_1024 e extrapolado da
     cascata validada (a256, a512 da v4.0) com a razao de Feigenbaum, a
     semente e colocada dentro da janela estavel do periodo 1024
     (a512 + 0.6*(a1024_est-a512)) e um burn-in a partir da orbita p512
     converge para a orbita estavel de periodo 1024. O corretor
     multiple-shooting da v4.1 (16 segmentos) fecha a solucao com `a` livre
     e a condicao de flip como equacao.
  2. Auditoria segmentada em mpmath (audit_segmented_mp.py): a monodromia e
     recalculada segmento a segmento a partir dos estados corrigidos, como
     no corretor, em vez de single shooting de 1024 passos a partir da
     condicao inicial float64 (que amplifica o erro inicial e mede a
     monodromia de uma orbita divergida). O determinante vem do produto por
     passo; o det(M) pelas entradas da matriz e ruido de arredondamento,
     pois o determinante verdadeiro e ~1e-200 ou menor.

Criterios de aceitacao (os mesmos da v4.1): fechamento, shooting e flip
abaixo de 3e-7; menor retorno por divisor proprio acima de 1e-6; spread
entre reconstrucoes de 8 e 16 segmentos abaixo de 2e-7 em `a`.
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
PERIOD = 1024
SEGMENTS = 16
BURN_IN = 200_000
FEIGENBAUM = 4.66920160910299


def load_prior(eta):
    with (BASE / "summary_v40_memory.csv").open(newline="", encoding="utf-8") as h:
        summary = next(
            r for r in csv.DictReader(h) if abs(float(r["eta"]) - eta) < 1e-12
        )
    with (BASE / "audits_v40_memory.csv").open(newline="", encoding="utf-8") as h:
        audit512 = next(
            r
            for r in csv.DictReader(h)
            if abs(float(r["eta"]) - eta) < 1e-12 and r["period"] == "512"
        )
    return summary, audit512


def seed(eta, a256, a512, start512):
    a1024_est = a512 + (a512 - a256) / FEIGENBAUM
    a_seed = a512 + 0.6 * (a1024_est - a512)
    state = np.asarray(start512, dtype=float)
    for _ in range(BURN_IN):
        state = v41.step(state, a_seed, eta)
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
        for d in v41.DIVISORS[PERIOD]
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
        "monodromy_det_log10": float(mp.log10(abs(det_prod)))
        if det_prod != 0
        else float("-inf"),
        "minimum_divisor_return": min(returns.values()),
        "return_half": returns[PERIOD // 2],
        "minimum_period_verified": True,
    }


def run():
    transitions, audits, summaries, failures = [], [], [], []
    for eta in ETAS:
        try:
            summary, audit512 = load_prior(eta)
            a256, a512 = float(summary["a256"]), float(summary["a512"])
            start512 = [float(audit512["q_00"]), float(audit512["q_01"])]
            q_seed, a_seed, seed_closure, seed_half = seed(eta, a256, a512, start512)
            q16, correction = v41.correct(q_seed, PERIOD, eta, SEGMENTS)
            m16 = metrics(q16, eta, SEGMENTS)
            a16 = float(q16[-1])

            # Reconstrucao independente em 8 segmentos.
            orbit, state = [], np.asarray(q16[:2], dtype=float)
            for _ in range(8):
                orbit.extend(state.tolist())
                state = v41.iterate(state, a16, eta, PERIOD // 8)
            q8, correction8 = v41.correct(np.asarray(orbit + [a16]), PERIOD, eta, 8)
            m8 = metrics(q8, eta, 8)
            a8 = float(q8[-1])
            spread = abs(a8 - a16)
            if spread > 2e-7:
                raise RuntimeError(
                    f"auditoria 8/16 divergente p{PERIOD}, eta={eta}: {spread:.3g}"
                )

            row = {
                "eta": eta,
                "b": B,
                "c": C,
                "period": PERIOD,
                "a_flip_16seg": a16,
                "seed_parameter": a_seed,
                "seed_closure": seed_closure,
                "seed_return_half": seed_half,
                "correction_residual": correction,
                "segment_spread": spread,
                **m16,
            }
            row.update({f"q_{i:02d}": float(v) for i, v in enumerate(q16[:-1])})
            transitions.append(row)
            audits.append(
                {
                    "eta": eta,
                    "period": PERIOD,
                    "status": "validated",
                    **row,
                    "a_flip_8seg": a8,
                    "correction_8seg": correction8,
                    **{f"{k}_8seg": v for k, v in m8.items()},
                }
            )
            delta = (a512 - a256) / (a16 - a512)
            summaries.append(
                {
                    "eta": eta,
                    "a256": a256,
                    "a512": a512,
                    "a1024": a16,
                    "delta256_512_1024": delta,
                    "relative_to_feigenbaum_pct": (delta / FEIGENBAUM - 1) * 100,
                }
            )
            print(
                f"eta={eta:+.3f} p{PERIOD}: a={a16:.16f}, 8/16={spread:.2e}, "
                f"flip_seg={m16['flip_residual_mp']:.2e}, "
                f"delta={delta:.12f} ({(delta / FEIGENBAUM - 1) * 100:+.6f}%)",
                flush=True,
            )
        except (
            RuntimeError,
            FloatingPointError,
            StopIteration,
            KeyError,
            ValueError,
        ) as exc:
            # registra a falha sem apagar as demais
            failures.append({"eta": eta, "period": PERIOD, "error": str(exc)})
            print(f"eta={eta:+.3f} p{PERIOD}: FALHA {exc}", flush=True)

    for name, data in (
        ("transitions_v42_p1024.csv", transitions),
        ("audits_v42_p1024.csv", audits),
        ("summary_v42_p1024.csv", summaries),
        ("failures_v42_p1024.csv", failures),
    ):
        fields = list(dict.fromkeys(k for row in data for k in row)) or [
            "eta",
            "period",
            "error",
        ]
        with (BASE / name).open("w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=fields, lineterminator="\n")
            w.writeheader()
            w.writerows(data)
    print(
        f"CONCLUIDO: {len(summaries)}/{len(ETAS)} eta; "
        f"{len(audits)} auditorias; falhas={len(failures)}",
        flush=True,
    )


if __name__ == "__main__":
    run()
