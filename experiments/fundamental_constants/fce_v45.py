"""FCE v4.5: variacao do parametro b (dissipacao) com eta=+0.30 fixo.

Mapa: x' = 1-a*x^2+c*x^3+y; y' = b*x+eta*y, com c=0, eta=+0.30.
Condicao de flip: tr(M)+det(M)+1=0, M = monodromia da orbita periodica.

As v4.2-v4.4 variaram eta com b=0.30 fixo. Esta versao varia b na faixa
0.25..0.35 (passos de 0.01) nos periodos 512, 1024 e 2048, por cascata
em cada b: o nivel 256 e semeado por varredura em `a` ate o burn-in
mostrar periodo exatamente 256 (janela estavel), e os niveis seguintes
sao semeados do nivel anterior no mesmo b, como nas v4.2/v4.3, com
correcao multiple shooting e auditoria segmentada em mpmath
(audit_segmented_mp.py). Continuacao direta no parametro nao funciona
aqui: o erro da extrapolacao de `a` (~1e-4) e muito maior que a janela
estavel dos niveis longos (~1e-7), e o residuo da monodromia ao longo da
orbita antiga explode. O ponto b=0.30 e a referencia ja validada nas
v4.0/v4.2/v4.3 e nao e recalculado.

Criterios de aceitacao (os mesmos das v4.1-v4.4): fechamento, shooting e
flip abaixo de 3e-7; menor retorno por divisor proprio acima de 1e-6;
spread entre reconstrucoes (metade/dobro de segmentos) abaixo de 2e-7
em `a`.
"""

from __future__ import annotations

import csv
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import least_squares

from experiments.fundamental_constants import fce_v41 as v41
from experiments.fundamental_constants.audit_segmented_mp import (
    audit_segmented,
    audit_single_shooting,
)

BASE = Path("experiments/fundamental_constants")
C, ETA = 0.0, 0.30
B_START = 0.30
B_TARGETS = (0.25, 0.35)
B_STEP = 0.01
LEVELS = ((512, 16), (1024, 16), (2048, 32))  # (periodo, segmentos)
# Largura da janela estavel de cada nivel em b=0.30 (a_flip - a_flip_anterior)
WINDOW = {512: 2.25e-6, 1024: 4.81e-7, 2048: 1.03e-7}
BURN_IN = 1_000_000
FEIGENBAUM = 4.66920160910299
DA_DB_GUESS = -0.767  # da_flip/db medido em b=0.29 (eta=+0.30)


def correct(q, period, segments, b):
    fun = lambda value: v41.residual_numba(value, period, ETA, segments, b, C)
    sol = least_squares(
        fun, q, max_nfev=2400, x_scale="jac", ftol=1e-13, xtol=1e-13, gtol=1e-13
    )
    err = float(np.linalg.norm(sol.fun))
    if err > 2e-7:
        raise RuntimeError(f"correcao p{period}, b={b:.2f}: {err:.3g}; nfev={sol.nfev}")
    return sol.x, err


def iterate_b(state, a, b, n):
    x, y = float(state[0]), float(state[1])
    for _ in range(n):
        x, y = 1.0 - a * x * x + y, b * x + ETA * y
    return np.asarray([x, y])


def metrics(q, period, segments, b):
    a = float(q[-1])
    qs = [repr(float(v)) for v in q[:-1]]
    seg = audit_segmented(qs, repr(a), repr(b), repr(C), repr(ETA), period, segments)
    single = audit_single_shooting(qs, repr(a), repr(b), repr(C), repr(ETA), period)
    start = np.asarray(q[:2], dtype=float)
    closure = float(np.linalg.norm(iterate_b(start, a, b, period) - start))
    divisors = tuple(d for d in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024) if d < period)
    # Retorno por divisor como maximo sobre os estados de segmento: num
    # unico ponto da orbita as metades podem quase coincidir por fase,
    # mesmo com periodo primitivo bem separado em outros pontos.
    seg_starts = [np.asarray(q[2 * i:2 * i + 2], dtype=float) for i in range(segments)]
    returns = {
        d: max(
            float(np.linalg.norm(iterate_b(s0, a, b, d) - s0)) for s0 in seg_starts
        )
        for d in divisors
    }
    shoot = float(np.linalg.norm(v41.residual_numba(q, period, ETA, segments, b, C)))
    flip = float(seg["flip_residual"])
    if closure > 3e-7 or shoot > 3e-7 or min(returns.values()) <= 1e-6 or flip > 3e-7:
        raise RuntimeError(
            f"auditoria p{period} b={b:.2f}: closure={closure:.2g}, "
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


def load_reference():
    """Orbitas validadas em b=0.30, eta=+0.30, por nivel."""
    refs = {}
    sources = {
        512: ("audits_v40_memory.csv", "a_flip_16seg"),
        1024: ("audits_v42_p1024.csv", "a_flip_16seg"),
        2048: ("audits_v43_p2048.csv", "a_flip_32seg"),
    }
    for period, (fname, a_col) in sources.items():
        with (BASE / fname).open(newline="", encoding="utf-8") as h:
            row = next(
                r for r in csv.DictReader(h)
                if abs(float(r["eta"]) - ETA) < 1e-12 and int(r["period"]) == period
            )
        nq = 2 * dict(LEVELS)[period]
        q = np.asarray([float(row[f"q_{i:02d}"]) for i in range(nq)] + [float(row[a_col])])
        refs[period] = (float(row[a_col]), q)
    return refs


def seed_candidates(b, period, a_est, window, start_prev):
    """Gera candidatos de semente cuja orbita de burn-in tem o periodo alvo."""
    # A inclinacao da_flip/db muda rapido com b; a estimativa linear pode
    # errar por ~2e-4, muito mais que a janela. Varredura larga e barata.
    for k in range(-400, 401):
        a_seed = a_est + k * 0.5 * window
        state = iterate_b(start_prev, a_seed, b, 50_000)
        if not np.all(np.isfinite(state)):
            continue
        closure = np.linalg.norm(iterate_b(state, a_seed, b, period) - state)
        half = np.linalg.norm(iterate_b(state, a_seed, b, period // 2) - state)
        if closure < 1e-8 and half > 1e-6:
            yield a_seed, state


def solve_level(period, segments, b, a_seed, state):
    state = iterate_b(state, a_seed, b, BURN_IN)
    states, s = [], state.copy()
    for _ in range(segments):
        states.append(s.copy())
        s = iterate_b(s, a_seed, b, period // segments)
    seed_closure = float(np.linalg.norm(s - state))
    seed_half = float(np.linalg.norm(iterate_b(state, a_seed, b, period // 2) - state))
    q_seed = np.asarray([v for st in states for v in st] + [a_seed])
    q_main, correction = correct(q_seed, period, segments, b)
    m_main = metrics(q_main, period, segments, b)
    a_main = float(q_main[-1])

    half_segments = segments // 2
    orbit, state2 = [], np.asarray(q_main[:2], dtype=float)
    for _ in range(half_segments):
        orbit.extend(state2.tolist())
        state2 = iterate_b(state2, a_main, b, period // half_segments)
    q_half, correction_half = correct(
        np.asarray(orbit + [a_main]), period, half_segments, b
    )
    m_half = metrics(q_half, period, half_segments, b)
    a_half = float(q_half[-1])
    spread = abs(a_half - a_main)
    if spread > 2e-7:
        raise RuntimeError(
            f"auditoria {half_segments}/{segments} divergente p{period}, "
            f"b={b:.2f}: {spread:.3g}"
        )
    row = {
        "eta": ETA, "b": b, "c": C, "period": period, "segments": segments,
        "a_flip": a_main, "seed_parameter": a_seed,
        "seed_closure": seed_closure, "seed_return_half": seed_half,
        "correction_residual": correction, "segment_spread": spread, **m_main,
    }
    row.update({f"q_{i:02d}": float(v) for i, v in enumerate(q_main[:-1])})
    audit = {
        "eta": ETA, "b": b, "period": period, "status": "validated", **row,
        "a_flip_halfseg": a_half, "correction_halfseg": correction_half,
        **{f"{k}_halfseg": v for k, v in m_half.items()},
    }
    return a_main, q_main[:2], row, audit


def run():
    refs = load_reference()
    with (BASE / "summary_v40_memory.csv").open(newline="", encoding="utf-8") as h:
        summary40 = next(
            r for r in csv.DictReader(h) if abs(float(r["eta"]) - ETA) < 1e-12
        )
    a256_ref = float(summary40["a256"])
    start_ref = refs[512][1][:2]
    transitions, audits, failures = [], [], []
    a_by_b = {B_START: {p: refs[p][0] for p, _ in LEVELS}}

    grid = [round(B_START - i * B_STEP, 10) for i in range(1, 6)] + [
        round(B_START + i * B_STEP, 10) for i in range(1, 6)
    ]
    slope256 = DA_DB_GUESS
    prev_b, prev_a256 = B_START, a256_ref
    for b in grid:
        if (b - B_START) * (prev_b - B_START) < 0:
            slope256, prev_b, prev_a256 = DA_DB_GUESS, B_START, a256_ref
        a_by_b.setdefault(b, {})
        try:
            # Nivel 256: varredura em `a` a partir da estimativa linear,
            # com inclinacao atualizada pelo passo anterior na direcao.
            a256_est = prev_a256 + slope256 * (b - prev_b)
            a256 = start = None
            last_exc = None
            for a_seed, state in seed_candidates(b, 256, a256_est, 1.05e-5, start_ref):
                try:
                    a256, start, _, _ = solve_level(256, 16, b, a_seed, state)
                    break
                except (RuntimeError, FloatingPointError, ValueError) as exc:
                    last_exc = exc
                    continue
            if a256 is None:
                raise RuntimeError(
                    f"varredura/correcao p256 b={b:.2f}: {last_exc}"
                )
            slope256 = (a256 - prev_a256) / (b - prev_b)
            prev_b, prev_a256 = b, a256
            a = {128: a256 - 1.05e-5, 256: a256}
            # Cascata: cada nivel semeado do anterior no mesmo b.
            for period, segments in LEVELS:
                a_est = a[period // 2] + (a[period // 2] - a[period // 4]) / FEIGENBAUM
                a_seed = a[period // 2] + 0.6 * (a_est - a[period // 2])
                state = iterate_b(start, a_seed, b, BURN_IN)
                a[period], start, row, audit = solve_level(
                    period, segments, b, a_seed, state
                )
                transitions.append(row)
                audits.append(audit)
                a_by_b[b][period] = a[period]
                print(
                    f"b={b:.2f} p{period}: a={a[period]:.16f}, "
                    f"flip_seg={row['flip_residual_mp']:.2e}, "
                    f"spread={row['segment_spread']:.2e}",
                    flush=True,
                )
        except (RuntimeError, FloatingPointError, ValueError) as exc:
            failures.append({"eta": ETA, "b": b, "error": str(exc)})
            print(f"b={b:.2f}: FALHA {exc}", flush=True)

    summaries = []
    for b in sorted(a_by_b):
        a = a_by_b[b]
        if len(a) < len(LEVELS):
            continue
        # delta(512,1024,2048) usa os tres niveis; a256 nao e recalculado
        d2 = (a[1024] - a[512]) / (a[2048] - a[1024])
        summaries.append({
            "eta": ETA, "b": b, "a512": a[512], "a1024": a[1024], "a2048": a[2048],
            "delta512_1024_2048": d2,
            "relative_to_feigenbaum_pct_2048": (d2 / FEIGENBAUM - 1) * 100,
        })
        print(
            f"b={b:.2f}: delta2048={d2:.12f} ({(d2 / FEIGENBAUM - 1) * 100:+.6f}%)",
            flush=True,
        )

    for name, data in (
        ("transitions_v45_b_grid.csv", transitions),
        ("audits_v45_b_grid.csv", audits),
        ("summary_v45_b_grid.csv", summaries),
        ("failures_v45_b_grid.csv", failures),
    ):
        fields = list(dict.fromkeys(k for row in data for k in row)) or [
            "eta", "b", "error",
        ]
        with (BASE / name).open("w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=fields)
            w.writeheader()
            w.writerows(data)
    print(
        f"CONCLUIDO: {len(summaries)} valores de b; "
        f"{len(audits)} auditorias; falhas={len(failures)}",
        flush=True,
    )


if __name__ == "__main__":
    run()
