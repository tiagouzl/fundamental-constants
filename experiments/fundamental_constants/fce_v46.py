"""FCE v4.6: variacao do parametro c (nao-linearidade) com b=0.30, eta=+0.30.

Mapa: x' = 1-a*x^2+c*x^3+y; y' = b*x+eta*y, com c=0, eta=+0.30.
Condicao de flip: tr(M)+det(M)+1=0, M = monodromia da orbita periodica.

As v4.2-v4.4 variaram eta e a v4.5 variou b (dissipacao). Esta versao
varia c, o coeficiente do termo cubico, que deforma a forma da
nao-linearidade: c em +-0.01, +-0.02, +-0.04, com b=0.30 e eta=+0.30
fixos, nos periodos 512, 1024 e 2048. O maximo quadratico em x=0 e
preservado (f''(0)=-2a); o segundo ponto critico, x=2a/(3c), fica em
|x|>=18 para |c|<=0.04, muito fora do atrator. Metodo identico ao da
v4.5: cascata em cada c, com varredura em `a` no nivel 256 para
selecionar o ramo correto, correcao multiple shooting e auditoria
segmentada em mpmath. O ponto c=0 e a referencia ja validada nas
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
B, ETA = 0.30, 0.30
C_GRID = (-0.04, -0.02, -0.01, 0.01, 0.02, 0.04)
LEVELS = ((512, 16), (1024, 16), (2048, 32))  # (periodo, segmentos)
# Largura da janela estavel de cada nivel em b=0.30 (a_flip - a_flip_anterior)
WINDOW = {512: 2.25e-6, 1024: 4.81e-7, 2048: 1.03e-7}
BURN_IN = 1_000_000
FEIGENBAUM = 4.66920160910299
DA_DC_GUESS = 0.83  # da_flip/dc da grade v3.0 (b=0.30, eta=0)


def correct(q, period, segments, c):
    fun = lambda value: v41.residual_numba(value, period, ETA, segments, B, c)
    sol = least_squares(
        fun, q, max_nfev=2400, x_scale="jac", ftol=1e-13, xtol=1e-13, gtol=1e-13
    )
    err = float(np.linalg.norm(sol.fun))
    if err > 2e-7:
        raise RuntimeError(f"correcao p{period}, c={c:+.3f}: {err:.3g}; nfev={sol.nfev}")
    return sol.x, err


def iterate_c(state, a, c, n):
    x, y = float(state[0]), float(state[1])
    for _ in range(n):
        x, y = 1.0 - a * x * x + c * x * x * x + y, B * x + ETA * y
    return np.asarray([x, y])


def metrics(q, period, segments, c):
    a = float(q[-1])
    qs = [repr(float(v)) for v in q[:-1]]
    seg = audit_segmented(qs, repr(a), repr(B), repr(c), repr(ETA), period, segments)
    single = audit_single_shooting(qs, repr(a), repr(B), repr(c), repr(ETA), period)
    start = np.asarray(q[:2], dtype=float)
    closure = float(np.linalg.norm(iterate_c(start, a, c, period) - start))
    divisors = tuple(d for d in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024) if d < period)
    # Retorno por divisor como maximo sobre os estados de segmento: num
    # unico ponto da orbita as metades podem quase coincidir por fase,
    # mesmo com periodo primitivo bem separado em outros pontos.
    seg_starts = [np.asarray(q[2 * i:2 * i + 2], dtype=float) for i in range(segments)]
    returns = {
        d: max(
            float(np.linalg.norm(iterate_c(s0, a, c, d) - s0)) for s0 in seg_starts
        )
        for d in divisors
    }
    shoot = float(np.linalg.norm(v41.residual_numba(q, period, ETA, segments, B, c)))
    flip = float(seg["flip_residual"])
    if closure > 3e-7 or shoot > 3e-7 or min(returns.values()) <= 1e-6 or flip > 3e-7:
        raise RuntimeError(
            f"auditoria p{period} c={c:+.3f}: closure={closure:.2g}, "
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
    """Orbitas validadas em c=0, b=0.30, eta=+0.30, por nivel."""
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


def seed_candidates(c, period, a_est, window, start_prev):
    """Gera candidatos de semente cuja orbita de burn-in tem o periodo alvo."""
    # A inclinacao da_flip/dc muda com c; a estimativa linear pode
    # errar por ~2e-4, muito mais que a janela. Varredura larga e barata.
    for k in range(-800, 801):
        a_seed = a_est + k * 0.5 * window
        state = iterate_c(start_prev, a_seed, c, 50_000)
        if not np.all(np.isfinite(state)):
            continue
        closure = np.linalg.norm(iterate_c(state, a_seed, c, period) - state)
        half = np.linalg.norm(iterate_c(state, a_seed, c, period // 2) - state)
        if closure < 1e-8 and half > 1e-6:
            yield a_seed, state


def solve_level(period, segments, c, a_seed, state):
    state = iterate_c(state, a_seed, c, BURN_IN)
    states, s = [], state.copy()
    for _ in range(segments):
        states.append(s.copy())
        s = iterate_c(s, a_seed, c, period // segments)
    seed_closure = float(np.linalg.norm(s - state))
    seed_half = float(np.linalg.norm(iterate_c(state, a_seed, c, period // 2) - state))
    q_seed = np.asarray([v for st in states for v in st] + [a_seed])
    q_main, correction = correct(q_seed, period, segments, c)
    m_main = metrics(q_main, period, segments, c)
    a_main = float(q_main[-1])

    half_segments = segments // 2
    orbit, state2 = [], np.asarray(q_main[:2], dtype=float)
    for _ in range(half_segments):
        orbit.extend(state2.tolist())
        state2 = iterate_c(state2, a_main, c, period // half_segments)
    q_half, correction_half = correct(
        np.asarray(orbit + [a_main]), period, half_segments, c
    )
    m_half = metrics(q_half, period, half_segments, c)
    a_half = float(q_half[-1])
    spread = abs(a_half - a_main)
    if spread > 2e-7:
        raise RuntimeError(
            f"auditoria {half_segments}/{segments} divergente p{period}, "
            f"c={c:+.3f}: {spread:.3g}"
        )
    row = {
        "eta": ETA, "b": B, "c": c, "period": period, "segments": segments,
        "a_flip": a_main, "seed_parameter": a_seed,
        "seed_closure": seed_closure, "seed_return_half": seed_half,
        "correction_residual": correction, "segment_spread": spread, **m_main,
    }
    row.update({f"q_{i:02d}": float(v) for i, v in enumerate(q_main[:-1])})
    audit = {
        "eta": ETA, "b": B, "c": c, "period": period, "status": "validated", **row,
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
    a_by_c = {0.0: {p: refs[p][0] for p, _ in LEVELS}}
    slope256 = DA_DC_GUESS
    prev_c, prev_a256 = 0.0, a256_ref
    for c in sorted(C_GRID, key=abs):
        if c * prev_c < 0:
            slope256, prev_c, prev_a256 = DA_DC_GUESS, 0.0, a256_ref
        a_by_c.setdefault(c, {})
        try:
            a256_est = prev_a256 + slope256 * (c - prev_c)
            a256 = start = None
            last_exc = None
            for a_seed, state in seed_candidates(c, 256, a256_est, 1.05e-5, start_ref):
                try:
                    a256, start, _, _ = solve_level(256, 16, c, a_seed, state)
                    break
                except (RuntimeError, FloatingPointError, ValueError) as exc:
                    last_exc = exc
                    continue
            if a256 is None:
                raise RuntimeError(f"varredura/correcao p256 c={c:+.3f}: {last_exc}")
            slope256 = (a256 - prev_a256) / (c - prev_c)
            prev_c, prev_a256 = c, a256
            a = {128: a256 - 1.05e-5, 256: a256}
            for period, segments in LEVELS:
                a_est = a[period // 2] + (a[period // 2] - a[period // 4]) / FEIGENBAUM
                a_seed = a[period // 2] + 0.6 * (a_est - a[period // 2])
                state = iterate_c(start, a_seed, c, BURN_IN)
                a[period], start, row, audit = solve_level(
                    period, segments, c, a_seed, state
                )
                transitions.append(row)
                audits.append(audit)
                a_by_c[c][period] = a[period]
                print(
                    f"c={c:+.3f} p{period}: a={a[period]:.16f}, "
                    f"flip_seg={row['flip_residual_mp']:.2e}, "
                    f"spread={row['segment_spread']:.2e}",
                    flush=True,
                )
        except (RuntimeError, FloatingPointError, ValueError) as exc:
            failures.append({"eta": ETA, "c": c, "error": str(exc)})
            print(f"c={c:+.3f}: FALHA {exc}", flush=True)

    summaries = []
    for c in sorted(a_by_c):
        a = a_by_c[c]
        if len(a) < len(LEVELS):
            continue
        # delta(512,1024,2048) usa os tres niveis; a256 nao e recalculado
        d2 = (a[1024] - a[512]) / (a[2048] - a[1024])
        summaries.append({
            "eta": ETA, "b": B, "c": c, "a512": a[512], "a1024": a[1024], "a2048": a[2048],
            "delta512_1024_2048": d2,
            "relative_to_feigenbaum_pct_2048": (d2 / FEIGENBAUM - 1) * 100,
        })
        print(
            f"c={c:+.3f}: delta2048={d2:.12f} ({(d2 / FEIGENBAUM - 1) * 100:+.6f}%)",
            flush=True,
        )

    for name, data in (
        ("transitions_v46_c_grid.csv", transitions),
        ("audits_v46_c_grid.csv", audits),
        ("summary_v46_c_grid.csv", summaries),
        ("failures_v46_c_grid.csv", failures),
    ):
        fields = list(dict.fromkeys(k for row in data for k in row)) or [
            "eta", "c", "error",
        ]
        with (BASE / name).open("w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=fields)
            w.writeheader()
            w.writerows(data)
    print(
        f"CONCLUIDO: {len(summaries)} valores de c; "
        f"{len(audits)} auditorias; falhas={len(failures)}",
        flush=True,
    )


if __name__ == "__main__":
    run()
