"""FCE v1.4: tentativa controlada de localizar o flip p=256 no mapa de Hénon."""
from __future__ import annotations

import csv
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v09 import iterate, periodic_orbit

PERIOD = 256
B = 0.30
A_SEED = 1.058040
BURN = 500_000
SEGMENT_COUNTS = (8, 16, 32)
DPS = 80
BASE = Path("experiments/fundamental_constants")


def mp_step(x: mp.mpf, y: mp.mpf, a: mp.mpf, b: mp.mpf):
    return 1 - a*x*x + y, b*x


def residual(q: np.ndarray, b: float, segments: int) -> np.ndarray:
    length = PERIOD // segments
    with mp.workdps(DPS):
        a, bb = mp.mpf(float(q[-1])), mp.mpf(float(b))
        states = [(mp.mpf(float(q[2*i])), mp.mpf(float(q[2*i+1]))) for i in range(segments)]
        out: list[float] = []
        total = [[mp.mpf(1), mp.mpf(0)], [mp.mpf(0), mp.mpf(1)]]
        for i, (x0, y0) in enumerate(states):
            x, y = x0, y0
            local = [[mp.mpf(1), mp.mpf(0)], [mp.mpf(0), mp.mpf(1)]]
            for _ in range(length):
                j00 = -2*a*x
                local = [[j00*local[0][0]+local[1][0], j00*local[0][1]+local[1][1]],
                         [bb*local[0][0], bb*local[0][1]]]
                x, y = mp_step(x, y, a, bb)
            nx, ny = states[(i+1) % segments]
            out.extend((float(x-nx), float(y-ny)))
            total = [[local[0][0]*total[0][0]+local[0][1]*total[1][0],
                      local[0][0]*total[0][1]+local[0][1]*total[1][1]],
                     [local[1][0]*total[0][0]+local[1][1]*total[1][0],
                      local[1][0]*total[0][1]+local[1][1]*total[1][1]]]
        out.append(float(total[0][0]+total[1][1]+(-bb)**PERIOD+1))
        return np.asarray(out)


def solve(segments: int) -> dict:
    cycle = periodic_orbit(A_SEED, B, PERIOD, burn=BURN)
    length = PERIOD // segments
    states = [cycle[i*length] for i in range(segments)]
    guess = np.asarray([v for state in states for v in state] + [A_SEED], dtype=float)
    fun = lambda z: residual(z, B, segments)
    sol = root(fun, guess, method="hybr", options={"xtol": 1e-10, "maxfev": 60000})
    err = float(np.linalg.norm(fun(sol.x)))
    if not np.all(np.isfinite(sol.x)) or err > 2e-8:
        sol = root(fun, guess, method="lm", options={"ftol": 1e-14, "xtol": 1e-14,
                                                         "gtol": 1e-14, "maxiter": 100000})
        err = float(np.linalg.norm(fun(sol.x)))
    if not np.all(np.isfinite(sol.x)) or err > 2e-8:
        raise RuntimeError(f"p256 falhou segmentos={segments}, resíduo={err:.3g}")
    orbit0 = sol.x[:2]
    a = float(sol.x[-1])
    closure = float(np.linalg.norm(iterate(orbit0, a, B, PERIOD)-orbit0))
    divisors = {d: float(np.linalg.norm(iterate(orbit0, a, B, d)-orbit0)) for d in (1,2,4,8,16,32,64,128)}
    minimum = all(v > 1e-6 for v in divisors.values())
    with mp.workdps(DPS):
        x,y,aa,bb = (mp.mpf(float(v)) for v in (orbit0[0],orbit0[1],a,B))
        m00,m01,m10,m11=mp.mpf(1),mp.mpf(0),mp.mpf(0),mp.mpf(1)
        for _ in range(PERIOD):
            j=-2*aa*x
            n00,n01=j*m00+m10,j*m01+m11
            n10,n11=bb*m00,bb*m01
            m00,m01,m10,m11=n00,n01,n10,n11
            x,y=mp_step(x,y,aa,bb)
        flip=float(m00+m11+(-bb)**PERIOD+1)
    if closure > 2e-7 or not minimum or abs(flip)>2e-8:
        raise RuntimeError(f"p256 validação falhou: closure={closure:.3g}, flip={flip:.3g}, mínimo={minimum}")
    return {"period":PERIOD,"b":B,"segments":segments,"segment_length":length,
            "a_flip":a,"seed_parameter":A_SEED,"burn_in":BURN,
            "multiple_shooting_residual":err,"closure_error_direct":closure,
            "flip_residual_mp":abs(flip),"minimum_period_verified":minimum,
            "divisor_errors":repr(divisors),"solver_success":bool(sol.success),
            "precision_decimal_digits":DPS}


def main() -> None:
    rows=[solve(m) for m in SEGMENT_COUNTS]
    spread=max(r['a_flip'] for r in rows)-min(r['a_flip'] for r in rows)
    if spread > 2e-7:
        raise RuntimeError(f"p256 varia com segmentação: amplitude={spread:.3g}")
    path=BASE/'transitions_v14_p256.csv'
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for r in rows:
        print(f"p=256 segmentos={r['segments']:2d} a={r['a_flip']:.14f} res={r['multiple_shooting_residual']:.2e} closure={r['closure_error_direct']:.2e} flip={r['flip_residual_mp']:.2e}")
    print(f"amplitude entre segmentações={spread:.3e}; salvo em {path}")

if __name__=='__main__': main()
