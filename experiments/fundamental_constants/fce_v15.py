"""FCE v1.5: p=256 por multiple shooting em vários parâmetros b."""
from __future__ import annotations

import csv
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import root

from experiments.fundamental_constants.fce_v09 import iterate, periodic_orbit

PERIOD = 256
B_VALUES = (0.10, 0.15, 0.20, 0.25, 0.30, 0.40)
SEGMENT_COUNTS = (8, 16)
BURN = 500_000
DPS = 80
BASE = Path("experiments/fundamental_constants")


def mp_step(x: mp.mpf, y: mp.mpf, a: mp.mpf, b: mp.mpf):
    return 1-a*x*x+y, b*x


def residual(q: np.ndarray, b: float, segments: int) -> np.ndarray:
    length=PERIOD//segments
    with mp.workdps(DPS):
        a,bb=mp.mpf(float(q[-1])),mp.mpf(float(b))
        states=[(mp.mpf(float(q[2*i])),mp.mpf(float(q[2*i+1]))) for i in range(segments)]
        out=[]
        total=[[mp.mpf(1),mp.mpf(0)],[mp.mpf(0),mp.mpf(1)]]
        for i,(x0,y0) in enumerate(states):
            x,y=x0,y0
            local=[[mp.mpf(1),mp.mpf(0)],[mp.mpf(0),mp.mpf(1)]]
            for _ in range(length):
                j=-2*a*x
                local=[[j*local[0][0]+local[1][0],j*local[0][1]+local[1][1]],
                       [bb*local[0][0],bb*local[0][1]]]
                x,y=mp_step(x,y,a,bb)
            nx,ny=states[(i+1)%segments]
            out.extend((float(x-nx),float(y-ny)))
            total=[[local[0][0]*total[0][0]+local[0][1]*total[1][0],
                    local[0][0]*total[0][1]+local[0][1]*total[1][1]],
                   [local[1][0]*total[0][0]+local[1][1]*total[1][0],
                    local[1][0]*total[0][1]+local[1][1]*total[1][1]]]
        out.append(float(total[0][0]+total[1][1]+(-bb)**PERIOD+1))
        return np.asarray(out,dtype=float)


def reference_rows() -> dict[tuple[int,float],dict[str,str]]:
    with (BASE/'transitions_v12.csv').open(newline='',encoding='utf-8') as f:
        rows=list(csv.DictReader(f))
    return {(int(r['period']),float(r['b'])):r for r in rows}


def solve(b: float, segments: int, refs: dict) -> dict:
    r64=refs[(64,b)]; r128=refs[(128,b)]
    a64=float(r64['a_flip']); a128=float(r128['a_flip'])
    seed=a128+0.1*(a128-a64)
    cycle=periodic_orbit(seed,b,PERIOD,burn=BURN)
    z0=cycle[0]
    seed_closure=float(np.linalg.norm(iterate(z0,seed,b,PERIOD)-z0))
    seed_divisor=float(np.linalg.norm(iterate(z0,seed,b,128)-z0))
    if seed_closure>2e-7 or seed_divisor<1e-6:
        raise RuntimeError(f"semente não é ciclo p256 estável em b={b}: e256={seed_closure:.3g}, e128={seed_divisor:.3g}")
    length=PERIOD//segments
    states=[cycle[i*length] for i in range(segments)]
    guess=np.asarray([v for state in states for v in state]+[seed],dtype=float)
    fun=lambda q:residual(q,b,segments)
    sol=root(fun,guess,method='hybr',options={'xtol':1e-10,'maxfev':60000})
    err=float(np.linalg.norm(fun(sol.x)))
    if not np.all(np.isfinite(sol.x)) or err>2e-8:
        sol=root(fun,guess,method='lm',options={'ftol':1e-14,'xtol':1e-14,'gtol':1e-14,'maxiter':100000})
        err=float(np.linalg.norm(fun(sol.x)))
    if not np.all(np.isfinite(sol.x)) or err>2e-8:
        raise RuntimeError(f"multiple shooting falhou b={b}, s={segments}, res={err:.3g}")
    start=sol.x[:2]; a=float(sol.x[-1])
    closure=float(np.linalg.norm(iterate(start,a,b,PERIOD)-start))
    divisors={d:float(np.linalg.norm(iterate(start,a,b,d)-start)) for d in (1,2,4,8,16,32,64,128)}
    minimum=all(v>1e-6 for v in divisors.values())
    with mp.workdps(DPS):
        x,y,aa,bb=(mp.mpf(float(v)) for v in (start[0],start[1],a,b))
        m00,m01,m10,m11=mp.mpf(1),mp.mpf(0),mp.mpf(0),mp.mpf(1)
        for _ in range(PERIOD):
            j=-2*aa*x
            n00,n01=j*m00+m10,j*m01+m11
            n10,n11=bb*m00,bb*m01
            m00,m01,m10,m11=n00,n01,n10,n11
            x,y=mp_step(x,y,aa,bb)
        flip=float(m00+m11+(-bb)**PERIOD+1)
    if closure>2e-7 or not minimum or abs(flip)>2e-8:
        raise RuntimeError(f"validação p256 falhou b={b},s={segments}: fechamento={closure:.3g}, flip={flip:.3g}, mínimo={minimum}")
    d128=(a128-a64)/(a-a128)
    return {'b':b,'period':PERIOD,'segments':segments,'segment_length':length,
            'a_flip':a,'a64':a64,'a128':a128,'delta_64_128_256':d128,
            'seed_parameter':seed,'seed_burn_in':BURN,'seed_period_256_error':seed_closure,
            'multiple_shooting_residual':err,'closure_error_direct':closure,
            'flip_residual_mp':abs(flip),'minimum_period_verified':minimum,
            'solver_success':bool(sol.success),'precision_decimal_digits':DPS}


def main() -> None:
    refs=reference_rows()
    rows=[solve(b,s,refs) for b in B_VALUES for s in SEGMENT_COUNTS]
    for b in B_VALUES:
        aa=[r['a_flip'] for r in rows if r['b']==b]
        if max(aa)-min(aa)>2e-7: raise RuntimeError(f'instabilidade de segmentação b={b}: {aa}')
    path=BASE/'transitions_v15_p256.csv'
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for b in B_VALUES:
        group=[r for r in rows if r['b']==b]
        r=group[0]
        print(f"b={b:.2f} a256={r['a_flip']:.14f} delta={r['delta_64_128_256']:.9f} "
              f"spread={abs(group[0]['a_flip']-group[1]['a_flip']):.2e}",flush=True)
    print(f'{len(rows)} refinamentos concluídos: {path}')

if __name__=='__main__': main()
