"""FCE v3.8: robustez da cascata sob memória transversal no mapa de Hénon.

Mapa: x' = 1-a*x²+c*x³+y; y' = b*x+eta*y.
A condição de flip usa a monodromia completa: tr(M)+det(M)+1=0.
"""
from __future__ import annotations
import csv
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy.optimize import least_squares
from numba import njit

BASE = Path("experiments/fundamental_constants")
B, C = 0.30, 0.0
ETAS = (-0.10, 0.10)
PERIODS = (128, 256, 512)
SEGMENTS = 16
BURN_IN = 1_000_000
DPS = 80
DIVISORS = {p: tuple(d for d in (1,2,4,8,16,32,64,128,256) if d < p and p % d == 0) for p in PERIODS}


def step(z, a, eta):
    x, y = z
    return np.asarray((1.0-a*x*x+C*x*x*x+y, B*x+eta*y), dtype=float)


def iterate(z, a, eta, n):
    state = np.asarray(z, dtype=float).copy()
    for _ in range(n):
        state = step(state, a, eta)
        if not np.all(np.isfinite(state)):
            raise FloatingPointError("órbita não finita")
    return state


def residual(q, period, eta, segments):
    ld=np.longdouble; a=ld(q[-1]); bb=ld(B); ee=ld(eta); cc=ld(C)
    states=[(ld(q[2*i]),ld(q[2*i+1])) for i in range(segments)]
    # Monodromia e produtos locais em escalares: evita alocar matrizes
    # NumPy a cada iteração do mapa durante as diferenças finitas.
    m00,m01,m10,m11=ld(1),ld(0),ld(0),ld(1)
    out=[]; length=period//segments
    for i,(x0,y0) in enumerate(states):
        x,y=x0,y0; l00,l01,l10,l11=ld(1),ld(0),ld(0),ld(1)
        for _ in range(length):
            d=-2*a*x+3*cc*x*x
            n00,n01=d*l00+l10,d*l01+l11
            n10,n11=bb*l00+ee*l10,bb*l01+ee*l11
            l00,l01,l10,l11=n00,n01,n10,n11
            x,y=1-a*x*x+cc*x*x*x+y,bb*x+ee*y
        nx,ny=states[(i+1)%segments]
        out.extend((float(x-nx),float(y-ny)))
        n00,n01=l00*m00+l01*m10,l00*m01+l01*m11
        n10,n11=l10*m00+l11*m10,l10*m01+l11*m11
        m00,m01,m10,m11=n00,n01,n10,n11
    trace=m00+m11; det=m00*m11-m01*m10
    out.append(float(trace+det+1))
    return np.asarray(out,dtype=float)



@njit(cache=True)
def residual_numba(q, period, eta, segments, b, c):
    a=q[-1]
    m00,m01,m10,m11=1.0,0.0,0.0,1.0
    out=np.empty(2*segments+1,dtype=np.float64)
    length=period//segments
    for i in range(segments):
        x=q[2*i]; y=q[2*i+1]
        l00,l01,l10,l11=1.0,0.0,0.0,1.0
        for _ in range(length):
            d=-2.0*a*x+3.0*c*x*x
            n00=d*l00+l10; n01=d*l01+l11
            n10=b*l00+eta*l10; n11=b*l01+eta*l11
            l00,l01,l10,l11=n00,n01,n10,n11
            oldx=x
            x=1.0-a*oldx*oldx+c*oldx*oldx*oldx+y
            y=b*oldx+eta*y
        j=(i+1)%segments
        out[2*i]=x-q[2*j]
        out[2*i+1]=y-q[2*j+1]
        n00=l00*m00+l01*m10; n01=l00*m01+l01*m11
        n10=l10*m00+l11*m10; n11=l10*m01+l11*m11
        m00,m01,m10,m11=n00,n01,n10,n11
    out[2*segments]=m00+m11+(m00*m11-m01*m10)+1.0
    return out

def correct(q, period, eta, segments):
    fun=lambda value: residual_numba(value,period,eta,segments,B,C)
    sol=least_squares(fun,q,max_nfev=2400,x_scale="jac",
                      ftol=1e-13,xtol=1e-13,gtol=1e-13)
    err=float(np.linalg.norm(sol.fun))
    if err>2e-7:
        raise RuntimeError(f"correção p{period}, eta={eta:+.4f}: {err:.3g}; nfev={sol.nfev}")
    return sol.x,err


def mp_flip(start,a,eta,period):
    with mp.workdps(DPS):
        x,y=(mp.mpf(float(v)) for v in start)
        aa,bb,cc,ee=map(mp.mpf,(float(a),B,C,float(eta)))
        m00,m01,m10,m11=mp.mpf(1),mp.mpf(0),mp.mpf(0),mp.mpf(1)
        for _ in range(period):
            d=-2*aa*x+3*cc*x*x
            # Product J=[[d,1],[b,eta]] times current M.
            n00,n01=d*m00+m10,d*m01+m11
            n10,n11=bb*m00+ee*m10,bb*m01+ee*m11
            m00,m01,m10,m11=n00,n01,n10,n11
            x,y=1-aa*x*x+cc*x*x*x+y,bb*x+ee*y
        trace=m00+m11; det=m00*m11-m01*m10
        return float(abs(trace+det+1)),float(det)


def metrics(q,period,eta,segments):
    a=float(q[-1]); start=np.asarray(q[:2],dtype=float)
    closure=float(np.linalg.norm(iterate(start,a,eta,period)-start))
    returns={d:float(np.linalg.norm(iterate(start,a,eta,d)-start)) for d in DIVISORS[period]}
    shoot=float(np.linalg.norm(residual(q,period,eta,segments)))
    flip,det=mp_flip(start,a,eta,period)
    if closure>3e-7 or shoot>3e-7 or min(returns.values())<=1e-6 or flip>3e-7:
        raise RuntimeError(f"auditoria p{period} eta={eta:+.4f}: closure={closure:.2g}, shooting={shoot:.2g}, flip={flip:.2g}, primitive={min(returns.values()):.2g}")
    return {"closure_error":closure,"shooting_residual":shoot,"flip_residual_mp":flip,
            "monodromy_det":det,"minimum_divisor_return":min(returns.values()),
            "return_half":returns.get(period//2,float("nan")),"minimum_period_verified":True}


def load_anchors():
    with (BASE/"transitions_v27_grid.csv").open(newline="",encoding="utf-8") as h:
        rows=list(csv.DictReader(h))
    out={}
    for p in PERIODS:
        r=next(x for x in rows if int(x["period"])==p and abs(float(x["b"])-B)<1e-12 and abs(float(x["c"])-C)<1e-12)
        q=np.asarray([float(r[f"q_{i:02d}"]) for i in range(32)]+[float(r["a_flip_16seg"])])
        out[p]=(q,float(r["a_flip_16seg"]))
    with (BASE/"summary_v32_p2048_grid.csv").open(newline="",encoding="utf-8") as h:
        rows=list(csv.DictReader(h))
    r=next(x for x in rows if abs(float(x["b"])-B)<1e-12 and abs(float(x["c"])-C)<1e-12)
    out[1024]=(None,float(r["a1024"]))
    return out


def seed_for(qbase,abase,lower,upper,period,eta):
    aseed=(lower+upper)/2
    state=qbase[:2].copy()
    for _ in range(BURN_IN):
        state=step(state,aseed,eta)
        if not np.all(np.isfinite(state)): raise FloatingPointError("semente divergiu")
    start=state.copy(); orbit=[]; length=period//SEGMENTS
    for _ in range(SEGMENTS):
        orbit.append(state.copy())
        state=iterate(state,aseed,eta,length)
    closure=float(np.linalg.norm(state-start))
    half=float(np.linalg.norm(iterate(start,aseed,eta,period//2)-start))
    if closure>2e-2 or half<1e-6:
        raise RuntimeError(f"semente p{period} eta={eta:+.4f} inválida: fechamento={closure:.2g}, retorno metade={half:.2g}")
    return np.asarray([v for pair in orbit for v in pair]+[aseed]),aseed,closure,half


def run():
    anchors=load_anchors(); transitions=[]; summaries=[]; audits=[]; failures=[]
    for eta in ETAS:
        exact={}
        for period in PERIODS:
            qbase,abase=anchors[period]
            if eta==0.0:
                qseed=qbase.copy(); seed_a=abase; seed_closure=0.0
                seed_half=float(np.linalg.norm(iterate(qseed[:2],seed_a,eta,period//2)-qseed[:2]))
            else:
                # Retoma a órbita já auditada em eta=±0.01 (v3.4), reduzindo
                # o caminho de continuação e o custo térmico do equipamento.
                with (BASE/"transitions_v34_memory.csv").open(newline="",encoding="utf-8") as h:
                    prior=next(r for r in csv.DictReader(h) if int(r["period"])==period and abs(float(r["eta"])-np.sign(eta)*0.01)<1e-12)
                qprior=np.asarray([float(prior[f"q_{i:02d}"]) for i in range(32)]+[float(prior["a_flip_16seg"])])
                start_eta=float(prior["eta"])
                q8seed=np.asarray([v for i in range(8) for v in qprior[4*i:4*i+2].tolist()]+[qprior[-1]])
                seed_a=float(q8seed[-1]); seed_closure=0.0
                step_size=0.00025 if eta > 0 and period != 128 else (0.00025 if period == 512 else 0.00125)
                steps=max(1,round(abs(eta-start_eta)/step_size))
                for stage in np.linspace(start_eta,eta,steps+1)[1:]:
                    q8seed,_=correct(q8seed,period,float(stage),8)
                seed_a=float(q8seed[-1])
                state=q8seed[:2].copy(); q16values=[]; half_length=period//16
                for _ in range(16):
                    q16values.extend(state.tolist()); state=iterate(state,seed_a,eta,half_length)
                qseed=np.asarray(q16values+[seed_a])
                seed_half=float(np.linalg.norm(iterate(qseed[:2],seed_a,eta,period//2)-qseed[:2]))
            q16,correction=correct(qseed,period,eta,16)
            m16=metrics(q16,period,eta,16)
            # Independent 8-segment reconstruction from the corrected orbit.
            start=q16[:2]; a=float(q16[-1]); orbit=[]; state=start.copy(); length=period//8
            for _ in range(8):
                orbit.extend(state.tolist()); state=iterate(state,a,eta,length)
            q8,correction8=correct(np.asarray(orbit+[a]),period,eta,8)
            m8=metrics(q8,period,eta,8)
            spread=abs(float(q8[-1])-a)
            if spread>2e-7: raise RuntimeError(f"auditoria 8/16 divergente p{period}, eta={eta}: {spread:.3g}")
            exact[period]=a
            row={"eta":eta,"b":B,"c":C,"period":period,"a_flip_16seg":a,
                 "seed_parameter":seed_a,"seed_closure":seed_closure,"seed_return_half":seed_half,
                 "correction_residual":correction,"segment_spread":spread,**m16}
            row.update({f"q_{i:02d}":float(v) for i,v in enumerate(q16[:-1])})
            transitions.append(row)
            audits.append({"eta":eta,"period":period,"status":"validated",**row,
                           "a_flip_8seg":float(q8[-1]),"correction_8seg":correction8,
                           **{f"{k}_8seg":v for k,v in m8.items()}})
            print(f"eta={eta:+.3f} p{period}: a={a:.14f}, 8/16={spread:.2e}, flip={m16['flip_residual_mp']:.2e}",flush=True)
        d1=(exact[256]-exact[128])/(exact[512]-exact[256])
        summaries.append({"eta":eta,"a128":exact[128],"a256":exact[256],"a512":exact[512],
                          "delta128_256_512":d1,"relative_to_feigenbaum_pct":(d1/4.66920160910299-1)*100})
        print(f"eta={eta:+.3f}: delta(128,256,512)={d1:.12f}",flush=True)
        for name,data in (("transitions_v38_memory.csv",transitions),("audits_v38_memory.csv",audits),
                          ("summary_v38_memory.csv",summaries),("failures_v38_memory.csv",failures)):
            with (BASE/name).open("w",newline="",encoding="utf-8") as h:
                fields=list(dict.fromkeys(k for row in data for k in row))
                w=csv.DictWriter(h,fieldnames=fields); w.writeheader(); w.writerows(data)
    for name,data in (("transitions_v38_memory.csv",transitions),("audits_v38_memory.csv",audits),
                      ("summary_v38_memory.csv",summaries),("failures_v38_memory.csv",failures)):
        with (BASE/name).open("w",newline="",encoding="utf-8") as h:
            fields=list(dict.fromkeys(k for row in data for k in row))
            w=csv.DictWriter(h,fieldnames=fields); w.writeheader(); w.writerows(data)
    print(f"CONCLUÍDO: {len(summaries)}/{len(ETAS)} eta; {len(audits)} auditorias; falhas={len(failures)}",flush=True)

if __name__=="__main__": run()
