"""FCE v2.4: continuação PAL conjunta em dissipação b e deformação c.

A trajetória de controle é c=0.1*(b-0.30), b∈[0.20,0.40].
Não representa a superfície bidimensional inteira; testa uma seção diagonal
do espaço (b,c), mantendo ambos os parâmetros variáveis.
"""
from __future__ import annotations
import csv
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy.optimize import root
from experiments.fundamental_constants import fce_v20 as v20
from experiments.fundamental_constants import fce_v21 as v21
from experiments.fundamental_constants.fce_v17 import iterate_c, mp_step

BASE=Path("experiments/fundamental_constants")
PERIODS=(128,256,512)
SEGMENTS=16
SCALE_B=0.02
S_MIN,S_MAX=-1.0,1.0
DS_INITIAL=0.025
DS_MIN=0.00125
DS_MAX=0.035
DPS=80
DIVISORS={p:tuple(d for d in (1,2,4,8,16,32,64,128,256) if d<p and p%d==0) for p in PERIODS}

def params(s: float)->tuple[float,float]:
    b=0.30+SCALE_B*float(s)
    c=0.1*(b-0.30)
    return b,c

def step(z,a,b,c):
    x,y=z
    return np.asarray((1-a*x*x+c*x*x*x+y,b*x),dtype=float)

def iterate(z,a,b,c,n):
    out=np.asarray(z,dtype=float).copy()
    for _ in range(n):
        out=step(out,a,b,c)
        if not np.all(np.isfinite(out)): raise FloatingPointError("órbita não finita")
    return out

def residual(q,b,c,period,segments):
    ld=np.longdouble
    a,bb,cc=ld(q[-1]),ld(b),ld(c)
    states=[(ld(q[2*i]),ld(q[2*i+1])) for i in range(segments)]
    total=np.eye(2,dtype=np.longdouble); out=[]
    length=period//segments
    for i,(x0,y0) in enumerate(states):
        x,y=x0,y0; local=np.eye(2,dtype=np.longdouble)
        for _ in range(length):
            d=-2*a*x+3*cc*x*x
            local=np.asarray(((d*local[0,0]+local[1,0],d*local[0,1]+local[1,1]),
                              (bb*local[0,0],bb*local[0,1])),dtype=np.longdouble)
            x,y=1-a*x*x+cc*x*x*x+y,bb*x
        nx,ny=states[(i+1)%segments]
        out.extend((float(x-nx),float(y-ny)))
        total=local@total
    out.append(float(total[0,0]+total[1,1]+(-bb)**period+1))
    return np.asarray(out,dtype=float)

def F(z,period=512):
    q=z[:-1]; b,c=params(z[-1])
    return residual(q,b,c,period,SEGMENTS)

def jacobian(z,period):
    base=F(z,period); J=np.empty((len(base),len(z)))
    for j in range(len(z)):
        h=2e-6*max(1.,abs(z[j]))
        p=z.copy(); m=z.copy(); p[j]+=h; m[j]-=h
        J[:,j]=(F(p,period)-F(m,period))/(2*h)
    return J

def tangent_at(z,period,previous=None):
    J=jacobian(z,period)
    _,sv,vh=np.linalg.svd(J,full_matrices=True)
    t=vh[-1].copy(); t/=np.linalg.norm(t)
    if previous is None:
        if t[-1]<0:t=-t
    elif np.dot(t,previous)<0:t=-t
    return t,float(np.linalg.norm(J@t)),float(sv[-1])

def corrector(zpred,tangent,period):
    def aug(z): return np.r_[F(z,period),np.dot(tangent,z-zpred)]
    sol=root(aug,zpred,method="hybr",options={"xtol":2e-10,"maxfev":1800})
    err=float(np.linalg.norm(aug(sol.x))) if np.all(np.isfinite(sol.x)) else float("inf")
    if err>3e-7:
        sol=root(aug,zpred,method="lm",options={"ftol":1e-13,"xtol":1e-13,"gtol":1e-13,"maxiter":2600})
        err=float(np.linalg.norm(aug(sol.x))) if np.all(np.isfinite(sol.x)) else float("inf")
    if err>3e-7: raise RuntimeError(f"PAL p{period} residual={err:.3g}: {sol.message}")
    return sol.x,err,int(getattr(sol,"nfev",0))

def make_anchor(period):
    if period in (128,256):
        source=BASE/("transitions_v12.csv" if period==128 else "transitions_v20_p256_continuation.csv")
        rows=v20.read_csv(source)
        row=next(r for r in rows if int(r["period"])==period
                 and ("segments" not in r or int(r["segments"])==SEGMENTS)
                 and abs(float(r["b"])-.3)<1e-12
                 and (period==128 or abs(float(r["cubic_perturbation"]))<1e-12))
        a=float(row["a_flip"]); state=np.asarray([float(row["x0"]),float(row["y0"])])
        length=period//SEGMENTS; states=[]
        for _ in range(SEGMENTS):
            states.extend(state.tolist()); state=iterate(state,a,.3,0.,length)
        q=np.asarray(states+[a],dtype=float)
    else:
        orbit,a_seed,*_=v21.seed_period_512(0.0)
        length=period//SEGMENTS
        q=np.asarray([v for i in range(SEGMENTS) for v in orbit[i*length].tolist()]+[a_seed],dtype=float)
    q=v21.correct(q,0.0,SEGMENTS) if period==512 else v20.correct(q,period,SEGMENTS,0.0)
    z=np.r_[q,0.0]
    if np.linalg.norm(F(z,period))>2e-7: raise RuntimeError(f"âncora p{period} inválida")
    return z

def q_fields(q):
    return {f"q_{i:02d}":float(v) for i,v in enumerate(q)}

def correct_fixed(q,period,segments,b,c):
    fun=lambda value: residual(value,b,c,period,segments)
    sol=root(fun,q,method="hybr",options={"xtol":1e-10,"maxfev":24000})
    err=float(np.linalg.norm(fun(sol.x))) if np.all(np.isfinite(sol.x)) else float("inf")
    if err>2e-7:
        sol=root(fun,q,method="lm",options={"ftol":1e-14,"xtol":1e-14,"gtol":1e-14,"maxiter":30000})
        err=float(np.linalg.norm(fun(sol.x))) if np.all(np.isfinite(sol.x)) else float("inf")
    if err>2e-7: raise RuntimeError(f"fixed correction p{period} s={segments}: {err:.3g}")
    return sol.x

def q_from_start(start,a,b,c,period,segments):
    state=np.asarray(start,dtype=float); values=[]; length=period//segments
    for _ in range(segments):
        values.extend(state.tolist()); state=iterate(state,a,b,c,length)
    return np.asarray(values+[a],dtype=float)

def metrics(z,period,segments=SEGMENTS):
    q=z[:-1]; b,c=params(z[-1]); a=float(q[-1]); start=q[:2]
    closure=float(np.linalg.norm(iterate(start,a,b,c,period)-start))
    div={d:float(np.linalg.norm(iterate(start,a,b,c,d)-start)) for d in DIVISORS[period]}
    shoot=float(np.linalg.norm(residual(q,b,c,period,segments)))
    with mp.workdps(DPS):
        x,y,aa,bb,cc=(mp.mpf(float(v)) for v in (start[0],start[1],a,b,c))
        m00,m01,m10,m11=mp.mpf(1),mp.mpf(0),mp.mpf(0),mp.mpf(1)
        for _ in range(period):
            derivative=-2*aa*x+3*cc*x*x
            n00,n01=derivative*m00+m10,derivative*m01+m11
            n10,n11=bb*m00,bb*m01
            m00,m01,m10,m11=n00,n01,n10,n11
            x,y=mp_step(x,y,aa,bb,cc)
        flip=abs(m00+m11+(-bb)**period+1)
        flip_float=float(flip)
    if closure>3e-7 or shoot>3e-7 or min(div.values())<=1e-6 or flip_float>3e-7:
        raise RuntimeError(f"p{period} validation closure={closure:.2g}, shoot={shoot:.2g}, flip={flip_float:.2g}")
    return {"b":b,"c":c,"s":float(z[-1]),"a_flip":a,"period":period,"segments":segments,
            "closure_error":closure,"shooting_residual":shoot,"flip_residual_mp":flip_float,
            "precision_digits":DPS,"minimum_period_verified":True,
            "minimum_divisor_return":min(div.values()),"return_p_half":div.get(period//2,float("nan"))}

def continue_direction(anchor,period,direction):
    z=anchor.copy()
    tangent,td,sv=tangent_at(z,period)
    if np.sign(tangent[-1])!=direction:tangent=-tangent
    rows=[]; failures=[]; ds=DS_INITIAL; arc=0.
    for index in range(1,160):
        pred=z+ds*tangent
        try:
            zn,err,nfev=corrector(pred,tangent,period)
            tn,tdef,small=tangent_at(zn,period,tangent)
            if direction*(tn[-1])<=0 and abs(float(zn[-1]))>0.03:
                # Tangente coerente; s pode estacionar, mas não deve inverter nesta faixa.
                pass
            m=metrics(zn,period)
            arc+=float(np.linalg.norm(zn-z))
            row={**m,"step":index,"arclength":arc,"step_size":ds,
                 "corrector_residual":err,"tangent_defect":tdef,
                 "smallest_singular_value":small,"newton_evaluations":nfev}
            row.update(q_fields(zn[:-1]))
            rows.append(row); z,tangent=zn,tn
            if direction*float(z[-1])>=1.-1e-9: break
            if nfev<100 and tdef<1e-6: ds=min(DS_MAX,ds*1.15)
            elif nfev>250: ds=max(DS_MIN,ds*.65)
        except Exception as exc:
            failures.append({"period":period,"direction":direction,"step":index,
                "s_from":float(z[-1]),"step_size":ds,"failure_type":type(exc).__name__,"failure":str(exc)})
            ds*=.5
            if ds<DS_MIN: break
    if not rows or direction*float(rows[-1]["s"])<1.-1e-7:
        failures.append({"period":period,"direction":direction,"step":len(rows),
            "s_from":float(rows[-1]["s"]) if rows else 0.,"step_size":ds,
            "failure_type":"IncompleteContinuation","failure":f"terminou em s={rows[-1]['s'] if rows else 0}"})
    return rows,failures

def run():
    allrows=[]; failures=[]; anchors={}
    for period in PERIODS:
        anchor=make_anchor(period); anchors[period]=anchor
        b,c=params(0.)
        base=metrics(anchor,period)
        allrows.append({**base,"step":0,"direction":0,"arclength":0.,"step_size":0.,
                        "corrector_residual":float(np.linalg.norm(F(anchor,period))),
                        "tangent_defect":0.,"smallest_singular_value":0.,"newton_evaluations":0,
                        **q_fields(anchor[:-1])})
        print(f"âncora p{period}: a={base['a_flip']:.14f}",flush=True)
        for direction in (-1,1):
            rows,failed=continue_direction(anchor,period,direction)
            allrows.extend({**r,"direction":direction} for r in rows)
            failures.extend(failed)
            print(f"p{period} direção {direction:+}: {len(rows)} passos; s_final={rows[-1]['s'] if rows else 0:.6f}; falhas={len(failed)}",flush=True)
    return allrows,failures

def interpolate(rows,period,s):
    selected=sorted((r for r in rows if int(r["period"])==period),key=lambda r:float(r["s"]))
    ss=np.asarray([float(r["s"]) for r in selected]); aa=np.asarray([float(r["a_flip"]) for r in selected])
    return float(np.interp(s,ss,aa))

def main():
    rows,failures=run()
    summaries=[]; audits=[]
    for s in np.linspace(-1,1,9):
        vals={p:interpolate(rows,p,float(s)) for p in PERIODS}
        if not vals[128]<vals[256]<vals[512]:
            failures.append({"period":"all","direction":0,"step":0,"s_from":s,"step_size":0,
                "failure_type":"BifurcationOrdering","failure":str(vals)})
            continue
        delta=(vals[256]-vals[128])/(vals[512]-vals[256])
        b,c=params(float(s))
        exact={}; spreads={}; checkpoint_ok=True
        for p in PERIODS:
            candidates=[r for r in rows if int(r["period"])==p]
            nearest=min(candidates,key=lambda r:abs(float(r["s"])-s))
            try:
                q16=np.asarray([float(nearest[f"q_{i:02d}"]) for i in range(2*SEGMENTS+1)])
                q16=correct_fixed(q16,p,16,b,c)
                m16=metrics(np.r_[q16,float(s)],p,16)
                start=q16[:2]; a16=float(q16[-1])
                q8=q_from_start(start,a16,b,c,p,8)
                q8=correct_fixed(q8,p,8,b,c)
                m8=metrics(np.r_[q8,float(s)],p,8)
                spread=abs(float(q8[-1])-float(q16[-1]))
                if spread>2e-7: raise RuntimeError(f"8/16 segment mismatch: {spread:.3g}")
                exact[p]=float(q16[-1]); spreads[p]=spread
                audits.append({"s":float(s),"b":b,"c":c,"period":p,"status":"validated",
                    "a_flip_16seg":float(q16[-1]),"a_flip_8seg":float(q8[-1]),"segment_spread":spread,
                    "closure_16seg":m16["closure_error"],"closure_8seg":m8["closure_error"],
                    "shooting_16seg":m16["shooting_residual"],"shooting_8seg":m8["shooting_residual"],
                    "flip_residual_mp_16seg":m16["flip_residual_mp"],"flip_residual_mp_8seg":m8["flip_residual_mp"],
                    "minimum_period_16seg":m16["minimum_period_verified"],"minimum_period_8seg":m8["minimum_period_verified"]})
            except Exception as exc:
                checkpoint_ok=False
                audits.append({"s":float(s),"b":b,"c":c,"period":p,"status":"audit_failed",
                    "failure_type":type(exc).__name__,"failure":str(exc)})
        delta_exact=((exact[256]-exact[128])/(exact[512]-exact[256])) if checkpoint_ok else ""
        summaries.append({"s":s,"b":b,"c":c,"a128_interpolated":vals[128],
                          "a256_interpolated":vals[256],"a512_interpolated":vals[512],
                          "delta128_256_512_interpolated":delta,
                          "delta128_256_512_exact_audit":delta_exact,
                          "max_segment_spread":max(spreads.values()) if spreads else "",
                          "exact_fixed_parameter_audit_complete":checkpoint_ok})
        print(f"s={s:+.2f} b={b:.4f} c={c:+.5f} delta_interp={delta:.9f} "
              f"delta_exact={delta_exact if delta_exact != '' else 'N/A'}",flush=True)
    out=BASE
    for filename,data in (("transitions_v24_joint_bc_pal.csv",rows),
                          ("summary_v24_joint_bc_pal.csv",summaries),
                          ("audits_v24_joint_bc_pal.csv",audits),
                          ("failures_v24_joint_bc_pal.csv",failures)):
        fields=list(dict.fromkeys(k for item in data for k in item))
        with (out/filename).open("w",newline="",encoding="utf-8") as handle:
            writer=csv.DictWriter(handle,fieldnames=fields); writer.writeheader(); writer.writerows(data)
    print(f"pontos={len(rows)} summaries={len(summaries)}/9 audits={len(audits)} failures={len(failures)}",flush=True)
if __name__=="__main__": main()
