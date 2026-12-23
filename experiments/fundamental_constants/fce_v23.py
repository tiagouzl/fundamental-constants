"""FCE v2.3: pseudo-arclength continuation of the p512 flip branch."""
from __future__ import annotations
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import root
from experiments.fundamental_constants import fce_v20 as v20
from experiments.fundamental_constants import fce_v21 as v21
from experiments.fundamental_constants.fce_v17 import B, iterate_c

BASE=Path("experiments/fundamental_constants")
PERIOD=512
SEGMENTS=8
C_MIN=-0.010
C_MAX=0.010
C_SCALE=0.010
DS_INITIAL=0.05
DS_MIN=0.00625
DS_MAX=0.075
MAX_STEPS=180
TARGETS=[round(-.010+i*.002,9) for i in range(11)]

def state_fields(z):
    return {f"q_{i:02d}":float(value) for i,value in enumerate(z[:-1])}

def F(z):
    q=z[:-1]
    c=float(z[-1]*C_SCALE)
    return v21.residual_fast(q,c,PERIOD,SEGMENTS)

def jacobian(z):
    """Jacobiana central em coordenadas escaladas (c/C_SCALE)."""
    z=np.asarray(z,dtype=float)
    base=F(z)
    J=np.empty((len(base),len(z)),dtype=float)
    for j in range(len(z)):
        h=2e-6*max(1.0,abs(z[j]))
        plus=z.copy(); minus=z.copy()
        plus[j]+=h; minus[j]-=h
        J[:,j]=(F(plus)-F(minus))/(2*h)
    return J

def tangent_at(z,previous=None):
    J=jacobian(z)
    _,singular,vh=np.linalg.svd(J,full_matrices=True)
    t=vh[-1].copy()
    t/=np.linalg.norm(t)
    if previous is None:
        if t[-1]<0: t=-t
    elif np.dot(t,previous)<0:
        t=-t
    defect=float(np.linalg.norm(J@t))
    return t,defect,float(singular[-1])

def corrector(zpred,tangent):
    def augmented(z):
        return np.concatenate((F(z),[np.dot(tangent,z-zpred)]))
    sol=root(augmented,zpred,method="hybr",options={"xtol":2e-10,"maxfev":1600})
    err=float(np.linalg.norm(augmented(sol.x))) if np.all(np.isfinite(sol.x)) else float("inf")
    if err>3e-7:
        sol=root(augmented,zpred,method="lm",options={"ftol":1e-13,"xtol":1e-13,
                    "gtol":1e-13,"maxiter":2500})
        err=float(np.linalg.norm(augmented(sol.x))) if np.all(np.isfinite(sol.x)) else float("inf")
    if err>3e-7:
        raise RuntimeError(f"PAL corrector residual={err:.3g}; solver={sol.message}")
    return sol.x,err,int(getattr(sol,"nfev",0))

def primitive_metrics(z,segments=SEGMENTS):
    q=z[:-1]; c=float(z[-1]*C_SCALE); a=float(q[-1]); start=q[:2]
    closure=float(np.linalg.norm(iterate_c(start,a,B,c,PERIOD)-start))
    ds={d:float(np.linalg.norm(iterate_c(start,a,B,c,d)-start))
        for d in (1,2,4,8,16,32,64,128,256)}
    residual=float(np.linalg.norm(v21.residual_fast(q,c,PERIOD,segments)))
    if closure>3e-7 or residual>3e-7 or min(ds.values())<=1e-6:
        raise RuntimeError(f"órbita p512 inválida: closure={closure:.3g}, res={residual:.3g}, min={min(ds.values()):.3g}")
    return {"closure_error_direct":closure,"multiple_shooting_residual_fast":residual,
        "minimum_period_verified":True,"minimum_divisor_return_distance":min(ds.values()),
        "return_distance_p256":ds[256]}

def make_anchor():
    orbit,a_seed,e512,e256=v21.seed_period_512(C_MIN)
    length=PERIOD//SEGMENTS
    states=[orbit[i*length] for i in range(SEGMENTS)]
    q=np.asarray([v for state in states for v in state]+[a_seed],dtype=float)
    q=v21.correct(q,C_MIN,SEGMENTS)
    z=np.concatenate((q,[C_MIN/C_SCALE]))
    return z,{"seed_parameter":a_seed,"seed_error_p512":e512,"seed_error_p256":e256}

def run():
    z,seed=make_anchor()
    tangent,tdefect,smin=tangent_at(z)
    rows=[]; failures=[]; ds=DS_INITIAL
    first={"step":0,"c":C_MIN,"a_flip":float(z[-2]),"arclength":0.0,
           "step_size":ds,"corrector_residual":float(np.linalg.norm(F(z))),
           "tangent_defect":tdefect,"smallest_singular_value":smin,
           "newton_evaluations":0,"segments":SEGMENTS,**primitive_metrics(z),**state_fields(z),**seed}
    rows.append(first)
    arclength=0.0
    print(f"anchor c={C_MIN:+.5f} a={z[-2]:.14f} tangent_c={tangent[-1]:+.6f}",flush=True)
    for step in range(1,MAX_STEPS+1):
        zpred=z+ds*tangent
        try:
            znew,cerr,nfev=corrector(zpred,tangent)
            tnew,td,smin=tangent_at(znew,tangent)
            cnew=float(znew[-1]*C_SCALE)
            if cnew < C_MIN-2e-5:
                raise RuntimeError(f"ramo retornou abaixo do início: c={cnew}")
            metrics=primitive_metrics(znew)
            arclength+=float(np.linalg.norm(znew-z))
            row={"step":step,"c":cnew,"a_flip":float(znew[-2]),"arclength":arclength,
                 "step_size":ds,"corrector_residual":cerr,"tangent_defect":td,
                 "smallest_singular_value":smin,"newton_evaluations":nfev,
                 "tangent_c":float(tnew[-1]),"segments":SEGMENTS,**metrics,**state_fields(znew)}
            rows.append(row)
            z,tangent=znew,tnew
            if nfev<100 and td<1e-6: ds=min(DS_MAX,ds*1.15)
            elif nfev>250: ds=max(DS_MIN,ds*.65)
            if step%5==0 or cnew>=C_MAX:
                print(f"step={step:03d} c={cnew:+.6f} a={z[-2]:.14f} ds={ds:.4f} nfev={nfev} tangent_c={tangent[-1]:+.4f}",flush=True)
            if cnew>=C_MAX:
                break
        except Exception as exc:
            failures.append({"step":step,"c_from":float(z[-1]*C_SCALE),"step_size":ds,
                "failure_type":type(exc).__name__,"failure":str(exc)})
            ds*=.5
            print(f"retry step={step} c={z[-1]*C_SCALE:+.6f} ds={ds:.5f}: {exc}",flush=True)
            if ds<DS_MIN:
                break
    if len(rows)>1 and rows[-1]["c"]>C_MAX:
        # Projeção final curta no hiperplano c=C_MAX, partindo do último ponto PAL.
        q=v21.correct(z[:-1],C_MAX,SEGMENTS)
        z=np.concatenate((q,[C_MAX/C_SCALE]))
        metrics=primitive_metrics(z)
        t,tdefect,smin=tangent_at(z,tangent)
        rows.append({"step":len(rows),"c":C_MAX,"a_flip":float(q[-1]),
            "arclength":arclength,"step_size":0.0,"corrector_residual":float(np.linalg.norm(F(z))),
            "tangent_defect":tdefect,"smallest_singular_value":smin,
            "newton_evaluations":0,"tangent_c":float(t[-1]),"segments":SEGMENTS,
            "endpoint_projection":True,**metrics,**state_fields(z)})
    if rows[-1]["c"] < C_MAX-1e-8:
        failures.append({"step":len(rows),"c_from":rows[-1]["c"],"step_size":ds,
            "failure_type":"IncompleteContinuation","failure":f"terminou em c={rows[-1]['c']:.9f}, alvo={C_MAX}"})
    return rows,failures

def audit_checkpoints(rows):
    audits=[]
    mp_targets={-0.010,-0.006,0.0,0.006,0.010}
    anchors=v20.read_csv(BASE/"summary_v22_p512_grid.csv")
    ordered=sorted(rows,key=lambda r:float(r["c"]))
    cs=np.asarray([float(r["c"]) for r in ordered])
    aa=np.asarray([float(r["a_flip"]) for r in ordered])
    for target in TARGETS:
        interpolated=float(np.interp(target,cs,aa))
        independent=next(r for r in anchors
            if abs(float(r["cubic_perturbation"])-target)<1e-10)
        nearest=min(ordered,key=lambda r:abs(float(r["c"])-target))
        c=float(nearest["c"])
        q8=np.asarray([float(nearest[f"q_{i:02d}"]) for i in range(17)],dtype=float)
        row8=primitive_metrics(np.concatenate((q8,[c/C_SCALE])),8)
        q16=v20.vector_from_state(512,16,q8[:2],float(q8[-1]),c)
        q16=v21.correct(q16,c,16)
        row16=primitive_metrics(np.concatenate((q16,[c/C_SCALE])),16)
        spread=abs(float(q8[-1])-float(q16[-1]))
        if spread>2e-7:
            raise RuntimeError(f"segmentações PAL discordam em c={c:+.6f}: {spread:.3g}")
        mp8=mp16=""
        if min(abs(target-v) for v in mp_targets)<1e-12:
            mp8=v21.validate_512(q8,c,8)
            mp16=v21.validate_512(q16,c,16)
        audits.append({"target_c":target,"nearest_pal_c":c,"interpolated_pal_a512":interpolated,
            "pal_point_a512":float(q8[-1]),"a512_16seg":float(q16[-1]),
            "segment_spread":spread,"v22_independent_a512":float(independent["a512"]),
            "interpolation_difference_from_v22":interpolated-float(independent["a512"]),
            "residual_8seg":row8["multiple_shooting_residual_fast"],
            "residual_16seg":row16["multiple_shooting_residual_fast"],
            "closure_8seg":row8["closure_error_direct"],"closure_16seg":row16["closure_error_direct"],
            "minimum_period_8seg":row8["minimum_period_verified"],
            "minimum_period_16seg":row16["minimum_period_verified"],
            "return_p256_8seg":row8["return_distance_p256"],
            "return_p256_16seg":row16["return_distance_p256"],
            "mp_audit_8seg":bool(mp8),"mp_audit_16seg":bool(mp16),
            "flip_residual_mp_8seg":mp8["flip_residual_mp"] if mp8 else "",
            "flip_residual_mp_16seg":mp16["flip_residual_mp"] if mp16 else "",
            "precision_decimal_digits":80 if mp8 else ""})
    return audits

def write(path,rows,header):
    if rows:
        with path.open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
            w.writeheader(); w.writerows(rows)
    else: path.write_text(header+"\n",encoding="utf-8")

def main():
    rows,failures=run()
    audits=audit_checkpoints(rows) if rows else []
    write(BASE/"transitions_v23_p512_pseudo_arclength.csv",rows,"step,c,a_flip")
    write(BASE/"audits_v23_p512_pseudo_arclength.csv",audits,"target_c,nearest_pal_c,pal_a512,v22_independent_a512")
    write(BASE/"failures_v23_p512_pseudo_arclength.csv",failures,"step,c_from,step_size,failure_type,failure")
    print(f"PAL points={len(rows)}; checkpoint comparisons={len(audits)}; failures={len(failures)}",flush=True)
    if rows: print(f"range c={rows[0]['c']:+.8f}..{rows[-1]['c']:+.8f}; a={rows[0]['a_flip']:.14f}..{rows[-1]['a_flip']:.14f}",flush=True)
if __name__=="__main__": main()

