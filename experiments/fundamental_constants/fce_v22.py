"""FCE v2.2: varredura densa e recuperação independente do ramo p512."""
from pathlib import Path
import numpy as np
from experiments.fundamental_constants import fce_v20 as v20
from experiments.fundamental_constants import fce_v21 as v21
from experiments.fundamental_constants.fce_v17 import B, iterate_c
BASE=Path("experiments/fundamental_constants")
C_VALUES=[round(-0.010+i*0.0005,9) for i in range(41)]
CHECKPOINTS={0,10,20,30,40}

def make_q(orbit,segments,a):
    length=512//segments
    states=[orbit[i*length] for i in range(segments)]
    return np.asarray([v for state in states for v in state]+[a],dtype=float)

def light_validate(q,c,segments):
    a=float(q[-1]); start=q[:2]
    closure=float(np.linalg.norm(iterate_c(start,a,B,c,512)-start))
    ds={d:float(np.linalg.norm(iterate_c(start,a,B,c,d)-start))
        for d in (1,2,4,8,16,32,64,128,256)}
    residual=float(np.linalg.norm(v21.residual_fast(q,c,512,segments)))
    if closure>2e-7 or residual>2e-7 or min(ds.values())<=1e-6:
        raise RuntimeError(f"validação falhou c={c:+.4f}, s={segments}: closure={closure:.3g}, res={residual:.3g}, min={min(ds.values()):.3g}")
    return {"closure_error_direct":closure,"multiple_shooting_residual_fast":residual,
        "minimum_period_verified":True,"minimum_divisor_return_distance":min(ds.values()),
        "return_distance_p256":ds[256]}

def solve_at(c):
    orbit,a_seed,e512,e256=v21.seed_period_512(c)
    outputs=[]
    for segments in (8,16):
        q=v21.correct(make_q(orbit,segments,a_seed),c,segments)
        row=light_validate(q,c,segments)
        row.update({"b":B,"cubic_perturbation":c,"period":512,"segments":segments,
            "a_flip":float(q[-1]),"x0":float(q[0]),"y0":float(q[1]),
            "seed_parameter":a_seed,"seed_error_p512":e512,"seed_error_p256":e256})
        if segments==8 and C_VALUES.index(c) in CHECKPOINTS:
            audited=v21.validate_512(q,c,segments)
            row.update({"multiple_shooting_residual":audited["multiple_shooting_residual"],
                "flip_residual_mp":audited["flip_residual_mp"],"precision_decimal_digits":audited["precision_decimal_digits"]})
        else:
            row.update({"multiple_shooting_residual":"","flip_residual_mp":"","precision_decimal_digits":""})
        outputs.append(row)
    spread=abs(outputs[0]["a_flip"]-outputs[1]["a_flip"])
    if spread>2e-7: raise RuntimeError(f"segmentações discordam em c={c:+.4f}: {spread:.3g}")
    for row in outputs: row["segment_spread"]=spread
    return outputs

def analyze():
    transitions=[]; summaries=[]; failures=[]
    anchors=v20.read_csv(BASE/"transitions_v20_p256_continuation.csv")
    for i,c in enumerate(C_VALUES):
        try:
            pair=solve_at(c); transitions.extend(pair)
            p={}
            for period in (128,256):
                found=[r for r in anchors if int(r["period"])==period and int(r["segments"])==8
                    and abs(float(r["cubic_perturbation"])-c)<1e-10]
                if len(found)!=1: raise RuntimeError(f"âncora p{period} ausente")
                p[period]=float(found[0]["a_flip"])
            a128,a256,a512=p[128],p[256],pair[0]["a_flip"]
            if not a128<a256<a512: raise RuntimeError("ordem de bifurcações inválida")
            delta=(a256-a128)/(a512-a256)
            summaries.append({"b":B,"cubic_perturbation":c,"a128":a128,"a256":a256,
                "a512":a512,"delta_128_256_512":delta,"segment_spread":pair[0]["segment_spread"],
                "independent_seed_recovery":True,"minimum_period_verified":True})
            print(f"c={c:+.4f} a512={a512:.14f} delta={delta:.9f} spread={pair[0]['segment_spread']:.2e}",flush=True)
        except Exception as exc:
            failures.append({"cubic_perturbation":c,"last_stage":"independent p512 recovery",
                "failure_type":type(exc).__name__,"failure":str(exc)})
            print(f"FALHA c={c:+.4f}: {type(exc).__name__}: {exc}",flush=True)
    return transitions,summaries,failures

def main():
    tr,sm,fa=analyze()
    v20.write_csv(BASE/"transitions_v22_p512_grid.csv",tr)
    v20.write_csv(BASE/"summary_v22_p512_grid.csv",sm)
    v20.write_csv(BASE/"failures_v22_p512_grid.csv",fa)
    print(f"{len(tr)} soluções individuais; {len(sm)}/41 pontos completos; {len(fa)} falhas",flush=True)
if __name__=="__main__": main()

