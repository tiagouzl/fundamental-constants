import csv
from itertools import pairwise
from pathlib import Path

BASE=Path("experiments/fundamental_constants")

def read(name):
    with (BASE/name).open(newline="",encoding="utf-8") as f:
        return list(csv.DictReader(f))

def test_v23_is_a_genuine_pseudo_arclength_branch():
    rows=read("transitions_v23_p512_pseudo_arclength.csv")
    assert len(rows)>=25
    pal=[r for r in rows if r.get("endpoint_projection")!="True"]
    endpoints=[r for r in rows if r.get("endpoint_projection")=="True"]
    cs=[float(r["c"]) for r in pal]
    assert abs(cs[0]+.01)<1e-12
    assert cs[-1]>=.01
    assert all(b>a for a,b in pairwise(cs))
    assert len(endpoints)==1 and abs(float(endpoints[0]["c"])-.01)<1e-12
    assert all(float(r["corrector_residual"])<3e-7 for r in rows)
    assert all(float(r["tangent_defect"])<1e-7 for r in rows)
    assert all(r["minimum_period_verified"]=="True" for r in rows)
    assert all(float(r["return_distance_p256"])>1e-6 for r in rows)
    assert all(float(r["q_00"])==float(r["q_00"]) for r in rows)

def test_v23_checkpoint_audits_match_independent_v22_grid():
    rows=read("audits_v23_p512_pseudo_arclength.csv")
    assert len(rows)==11
    assert max(abs(float(r["interpolation_difference_from_v22"])) for r in rows)<2e-7
    assert max(float(r["segment_spread"]) for r in rows)<2e-7
    assert all(r["minimum_period_8seg"]=="True" and r["minimum_period_16seg"]=="True" for r in rows)

def test_v23_has_five_80_digit_floquet_audits():
    rows=read("audits_v23_p512_pseudo_arclength.csv")
    audited=[r for r in rows if r["mp_audit_8seg"]=="True"]
    assert len(audited)==5
    assert all(int(r["precision_decimal_digits"])==80 for r in audited)
    assert all(float(r["flip_residual_mp_8seg"])<2e-7 for r in audited)
    assert all(float(r["flip_residual_mp_16seg"])<2e-7 for r in audited)

def test_v23_failure_log_is_empty():
    assert read("failures_v23_p512_pseudo_arclength.csv")==[]

