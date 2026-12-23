import csv
from pathlib import Path
import pytest
BASE=Path("experiments/fundamental_constants")
def read(name):
    with (BASE/name).open(newline="",encoding="utf-8") as f: return list(csv.DictReader(f))
def test_v22_dense_grid_has_41_complete_points():
    p=BASE/"summary_v22_p512_grid.csv"
    if not p.exists(): pytest.skip("execute FCE v2.2 primeiro")
    rows=read(p.name)
    assert len(rows)==41
    assert {float(r["cubic_perturbation"]) for r in rows}=={round(-.01+i*.0005,9) for i in range(41)}
    assert all(r["independent_seed_recovery"]=="True" and r["minimum_period_verified"]=="True" for r in rows)
    assert all(float(r["a128"])<float(r["a256"])<float(r["a512"]) for r in rows)
def test_v22_two_segmentations_agree_at_every_grid_point():
    p=BASE/"transitions_v22_p512_grid.csv"
    if not p.exists(): pytest.skip("execute FCE v2.2 primeiro")
    rows=read(p.name)
    assert len(rows)==82
    assert {int(r["segments"]) for r in rows}=={8,16}
    assert all(r["minimum_period_verified"]=="True" for r in rows)
    assert all(float(r["return_distance_p256"])>1e-6 for r in rows)
    assert all(float(r["segment_spread"])<2e-7 for r in rows)
    for c in {float(r["cubic_perturbation"]) for r in rows}:
        pair=[r for r in rows if float(r["cubic_perturbation"])==c]
        assert len(pair)==2
        assert abs(float(pair[0]["a_flip"])-float(pair[1]["a_flip"]))<2e-7
def test_v22_five_points_have_mp_floquet_audit():
    rows=read("transitions_v22_p512_grid.csv")
    audited=[r for r in rows if r["segments"]=="8" and r["flip_residual_mp"]]
    assert len(audited)==5
    assert all(float(r["flip_residual_mp"])<2e-7 for r in audited)
    assert all(int(r["precision_decimal_digits"])==80 for r in audited)
def test_v22_failure_log_is_empty():
    p=BASE/"failures_v22_p512_grid.csv"
    if not p.exists(): pytest.skip("execute FCE v2.2 primeiro")
    assert read(p.name)==[]

