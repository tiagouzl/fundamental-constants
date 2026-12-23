import csv
from pathlib import Path

import numpy as np

# Import normal (nao spec_from_file_location): o njit(cache=True) do
# residual_numba precisa do modulo registrado em sys.modules.
from experiments.fundamental_constants import fce_v40 as _FCE

BASE = Path("experiments/fundamental_constants")
B, C = _FCE.B, _FCE.C
residual, residual_numba = _FCE.residual, _FCE.residual_numba
VERSIONS = (36, 37, 38, 39, 40)


def read(name):
    with (BASE / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_v36_to_v40_have_thirty_validated_orbits():
    audits = [row for version in VERSIONS for row in read(f"audits_v{version}_memory.csv")]
    assert len(audits) == 30
    assert {float(row["eta"]) for row in audits} == {
        -0.3, -0.2, -0.1, -0.05, -0.02, 0.02, 0.05, 0.1, 0.2, 0.3
    }
    assert {int(row["period"]) for row in audits} == {128, 256, 512}
    for row in audits:
        assert row["status"] == "validated"
        assert float(row["closure_error"]) < 3e-7
        assert float(row["shooting_residual"]) < 3e-7
        assert float(row["flip_residual_mp"]) < 3e-7
        assert float(row["minimum_divisor_return"]) > 1e-6
        assert float(row["segment_spread"]) < 2e-7
        assert float(row["flip_residual_mp_8seg"]) < 3e-7


def test_feigenbaum_ratio_remains_near_constant_through_eta_plus_minus_03():
    summaries = [row for version in VERSIONS for row in read(f"summary_v{version}_memory.csv")]
    assert len(summaries) == 10
    deltas = [float(row["delta128_256_512"]) for row in summaries]
    assert min(deltas) > 4.66917
    assert max(deltas) < 4.66919
    assert max(deltas) - min(deltas) < 6e-6
    assert all(abs(float(row["relative_to_feigenbaum_pct"])) < 0.001 for row in summaries)


def test_numba_residual_matches_longdouble_reference():
    row = next(
        row
        for row in read("transitions_v40_memory.csv")
        if float(row["eta"]) == -0.3 and int(row["period"]) == 512
    )
    q = np.asarray([float(row[f"q_{i:02d}"]) for i in range(32)] + [float(row["a_flip_16seg"])])
    reference = residual(q, 512, -0.3, 16)
    compiled = residual_numba(q, 512, -0.3, 16, B, C)
    assert np.max(np.abs(reference - compiled)) < 1e-9
