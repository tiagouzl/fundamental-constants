import math

import pytest

from experiments.fundamental_constants.fce_v01 import return_error
from experiments.fundamental_constants.fce_v06 import (
    _analyze_corrected,
    make_case,
    run_ensemble,
)


@pytest.mark.parametrize("order", [2, 4, 6])
@pytest.mark.parametrize("seed", [211, 212])
def test_random_smooth_deformations_preserve_detected_critical_order(order, seed):
    from experiments.fundamental_constants.fce_v04 import discover_order

    profile, _ = make_case(order, seed)
    result = discover_order(profile)
    assert result.classified_order == order
    assert result.fit_r_squared > 0.99
    assert result.critical_point == pytest.approx(0.5, abs=3e-4)


def test_corrected_root_search_rejects_divisor_roots():
    _, definition = make_case(2, 211)
    rows = _analyze_corrected(definition, doublings=4, scan_points=12000)
    assert [row["period"] for row in rows] == [1, 2, 4, 8, 16]
    for row in rows[1:]:
        parameter = row["parameter"]
        period = row["period"]
        assert abs(return_error(definition, parameter, period)) < 1e-7
        assert abs(return_error(definition, parameter, period // 2)) > 1e-7


def test_ensemble_separates_critical_orders_and_is_robust_to_global_shape():
    rows, summary, convergence = run_ensemble(
        seeds=3, first_seed=300, doublings=5, scan_points=12000
    )
    assert len(rows) == 9
    assert all(row["status"] == "classified" for row in rows)
    means = {row["order"]: row["mean_last_ratio"] for row in summary}
    assert means[2] < means[4] < means[6]
    assert len(convergence) == 3 * 4
    assert all(math.isfinite(row["coefficient_of_variation"]) for row in convergence)
