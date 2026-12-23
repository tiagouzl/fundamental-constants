import pytest

from experiments.fundamental_constants.fce_v05 import (
    make_profile,
    run_blind_experiment,
)
from experiments.fundamental_constants.fce_v04 import discover_order


@pytest.mark.parametrize("order", [2, 4, 6])
@pytest.mark.parametrize("asymmetry", [0.0, 0.18])
def test_transcendental_profile_order_is_discovered_without_metadata(order, asymmetry):
    # A função recebida não carrega um atributo de ordem para o detector.
    profile = make_profile(order, asymmetry)
    result = discover_order(profile)
    assert result.critical_point == pytest.approx(0.5, abs=3e-4)
    assert result.classified_order == order
    assert result.fit_r_squared > 0.995


def test_blind_prediction_matches_independently_analyzed_dynamics():
    rows = run_blind_experiment(doublings=4, scan_points=8_000)
    assert len(rows) == 6
    assert all(row["predicted_order"] in (2, 4, 6) for row in rows)
    assert all(row["status"] == "prediction_matches_constructed_family" for row in rows)
    assert all(row["dynamic_ratio_count"] >= 3 for row in rows)
    assert all(row["dynamic_ratio_last"] > 1.0 for row in rows)
