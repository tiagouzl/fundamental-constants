"""Testes do detector de universalidade do Fundamental Constants Engine."""

import pytest

from experiments.fundamental_constants.fce_v01 import (
    MAPS,
    analyze_map,
    find_superstable_parameter,
)


def test_first_superstable_period_doubling_parameters_are_recovered():
    quadratic = MAPS["quadratic"]
    sine = MAPS["sine"]
    assert find_superstable_parameter(quadratic, 2, 2.0) == pytest.approx(
        3.2360679775, abs=1e-9
    )
    assert find_superstable_parameter(sine, 2, 0.5) == pytest.approx(
        0.7777337662, abs=1e-9
    )


def test_two_distinct_maps_approach_same_feigenbaum_ratio():
    quadratic = analyze_map(MAPS["quadratic"], doublings=6, scan_points=20_000)
    sine = analyze_map(MAPS["sine"], doublings=6, scan_points=20_000)
    q_ratio = quadratic[-1]["delta_ratio"]
    s_ratio = sine[-1]["delta_ratio"]
    assert q_ratio == pytest.approx(4.6692, abs=0.02)
    assert s_ratio == pytest.approx(4.6692, abs=0.02)
    assert abs(q_ratio - s_ratio) < 0.01


def test_invalid_period_is_rejected():
    with pytest.raises(ValueError, match="potência de dois"):
        find_superstable_parameter(MAPS["quadratic"], 3, 2.0)


def test_quartic_critical_point_belongs_to_a_distinct_universality_class():
    quadratic = analyze_map(MAPS["quadratic"], doublings=6, scan_points=30_000)
    sine = analyze_map(MAPS["sine"], doublings=6, scan_points=30_000)
    quartic = analyze_map(MAPS["quartic"], doublings=6, scan_points=30_000)

    quadratic_delta = quadratic[-1]["delta_ratio"]
    sine_delta = sine[-1]["delta_ratio"]
    quartic_delta = quartic[-1]["delta_ratio"]

    # Os dois máximos quadráticos convergem para a mesma classe.
    assert quadratic_delta == pytest.approx(sine_delta, abs=0.01)
    # O máximo quarticamente plano converge para outra constante.
    assert quartic_delta == pytest.approx(7.2847, abs=0.03)
    assert abs(quartic_delta - quadratic_delta) > 2.0


def test_quartic_estimate_is_stable_when_scan_resolution_changes():
    coarse = analyze_map(MAPS["quartic"], doublings=6, scan_points=20_000)[-1]["delta_ratio"]
    fine = analyze_map(MAPS["quartic"], doublings=6, scan_points=50_000)[-1]["delta_ratio"]
    assert coarse == pytest.approx(fine, abs=1e-8)
