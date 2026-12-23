import pytest

from experiments.fundamental_constants.fce_v08 import (
    CASES, analyze_case, floquet_multipliers, step,
)


def test_heterogeneous_asymmetric_map_does_not_preserve_the_diagonal():
    case = CASES[0]
    x_next, y_next = step(0.4, 0.4, 3.4, case)
    assert abs(x_next - y_next) > 1e-4
    assert case.forward_coupling != case.reverse_coupling
    assert case.fixed_parameter != 3.4


@pytest.mark.parametrize("case", CASES)
def test_asymmetric_coupled_map_exhibits_a_period_doubling_cascade(case):
    transitions, ratios = analyze_case(case, scan_points=1601)
    assert [(row["from_period"], row["to_period"]) for row in transitions] == [
        (2, 4), (4, 8), (8, 16)
    ]
    assert len(ratios) == 1
    assert 4.4 < ratios[0]["delta_estimate"] < 4.9
    assert all(row["initial_bracket_width"] > 0 for row in transitions)


@pytest.mark.parametrize("case", CASES)
def test_flip_direction_approaches_minus_one_while_second_direction_contracts(case):
    transitions, _ = analyze_case(case, scan_points=1601)
    for row in transitions:
        critical, secondary = floquet_multipliers(
            row["transition_parameter"] - 1e-4, int(row["from_period"]), case, burn=50_000
        )
        assert -1.02 < critical < -0.95
        assert secondary < 0.5
