"""Validação da classificação local e dos controles FCE v0.3."""

import pytest

from experiments.fundamental_constants.fce_v03 import (
    CriticalFamily,
    classify_critical_order,
    estimate_critical_order,
    run_local_classification,
)


@pytest.mark.parametrize("order", [2, 4, 6])
@pytest.mark.parametrize("perturbation", [0.0, 0.12])
def test_local_classifier_recovers_critical_order(order, perturbation):
    estimate = estimate_critical_order(CriticalFamily(order, perturbation))
    assert classify_critical_order(estimate) == order


def test_local_classifier_uses_only_local_shape_not_dynamical_constants():
    family = CriticalFamily(4, 0.12)
    estimate = estimate_critical_order(family)
    assert estimate == pytest.approx(4.0, abs=0.08)


def test_small_observation_noise_does_not_change_classification():
    rows = run_local_classification(relative_noise=1e-9)
    assert all(row["correct"] for row in rows)


def test_invalid_local_noise_is_rejected():
    with pytest.raises(ValueError, match="positivos e ruído"):
        estimate_critical_order(CriticalFamily(2), relative_noise=-1.0)


def test_non_finite_classification_estimate_is_rejected():
    with pytest.raises(ValueError, match="finita"):
        classify_critical_order(float("nan"))
