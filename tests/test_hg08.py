"""Testes HG: sanidade dos geradores e regra de decisao.

Nao testa representabilidade: nada aqui verifica se a gramatica consegue
expressar cada familia.
"""

import numpy as np

from experiments.hypothesis_generation.hg08 import NEW_FAMILIES, sample_new
from experiments.hypothesis_generation.hg08b import analyze


def test_families_finite_and_varying():
    rng = np.random.default_rng(1)
    x = np.linspace(-0.5, 1.6, 50)
    for kind, func in NEW_FAMILIES.items():
        y = func(x, sample_new(rng, kind))
        assert np.all(np.isfinite(y)), kind
        assert np.std(y) > 1e-3, kind


def test_analyze_decision_rule():
    def rec(a, b, c, null=False, abstain=True):
        return {"null": null,
                "A_condicionada": {"ood_rmse": a, "abstain": abstain},
                "B_aleatoria": {"ood_rmse": b, "abstain": abstain},
                "C_kernel": {"ood_rmse": c, "abstain": abstain}}

    records = [rec(0.01, 0.5, 0.5) for _ in range(10)] + [rec(0.5, 0.5, 0.5, null=True)]
    assert analyze(records)["decision_continue"] is True
    records = [rec(0.01, 0.01, 0.5) for _ in range(10)] + [rec(0.5, 0.5, 0.5, null=True)]
    assert analyze(records)["decision_continue"] is False
