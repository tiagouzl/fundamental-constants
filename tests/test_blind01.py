"""LH Blind Discovery 01: gerador, avaliador e baseline."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT))


def test_piloto_estrutura_e_baseline():
    from experiments.blind_discovery.blind01 import (
        baseline_fit,
        build_prompt,
        evaluate,
        parse_answer,
        pilot_cases,
    )

    cases = pilot_cases()
    assert [c.kind for c in cases] == [
        "critical", "critical", "critical", "critical", "monotone", "flat",
    ]
    for case in cases[:4]:
        # maximo verdadeiro perto de c nas observacoes
        assert case.truth["identifiable"]
        prompt = build_prompt(case)
        assert "order" in prompt and str(case.truth["order"]) not in prompt.split("x y")[0]
        ev = evaluate(case, baseline_fit(case))
        assert ev["location_ok"] and ev["order_ok"]
    for case in cases[4:]:
        ev = evaluate(case, {"identifiable": False, "predictions": [0.5] * 5})
        assert ev["negative_ok"]
    assert parse_answer('texto {"max_x": 0.5} fim') == {"max_x": 0.5}
    assert parse_answer("sem json") is None
