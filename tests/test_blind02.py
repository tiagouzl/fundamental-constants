"""Blind Discovery 02: ferramentas e grupo C (sem LLM)."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT))


def test_grupo_c_e_ferramentas():
    from experiments.blind_discovery.blind01 import evaluate
    from experiments.blind_discovery.blind02 import group_c, pilot_cases, run_tool

    cases = pilot_cases()
    assert [c.kind for c in cases] == [
        "critical", "critical", "critical", "monotone", "flat", "ambiguous",
    ]
    for case in cases[:3]:
        ev = evaluate(case, group_c(case))
        assert ev["order_ok"] and ev["prediction_ok"]
        result = run_tool("compare_models", case)
        assert len(result["models"]) == 3
    # negativos classicos: grupo C se abstem; o ambiguo e detectavel
    # pelas ferramentas (deficit >> ruido), limitacao registrada no
    # RESULTS02_pilot.md
    for case in cases[3:5]:
        ev = evaluate(case, group_c(case))
        assert ev["negative_ok"], (case.kind, ev)
