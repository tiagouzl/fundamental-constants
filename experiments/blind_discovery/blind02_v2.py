"""Blind Discovery 02 v2: parada, economia de consultas, justificativa verificavel.

Protocolo em PROTOCOL02_V2.md. B: ate 1 rodada. D: ate 3 rodadas,
podendo parar. C: comparacao completa deterministica (3 ajustes).
Superar C em economia = conclusao correta com <=1 chamada.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np

from experiments.blind_discovery.blind01 import OBS_X, PRED_X, evaluate, make_case
from experiments.blind_discovery.blind02 import (
    MENU,
    TOOLS,
    _ask,
    _chat,
    _table,
    final_prompt,
    group_c,
    public,
    run_tool,
)


def pilot_cases_v2(seed=20261228):
    rng = np.random.default_rng(seed)
    cases = [
        make_case(rng, "critical", order=2),
        make_case(rng, "critical", order=4),
        make_case(rng, "critical", order=6),
        make_case(rng, "monotone"),
        make_case(rng, "flat"),
    ]
    amb = make_case(rng, "critical", order=4)
    amb.kind = "ambiguous"
    amb.params["scale"] = 0.00015 / max(amb.params["c"], 1 - amb.params["c"]) ** 4
    amb.obs_y = amb.func(OBS_X) + rng.normal(0.0, 1e-4, len(OBS_X))
    amb.pred_y = amb.func(PRED_X)
    amb.truth = {"identifiable": False, "max_x": None, "order": None}
    cases.append(amb)
    return cases


def round_prompt(case, results, rounds_left):
    base = (
        "Observations x y of an unknown function on [0,1]:\n" + _table(case)
        + "\n" + MENU
    )
    if results:
        base += "\nTool results so far:\n" + json.dumps(results)
    return _chat(
        base
        + f"\nYou have {rounds_left} investigation round(s) left. "
        "Choose one tool to run next, or stop if you already have "
        "enough evidence to conclude. Reply JSON only: "
        '{"tool": "fit_power_law or fit_linear or fit_constant or stop"}'
    )


def justification_verifiable(answer, results):
    just = (answer or {}).get("justification") or ""
    numbers = [float(v) for v in re.findall(r"-?\d+\.\d+", just)]
    targets = []
    for result in results.values():
        for key in ("rmse", "aic", "holdout_rmse"):
            if isinstance(result.get(key), (int, float)):
                targets.append(float(result[key]))
    return any(
        abs(n - t) <= max(0.01, 0.02 * abs(t)) for n in numbers for t in targets
    )


def run_group_v2(case, group, little_hawk_dir):
    max_rounds = 1 if group == "B" else 3
    results = {}
    phases = []
    stopped = False
    for round_no in range(max_rounds):
        ask = _ask(
            round_prompt(case, results, max_rounds - round_no), little_hawk_dir
        )
        phases.append({"phase": f"round_{round_no}", **ask})
        choice = (ask["parsed"] or {}).get("tool")
        if choice == "stop" or choice not in TOOLS:
            stopped = choice == "stop"
            break
        results[choice] = public(run_tool(choice, case))
    final = _ask(final_prompt(case, results), little_hawk_dir)
    phases.append({"phase": "final", **final})
    answer = final["parsed"]
    ev = evaluate(case, answer)
    correct = (
        bool(ev.get("location_ok")) and bool(ev.get("order_ok"))
        if case.truth["identifiable"]
        else bool(ev.get("negative_ok"))
    )
    ev["tool_calls"] = len(results)
    ev["stopped_by_choice"] = stopped
    ev["beats_c_economy"] = correct and len(results) <= 1
    ev["justification_verifiable"] = justification_verifiable(answer, results)
    expected = {"critical": "fit_power_law", "monotone": "fit_linear",
                "flat": "fit_constant", "ambiguous": "fit_constant"}
    ev["tool_choice_ok"] = expected[case.kind] in results
    return {"tools_chosen": list(results), "tool_results": results,
            "phases": phases, "answer": answer, "evaluation": ev}


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--little-hawk", default="/home/tiago/Downloads/Little Hawk")
    parser.add_argument("--out", type=Path,
                        default=Path(__file__).parent / "results02_v2_pilot.json")
    args = parser.parse_args()
    records = []
    for i, case in enumerate(pilot_cases_v2()):
        record = {"case": i, "kind": case.kind, "truth": case.truth}
        c_answer = group_c(case)
        record["C"] = {"answer": c_answer, "evaluation": evaluate(case, c_answer),
                       "tool_calls": 3}
        print(f"caso {i} ({case.kind}) C={record['C']['evaluation']}", flush=True)
        for group in ("B", "D"):
            record[group] = run_group_v2(case, group, args.little_hawk)
            print(f"caso {i} ({case.kind}) {group}="
                  f"{record[group]['evaluation']} tools={record[group]['tools_chosen']}",
                  flush=True)
        records.append(record)
        args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False),
                            encoding="utf-8")
    print(f"resultados em {args.out}")


if __name__ == "__main__":
    main()
