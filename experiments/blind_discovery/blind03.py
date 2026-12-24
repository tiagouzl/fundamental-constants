"""Blind Discovery 03: orquestracao deterministica, modelo interpreta.

Protocolo em PROTOCOL03.md (inclui auditoria do stop do v2).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from experiments.blind_discovery.blind01 import OBS_X, PRED_X, evaluate, make_case
from experiments.blind_discovery.blind02 import (
    _ask,
    _chat,
    _table,
    group_c,
    public,
    run_tool,
)
from experiments.blind_discovery.blind02_v2 import justification_verifiable


def pilot_cases03(seed=20261229):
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


def interpret_prompt(case, comparison):
    pred = ", ".join(f"{x:.2f}" for x in PRED_X)
    return _chat(
        "Observations x y of an unknown function on [0,1]:\n" + _table(case)
        + "\nA deterministic analysis fitted three models. Results "
        "(lower aic is better):\n" + json.dumps(comparison)
        + "\nInterpret these results. Is there an identifiable interior "
        "maximum with a local power-law drop top - scale*|x-c|^m? "
        f"Predict y at x = {pred}. Distinguish evidence from "
        "speculation and state limitations. Cite rmse/aic values in "
        "justification. Reply JSON only: "
        '{"max_x": number or null, "order": number or null, '
        '"identifiable": true or false, '
        '"predictions": [0.0, 0.0, 0.0, 0.0, 0.0], '
        '"confidence": number between 0 and 1, '
        '"justification": "short text citing rmse/aic values", '
        '"uncertainty": "short text on limitations"} '
        "(predictions: one number per requested x, in order)"
    )


UNCERTAINTY_WORDS = ("uncertain", "insufficient", "cannot", "not identifiable",
                     "limitation", "ambiguous", "no evidence", "weak")


def run_case(case, little_hawk_dir):
    comparison = public(run_tool("compare_models", case))
    ask = _ask(interpret_prompt(case, comparison), little_hawk_dir)
    answer = ask["parsed"]
    ev = evaluate(case, answer)
    by_name = {m["model"]: m for m in comparison["models"]}
    ev["justification_verifiable"] = justification_verifiable(answer, by_name)
    unc = ((answer or {}).get("uncertainty") or "").lower()
    mentions = any(word in unc for word in UNCERTAINTY_WORDS)
    ev["uncertainty_ok"] = mentions if not case.truth["identifiable"] else bool(unc)
    return {"comparison": comparison, "phase": ask, "answer": answer,
            "evaluation": ev}


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--little-hawk", default="/home/tiago/Downloads/Little Hawk")
    parser.add_argument("--out", type=Path,
                        default=Path(__file__).parent / "results03_pilot.json")
    args = parser.parse_args()
    records = []
    for i, case in enumerate(pilot_cases03()):
        c_answer = group_c(case)
        record = {"case": i, "kind": case.kind, "truth": case.truth,
                  "C": {"answer": c_answer,
                        "evaluation": evaluate(case, c_answer)}}
        print(f"caso {i} ({case.kind}) C={record['C']['evaluation']}", flush=True)
        record["interpretation"] = run_case(case, args.little_hawk)
        print(f"caso {i} ({case.kind}) modelo="
              f"{record['interpretation']['evaluation']} "
              f"ans={record['interpretation']['answer']}", flush=True)
        records.append(record)
        args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False),
                            encoding="utf-8")
    print(f"resultados em {args.out}")


if __name__ == "__main__":
    main()
