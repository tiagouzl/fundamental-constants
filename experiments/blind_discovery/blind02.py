"""LH Blind Discovery 02: modelo pequeno + ferramentas matematicas.

Protocolo em PROTOCOL02.md. Grupos B (ferramenta, uma rodada),
C (ferramentas sem LLM, regra deterministica) e D (B + rodada
iterativa de validacao). Grupo A e a linha de base do protocolo 01.
As ferramentas so veem as observacoes.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from experiments.blind_discovery.blind01 import (
    OBS_X,
    PRED_X,
    evaluate,
    make_case,
    parse_answer,
    run_model,
)

TOOLS = ("fit_power_law", "fit_linear", "fit_constant", "compare_models",
         "holdout_validation")


def _aic(resid, k):
    n = len(resid)
    rss = float(np.sum(resid**2))
    return n * np.log(max(rss, 1e-18) / n) + 2 * k


def _fit_power(x, y):
    i = int(np.argmax(y))

    def resid(theta):
        top, scale, c, order = theta
        return top - scale * np.abs(x - c) ** order - y

    sol = least_squares(
        resid,
        x0=[y[i], 0.5, float(np.clip(x[i], 0.1, 0.9)), 2.0],
        bounds=([0.0, 0.0, 0.05, 0.5], [1.5, 50.0, 0.95, 10.0]),
    )
    top, scale, c, order = (float(v) for v in sol.x)
    r = resid(sol.x)
    return {
        "model": "power_law", "max_x": round(c, 4), "order": round(order, 3),
        "top": round(top, 4), "scale": round(scale, 4),
        "rmse": round(float(np.sqrt(np.mean(r**2))), 6),
        "aic": round(_aic(r, 4), 1),
        "_pred": (top - scale * np.abs(PRED_X - c) ** order).tolist(),
    }


def _fit_linear(x, y):
    coef = np.polyfit(x, y, 1)
    r = np.polyval(coef, x) - y
    return {
        "model": "linear", "slope": round(float(coef[0]), 4),
        "intercept": round(float(coef[1]), 4),
        "rmse": round(float(np.sqrt(np.mean(r**2))), 6),
        "aic": round(_aic(r, 2), 1),
        "_pred": np.polyval(coef, PRED_X).tolist(),
    }


def _fit_constant(x, y):
    level = float(np.mean(y))
    r = level - y
    return {
        "model": "constant", "level": round(level, 4),
        "rmse": round(float(np.sqrt(np.mean(r**2))), 6),
        "aic": round(_aic(r, 1), 1),
        "_pred": [level] * len(PRED_X),
    }


def run_tool(name, case):
    x, y = OBS_X, case.obs_y
    if name == "fit_power_law":
        return _fit_power(x, y)
    if name == "fit_linear":
        return _fit_linear(x, y)
    if name == "fit_constant":
        return _fit_constant(x, y)
    if name == "compare_models":
        return {"models": [_fit_power(x, y), _fit_linear(x, y), _fit_constant(x, y)]}
    if name == "holdout_validation":
        fit = _fit_power(x[::2], y[::2])
        top, scale, c, order = fit["top"], fit["scale"], fit["max_x"], fit["order"]
        pred = top - scale * np.abs(x[1::2] - c) ** order
        return {
            "model": "holdout_power_law", "max_x": c, "order": order,
            "holdout_rmse": round(float(np.sqrt(np.mean((pred - y[1::2]) ** 2))), 6),
        }
    return {"error": f"unknown tool {name}"}


def public(result):
    if "models" in result:
        return {"models": [public(m) for m in result["models"]]}
    return {k: v for k, v in result.items() if not k.startswith("_")}


def group_c(case):
    """Ferramentas sem LLM: menor AIC decide; lei de potencia so se vencer."""
    fits = [_fit_power(OBS_X, case.obs_y), _fit_linear(OBS_X, case.obs_y),
            _fit_constant(OBS_X, case.obs_y)]
    best = min(fits, key=lambda f: f["aic"])
    if best["model"] == "power_law":
        return {"max_x": best["max_x"], "order": best["order"],
                "identifiable": True, "predictions": best["_pred"],
                "confidence": None, "justification": f"lowest AIC {best['aic']}"}
    return {"max_x": None, "order": None, "identifiable": False,
            "predictions": best["_pred"], "confidence": None,
            "justification": f"{best['model']} lowest AIC {best['aic']}"}


def pilot_cases(seed=20261226):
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


def _chat(user):
    return (
        "<|im_start|>system\nYou are a careful data analyst. "
        "Reply with JSON only.<|im_end|>\n"
        f"<|im_start|>user\n{user}<|im_end|>\n<|im_start|>assistant\n"
    )


def _table(case):
    return "\n".join(
        f"{x:.2f} {y:.4f}" for x, y in zip(OBS_X, case.obs_y, strict=True)
    )


MENU = (
    "Tools available (they only see the observations): "
    "fit_power_law (fit top - scale*|x-c|^m, returns c, m, rmse, aic), "
    "fit_linear (returns slope, intercept, rmse, aic), "
    "fit_constant (returns level, rmse, aic)."
)


def phase1_prompt(case):
    return _chat(
        "Observations x y of an unknown function on [0,1]:\n"
        + _table(case) + "\n" + MENU
        + ' Choose up to 2 tools to investigate. Reply JSON only: '
        '{"tools": ["tool_name", ...]}'
    )


def final_prompt(case, tool_results):
    pred = ", ".join(f"{x:.2f}" for x in PRED_X)
    return _chat(
        "Tool results from your investigation:\n"
        + json.dumps(tool_results)
        + f"\nNow answer: where is the maximum, what is the local "
        f"power-law exponent of the drop from the maximum, and predict "
        f"y at x = {pred}. If the evidence does not identify an "
        "interior maximum with a local power law, say so. Use the "
        "tool numbers; cite rmse/aic in justification. Reply JSON only: "
        '{"max_x": number or null, "order": number or null, '
        '"identifiable": true or false, "predictions": [5 numbers], '
        '"confidence": number between 0 and 1, '
        '"justification": "short text citing rmse/aic"}'
    )


def iterative_prompt(tool_results):
    return _chat(
        "Tool results so far:\n" + json.dumps(tool_results)
        + "\nYou may run one more tool: holdout_validation, "
        "compare_models, fit_power_law, fit_linear, fit_constant, "
        'or none. Reply JSON only: {"tool": "name or none"}'
    )


def _ask(prompt, little_hawk_dir):
    stdout, _stderr, code = run_model(prompt, little_hawk_dir)
    return {"raw_tail": stdout[-1500:], "returncode": code,
            "parsed": parse_answer(stdout)}


def run_group(case, group, little_hawk_dir):
    phases = []
    first = _ask(phase1_prompt(case), little_hawk_dir)
    phases.append({"phase": "choose_tools", **first})
    chosen = []
    if first["parsed"] and isinstance(first["parsed"].get("tools"), list):
        chosen = [t for t in first["parsed"]["tools"] if t in TOOLS][:1]
    results = {t: public(run_tool(t, case)) for t in chosen}
    if group == "D":
        second = _ask(iterative_prompt(results), little_hawk_dir)
        phases.append({"phase": "iterative_choice", **second})
        extra = (second["parsed"] or {}).get("tool")
        if extra in TOOLS:
            results[extra] = public(run_tool(extra, case))
            chosen.append(extra)
    final = _ask(final_prompt(case, results), little_hawk_dir)
    phases.append({"phase": "final", **final})
    answer = final["parsed"]
    ev = evaluate(case, answer)
    expected = {"critical": "fit_power_law", "monotone": "fit_linear",
                "flat": "fit_constant", "ambiguous": "fit_constant"}
    ev["tool_choice_ok"] = bool(chosen) and chosen[0] == expected[case.kind]
    just = (answer or {}).get("justification") or ""
    ev["justification_ok"] = any(
        word in just.lower() for word in ("rmse", "aic", "residual")
    )
    return {"tools_chosen": chosen, "tool_results": results,
            "phases": phases, "answer": answer, "evaluation": ev}


def battery_cases(seed=20261227):
    rng = np.random.default_rng(seed)
    cases = []
    for order in (2, 4, 6):
        for _ in range(2):
            cases.append(make_case(rng, "critical", order=order))
    for kind in ("monotone", "flat"):
        for _ in range(2):
            cases.append(make_case(rng, kind))
    for _ in range(2):
        amb = make_case(rng, "critical", order=4)
        amb.kind = "ambiguous"
        amb.params["scale"] = 0.00015 / max(amb.params["c"], 1 - amb.params["c"]) ** 4
        amb.obs_y = amb.func(OBS_X) + rng.normal(0.0, 1e-4, len(OBS_X))
        amb.pred_y = amb.func(PRED_X)
        amb.truth = {"identifiable": False, "max_x": None, "order": None}
        cases.append(amb)
    return cases


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--little-hawk", default="/home/tiago/Downloads/Little Hawk")
    parser.add_argument("--out", type=Path,
                        default=Path(__file__).parent / "results02_pilot.json")
    parser.add_argument("--battery", action="store_true")
    args = parser.parse_args()

    records = []
    for i, case in enumerate(battery_cases() if args.battery else pilot_cases()):
        record = {"case": i, "kind": case.kind, "truth": case.truth}
        c_answer = group_c(case)
        record["C"] = {"answer": c_answer, "evaluation": evaluate(case, c_answer)}
        print(f"caso {i} ({case.kind}) C={record['C']['evaluation']}", flush=True)
        for group in ("B", "D"):
            record[group] = run_group(case, group, args.little_hawk)
            print(f"caso {i} ({case.kind}) {group}="
                  f"{record[group]['evaluation']} tools={record[group]['tools_chosen']}",
                  flush=True)
        records.append(record)
        args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False),
                            encoding="utf-8")
    print(f"resultados em {args.out}")


if __name__ == "__main__":
    main()
