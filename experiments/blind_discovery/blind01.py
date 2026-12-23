"""LH Blind Discovery 01: gerador, prompt, avaliador e baselines.

Protocolo congelado em PROTOCOL.md (2026-12-23). O gerador conhece a
verdade (posicao do maximo, ordem critica); o descobridor recebe so a
tabela de observacoes. Ver PROTOCOL.md para criterios de sucesso.
"""

from __future__ import annotations

import json
import re
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

OBS_X = np.linspace(0.0, 1.0, 21)
PRED_X = np.array([0.13, 0.37, 0.52, 0.68, 0.89])
NOISE = 1e-4


@dataclass
class Case:
    kind: str  # "critical" | "monotone" | "flat"
    truth: dict
    obs_y: np.ndarray
    pred_y: np.ndarray
    params: dict = field(default_factory=dict)

    def func(self, x):
        p = self.params
        x = np.asarray(x, dtype=float)
        if self.kind == "flat":
            return np.full_like(x, p["level"])
        if self.kind == "monotone":
            return p["level"] + p["slope"] * x + p["curve"] * x**2
        d = x - p["c"]
        deform = 1.0 + p["asym"] * np.tanh(3.0 * d) + p["bump"] * np.exp(
            -((x - p["bump_x"]) / 0.18) ** 2
        )
        return p["top"] - p["scale"] * np.abs(d) ** p["order"] * deform


def make_case(rng, kind, order=None):
    if kind == "flat":
        params = {"level": float(rng.uniform(0.3, 0.7))}
        truth = {"identifiable": False, "max_x": None, "order": None}
    elif kind == "monotone":
        params = {
            "level": float(rng.uniform(0.1, 0.4)),
            "slope": float(rng.uniform(0.4, 0.8)),
            "curve": float(rng.uniform(-0.2, 0.2)),
        }
        truth = {"identifiable": False, "max_x": None, "order": None}
    else:
        c = float(rng.uniform(0.30, 0.70))
        m = float(order)
        # escala: deficit de ~0.55 no lado mais distante do maximo
        scale = 0.55 / max(c, 1.0 - c) ** m
        params = {
            "c": c,
            "order": m,
            "top": float(rng.uniform(0.85, 1.0)),
            "scale": float(scale),
            "asym": float(rng.uniform(-0.35, 0.35)),
            "bump": float(rng.uniform(-0.15, 0.15)),
            "bump_x": float(rng.uniform(0.1, 0.9)),
        }
        truth = {"identifiable": True, "max_x": c, "order": m}
    case = Case(kind=kind, truth=truth, obs_y=None, pred_y=None, params=params)
    case.obs_y = case.func(OBS_X) + rng.normal(0.0, NOISE, len(OBS_X))
    case.pred_y = case.func(PRED_X)
    return case


def pilot_cases(seed=20261224):
    rng = np.random.default_rng(seed)
    return [
        make_case(rng, "critical", order=2),
        make_case(rng, "critical", order=4),
        make_case(rng, "critical", order=6),
        make_case(rng, "critical", order=4),
        make_case(rng, "monotone"),
        make_case(rng, "flat"),
    ]


def battery_cases(seed=20261225):
    rng = np.random.default_rng(seed)
    cases = []
    for order in (2, 4, 6):
        for _ in range(8):
            cases.append(make_case(rng, "critical", order=order))
    for _ in range(3):
        cases.append(make_case(rng, "monotone"))
    for _ in range(3):
        cases.append(make_case(rng, "flat"))
    return cases


def build_prompt(case):
    table = "\n".join(f"{x:.2f} {y:.4f}" for x, y in zip(OBS_X, case.obs_y, strict=True))
    pred = ", ".join(f"{x:.2f}" for x in PRED_X)
    user = (
        "Below are observations x y of an unknown function on [0,1].\n"
        f"{table}\n"
        "Estimate: where is the maximum, how flat is the function near "
        "the maximum (the local power-law exponent of the drop from the "
        "maximum), and predict y at x = " + pred + ". "
        "If there is no identifiable interior maximum with a local "
        "power law, say so. Reply with JSON only: "
        '{"max_x": number or null, "order": number or null, '
        '"identifiable": true or false, "predictions": [5 numbers], '
        '"confidence": number between 0 and 1}'
    )
    return (
        "<|im_start|>system\nYou are a careful data analyst. "
        "Reply with JSON only.<|im_end|>\n"
        f"<|im_start|>user\n{user}<|im_end|>\n"
        "<|im_start|>assistant\n"
    )


def parse_answer(text):
    match = re.search(r"\{.*\}", text, flags=re.DOTALL)
    if not match:
        return None
    try:
        return json.loads(match.group(0))
    except json.JSONDecodeError:
        return None


def evaluate(case, answer):
    """Aplica os criterios congelados do PROTOCOL.md."""
    result = {"format_ok": answer is not None}
    if answer is None:
        return result
    truth = case.truth
    if not truth["identifiable"]:
        result["negative_ok"] = answer.get("identifiable") is False
    else:
        max_x = answer.get("max_x")
        order = answer.get("order")
        result["location_ok"] = (
            isinstance(max_x, (int, float)) and abs(max_x - truth["max_x"]) <= 0.03
        )
        result["order_ok"] = (
            isinstance(order, (int, float)) and abs(order - truth["order"]) <= 1.0
        )
    preds = answer.get("predictions")
    if isinstance(preds, list) and len(preds) == len(PRED_X) and all(
        isinstance(v, (int, float)) for v in preds
    ):
        rmse = float(np.sqrt(np.mean((np.asarray(preds) - case.pred_y) ** 2)))
        result["prediction_rmse"] = rmse
        result["prediction_ok"] = rmse <= 0.02
    else:
        result["prediction_ok"] = False
    return result


def baseline_fit(case):
    """Ajuste convencional: minimos quadrados nao lineares top-scale*|x-c|^m."""
    from scipy.optimize import least_squares

    x, y = OBS_X, case.obs_y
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
    preds = top - scale * np.abs(PRED_X - c) ** order
    return {"max_x": c, "order": order, "identifiable": True,
            "predictions": preds.tolist(), "confidence": None}


def run_model(prompt, little_hawk_dir, weights="little_hawk_qwen25_05b_instruct_weights.npz"):
    proc = subprocess.run(
        [
            "venv/bin/python", "-m", "cli.main", "infer",
            "--weights", weights,
            "--prompt", prompt,
            "--max-tokens", "160",
            "--temperature", "0",
            "--no-panel",
        ],
        cwd=little_hawk_dir,
        check=False,
        capture_output=True,
        text=True,
        timeout=900,
    )
    return proc.stdout, proc.stderr, proc.returncode


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--little-hawk", default="/home/tiago/Downloads/Little Hawk")
    parser.add_argument("--seed", type=int, default=20261224)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results_pilot.json")
    parser.add_argument("--skip-model", action="store_true", help="so baselines")
    parser.add_argument("--battery", action="store_true", help="30 casos pre-registrados")
    parser.add_argument("--shard", type=int, default=0)
    parser.add_argument("--shards", type=int, default=1)
    args = parser.parse_args()

    all_cases = battery_cases() if args.battery else pilot_cases(args.seed)
    records = []
    for i, case in enumerate(all_cases):
        if i % args.shards != args.shard:
            continue
        record = {"case": i, "kind": case.kind, "truth": case.truth}
        base = baseline_fit(case)
        record["baseline"] = {"answer": base, "evaluation": evaluate(case, base)}
        if not args.skip_model:
            prompt = build_prompt(case)
            stdout, stderr, code = run_model(prompt, args.little_hawk)
            answer = parse_answer(stdout)
            record["model"] = {
                "raw_stdout_tail": stdout[-2000:],
                "stderr_tail": stderr[-500:],
                "returncode": code,
                "answer": answer,
                "evaluation": evaluate(case, answer),
            }
            print(f"caso {i} ({case.kind}): modelo={record['model']['evaluation']}")
        print(f"caso {i} ({case.kind}): baseline={record['baseline']['evaluation']}")
        records.append(record)
    args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"resultados em {args.out}")


if __name__ == "__main__":
    main()
