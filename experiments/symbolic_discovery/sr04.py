"""SR-04: descoberta composicional (blocos, cruzamento semantico,
ilhas). Base SR-03 E. Protocolo em PROTOCOL_SR04.md.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from experiments.blind_discovery.blind02 import _fit_constant, _fit_linear, _fit_power

BIN_OPS = ("add", "sub", "mul", "div")
UN_OPS = ("sin", "cos", "exp", "logabs", "sqrtabs", "sq", "inv")


def random_tree(rng, depth):
    if depth == 0 or rng.random() < 0.25:
        if rng.random() < 0.6:
            return ("x",)
        return ("const", float(rng.uniform(-2, 2)))
    if rng.random() < 0.35:
        return (UN_OPS[rng.integers(len(UN_OPS))], random_tree(rng, depth - 1))
    return (
        BIN_OPS[rng.integers(len(BIN_OPS))],
        random_tree(rng, depth - 1),
        random_tree(rng, depth - 1),
    )


def evaluate_tree(tree, x, consts=None, counter=None):
    op = tree[0]
    if op == "x":
        return x
    if op == "const":
        if consts is None:
            return np.full_like(x, tree[1], dtype=float)
        value = consts[counter[0]]
        counter[0] += 1
        return np.full_like(x, value, dtype=float)
    if op in UN_OPS:
        a = evaluate_tree(tree[1], x, consts, counter)
        if op == "sin":
            return np.sin(a)
        if op == "cos":
            return np.cos(a)
        if op == "exp":
            return np.exp(np.clip(a, -10, 10))
        if op == "logabs":
            return np.log(np.abs(a) + 1e-9)
        if op == "sqrtabs":
            return np.sqrt(np.abs(a))
        if op == "sq":
            return a * a
        return 1.0 / (a + np.sign(a + 1e-12) * 1e-6)
    a = evaluate_tree(tree[1], x, consts, counter)
    b = evaluate_tree(tree[2], x, consts, counter)
    if op == "add":
        return a + b
    if op == "sub":
        return a - b
    if op == "mul":
        return a * b
    return a / (b + np.sign(b + 1e-12) * 1e-6)


def tree_size(tree):
    if tree[0] in ("x", "const"):
        return 1
    return 1 + sum(tree_size(child) for child in tree[1:])


def to_string(tree):
    op = tree[0]
    if op == "x":
        return "x"
    if op == "const":
        return f"{tree[1]:.3f}"
    if op in UN_OPS:
        return f"{op}({to_string(tree[1])})"
    symbol = {"add": "+", "sub": "-", "mul": "*", "div": "/"}[op]
    return f"({to_string(tree[1])} {symbol} {to_string(tree[2])})"


def collect_consts(tree, out):
    if tree[0] == "const":
        out.append(tree[1])
    for child in tree[1:]:
        if isinstance(child, tuple):
            collect_consts(child, out)
    return out


def fitness(tree, x, y):
    try:
        with np.errstate(all="ignore"):
            pred = evaluate_tree(tree, x)
    except (ValueError, FloatingPointError, OverflowError):
        return 1e9
    if not np.all(np.isfinite(pred)) or np.max(np.abs(pred)) > 1e6:
        return 1e9
    mse = float(np.mean((pred - y) ** 2))
    n = len(y)
    return float(np.log(max(mse, 1e-18)) + tree_size(tree) * np.log(n) / n)


def subtree_paths(tree, path=()):
    yield path, tree
    for i, child in enumerate(tree[1:], start=1):
        if isinstance(child, tuple):
            yield from subtree_paths(child, path + (i,))


def replace_at(tree, path, new):
    if not path:
        return new
    tree = list(tree)
    tree[path[0]] = replace_at(tree[path[0]], path[1:], new)
    return tuple(tree)


def mutate(rng, tree):
    paths = list(subtree_paths(tree))
    path, _ = paths[rng.integers(len(paths))]
    return replace_at(tree, path, random_tree(rng, 3))


def crossover(rng, a, b):
    paths_a = list(subtree_paths(a))
    paths_b = list(subtree_paths(b))
    path_a, _ = paths_a[rng.integers(len(paths_a))]
    _, sub_b = paths_b[rng.integers(len(paths_b))]
    return replace_at(a, path_a, copy.deepcopy(sub_b))


def optimize_consts(tree, x, y):
    consts = collect_consts(tree, [])
    if not consts:
        return tree, fitness(tree, x, y)

    def resid(params):
        counter = [0]
        with np.errstate(all="ignore"):
            pred = evaluate_tree(tree, x, params, counter)
        pred = np.where(np.isfinite(pred), pred, 1e6)
        return np.clip(pred, -1e6, 1e6) - y

    try:
        sol = least_squares(resid, consts, max_nfev=200)
    except (ValueError, RuntimeError):
        return tree, fitness(tree, x, y)
    # reconstruir arvore com constantes otimizadas
    params = list(sol.x)

    def rebuild(node):
        if node[0] == "const":
            return ("const", float(params.pop(0)))
        if node[0] == "x":
            return node
        return (node[0],) + tuple(rebuild(c) for c in node[1:])

    new_tree = rebuild(tree)
    return new_tree, fitness(new_tree, x, y)



def simplify(tree):
    """Dobrar constantes e identidades simples, recursivamente."""
    op = tree[0]
    if op in ("x", "const"):
        return tree
    if not ((op in UN_OPS and len(tree) == 2) or (op in BIN_OPS and len(tree) == 3)):
        return tree
    children = tuple(simplify(c) for c in tree[1:])
    node = (op,) + children
    if all(c[0] == "const" for c in children):
        try:
            value = float(evaluate_tree(node, np.zeros(1))[0])
        except (ValueError, FloatingPointError, OverflowError, IndexError):
            return node
        if np.isfinite(value):
            return ("const", value)
        return node
    if op == "add":
        if children[0] == ("const", 0.0):
            return children[1]
        if children[1] == ("const", 0.0):
            return children[0]
    if op == "sub":
        if children[1] == ("const", 0.0):
            return children[0]
        if children[0] == children[1]:
            return ("const", 0.0)
    if op == "mul":
        if ("const", 0.0) in children:
            return ("const", 0.0)
        if children[0] == ("const", 1.0):
            return children[1]
        if children[1] == ("const", 1.0):
            return children[0]
    if op == "div":
        if children[0] == ("const", 0.0):
            return ("const", 0.0)
        if children[1] == ("const", 1.0):
            return children[0]
    return node



def simplify_strong(tree):
    """Canonizacao: ordenar comutativos, juntar constantes, identidades."""
    tree = simplify(tree)
    op = tree[0]
    if op in ("x", "const"):
        return tree
    if not ((op in UN_OPS and len(tree) == 2) or (op in BIN_OPS and len(tree) == 3)):
        return tree
    children = tuple(simplify_strong(c) for c in tree[1:])
    node = (op,) + children
    if op in ("add", "mul"):
        consts = [c[1] for c in children if c[0] == "const"]
        others = [c for c in children if c[0] != "const"]
        if consts and others:
            combined = sum(consts) if op == "add" else float(np.prod(consts))
            if (op == "add" and combined == 0.0) or (op == "mul" and combined == 1.0):
                if len(others) == 1:
                    # nao reenvelopar o filho no operador do pai
                    return others[0]
                node = (op,) + tuple(others)
            else:
                node = (op, ("const", float(combined))) + tuple(others)
        children = node[1:]
        ordered = tuple(sorted(children, key=to_string))
        node = (op,) + ordered
    if op == "sin" and children[0][0] == "cos":
        pass  # sem identidade segura geral; manter
    return simplify(node)


def structure_key(tree):
    """Assinatura estrutural: multiset de operadores (sem constantes)."""
    ops = []

    def walk(node):
        if node[0] == "x":
            ops.append("x")
        elif node[0] != "const":
            ops.append(node[0])
        for child in node[1:]:
            if isinstance(child, tuple):
                walk(child)

    walk(tree)
    return tuple(sorted(ops))


def symbolic_regression(x, y, seed=0, pop_size=800, generations=60,
                        const_opt_every=10, diversity=False, strong_simplify=False,
                        compositional=False, semantic=False, islands=False):
    rng = np.random.default_rng(seed)
    simp = simplify_strong if strong_simplify else simplify
    pop = [simp(random_tree(rng, int(rng.integers(2, 5)))) for _ in range(pop_size)]
    scores = np.array([fitness(t, x, y) for t in pop])
    pareto = {}
    for _gen in range(generations):
        for tree, score in zip(pop, scores, strict=True):
            size = tree_size(tree)
            if size not in pareto or score < pareto[size][1]:
                pareto[size] = (tree, score)
        if const_opt_every and _gen % const_opt_every == const_opt_every - 1:
            top = np.argsort(scores)[:10]
            for i in top:
                optimized, score = optimize_consts(pop[i], x, y)
                pop[i] = simp(optimized)
                scores[i] = fitness(pop[i], x, y)
        if diversity:
            keys = [structure_key(tree) for tree in pop]
            counts = {}
            for key in keys:
                counts[key] = counts.get(key, 0) + 1
            shared = scores + np.array([0.05 * np.log(counts[key]) for key in keys])
        else:
            shared = scores
        order = np.argsort(shared)
        elites = [pop[i] for i in order[:20]]
        if islands:
            by_root = {}
            for i in order:
                root = pop[i][0]
                by_root.setdefault(root, []).append(pop[i])
            island_elites = [group[0] for group in by_root.values()]
            elites = (elites + island_elites)[:40]
        blocks = []
        if compositional:
            seen_blocks = set()
            for elite in elites[:10]:
                for _path, sub in subtree_paths(elite):
                    if 3 <= tree_size(sub) <= 9:
                        key = to_string(sub)
                        if key not in seen_blocks:
                            seen_blocks.add(key)
                            blocks.append(sub)
        residuals = None
        if semantic:
            half = len(x) // 2
            residuals = []
            for tree in pop:
                with np.errstate(all="ignore"):
                    pred = evaluate_tree(tree, x)
                if np.all(np.isfinite(pred)):
                    err = pred - y
                    residuals.append((float(np.mean(err[:half] ** 2)),
                                      float(np.mean(err[half:] ** 2))))
                else:
                    residuals.append((1e9, 1e9))
            residuals = np.array(residuals)
        new_pop = list(elites)
        while len(new_pop) < pop_size:
            def tourney(pop=pop, shared=shared):
                idx = rng.integers(0, pop_size, 4)
                return pop[idx[np.argmin(shared[idx])]]

            r = rng.random()
            if semantic and r < 0.6:
                # pais complementares: bom numa metade, bom na outra
                cand = rng.integers(0, pop_size, 16)
                left_best = cand[np.argmin(residuals[cand, 0])]
                right_best = cand[np.argmin(residuals[cand, 1])]
                child = crossover(rng, pop[left_best], pop[right_best])
            elif compositional and blocks and r < 0.35:
                block_a = blocks[rng.integers(len(blocks))]
                block_b = blocks[rng.integers(len(blocks))]
                op = BIN_OPS[rng.integers(len(BIN_OPS))]
                child = (op, copy.deepcopy(block_a), copy.deepcopy(block_b))
            elif r < 0.6:
                child = crossover(rng, tourney(), tourney())
            elif r < 0.9:
                child = mutate(rng, tourney())
            else:
                child = random_tree(rng, 4)
            child = simp(child)
            if tree_size(child) > 25:
                child = simp(mutate(rng, elites[0]))
            new_pop.append(child)
        pop = new_pop
        scores = np.array([fitness(t, x, y) for t in pop])
    order = np.argsort(scores)
    candidates = [pop[i] for i in order[:30]] + [v[0] for v in pareto.values()]
    best_tree, best_score = None, np.inf
    seen = set()
    for cand in candidates:
        key = to_string(cand)
        if key in seen:
            continue
        seen.add(key)
        tree, score = optimize_consts(cand, x, y)
        tree = simp(tree)
        score = fitness(tree, x, y)
        if score < best_score:
            best_tree, best_score = tree, score
    stats = {
        "pop_median_score": float(np.median(scores)),
        "pop_best_score": float(np.min(scores)),
        "unique_structures": len({structure_key(tree) for tree in pop}),
    }
    return best_tree, best_score, stats


def bic(mse, n, k):
    return n * np.log(max(mse, 1e-18)) + k * np.log(n)


def aic_baseline(x, y, x_test):
    fits = [_fit_power(x, y), _fit_linear(x, y), _fit_constant(x, y)]
    best = min(fits, key=lambda f: f["aic"])
    # prever no teste reutilizando parametros
    if best["model"] == "power_law":
        pred = best["top"] - best["scale"] * np.abs(x_test - best["max_x"]) ** best["order"]
        k = 4
    elif best["model"] == "linear":
        pred = best["slope"] * x_test + best["intercept"]
        k = 2
    else:
        pred = np.full_like(x_test, best["level"])
        k = 1
    train_mse = best["rmse"] ** 2
    return pred, best["model"], bic(train_mse, len(x), k)


FAMILIES = {
    "saturacao_oscilacao": lambda x, p: p[0] * (1 - np.exp(-p[1] * x)) + p[2] * np.sin(p[3] * x),
    "gaussiana_linear": lambda x, p: p[0] * np.exp(-((x - p[1]) ** 2) / (2 * p[2] ** 2)) + p[3] * x + p[4],
    "racional": lambda x, p: p[0] / (1 + p[1] * x**2) + p[2] * x + p[3],
    "log_seno": lambda x, p: p[0] * np.log(1 + p[1] * np.abs(x)) + p[2] * np.sin(p[3] * x + p[4]),
    "potencia_frac_max": lambda x, p: p[0] - p[1] * np.abs(x - p[2]) ** 2.5,
    "exp_dupla": lambda x, p: p[0] * np.exp(-p[1] * x) + p[2] * np.exp(-p[3] * (x - 0.7) ** 2),
}


def sample_params(rng, family):
    if family == "saturacao_oscilacao":
        return [rng.uniform(0.6, 1.2), rng.uniform(1.5, 4), rng.uniform(0.1, 0.3), rng.uniform(4, 9)]
    if family == "gaussiana_linear":
        return [rng.uniform(0.5, 1), rng.uniform(0.3, 0.7), rng.uniform(0.08, 0.2),
                rng.uniform(-0.5, 0.5), rng.uniform(0, 0.4)]
    if family == "racional":
        return [rng.uniform(0.6, 1.2), rng.uniform(2, 8), rng.uniform(-0.3, 0.3), rng.uniform(0, 0.3)]
    if family == "log_seno":
        return [rng.uniform(0.4, 0.9), rng.uniform(2, 6), rng.uniform(0.1, 0.3),
                rng.uniform(3, 8), rng.uniform(0, 3)]
    if family == "potencia_frac_max":
        return [rng.uniform(0.9, 1.1), rng.uniform(0.5, 1.2), rng.uniform(0.35, 0.65)]
    return [rng.uniform(0.4, 0.9), rng.uniform(1, 3), rng.uniform(0.3, 0.7), rng.uniform(3, 10)]


BASE_E = {"const_opt_every": 1, "diversity": True, "strong_simplify": True}
GROUP_FLAGS = {
    "B": {**BASE_E, "compositional": True},
    "C": {**BASE_E, "semantic": True},
    "D": {**BASE_E, "islands": True},
    "E": {**BASE_E, "compositional": True, "semantic": True, "islands": True},
}


def run_case(kind, seed, group="E"):
    rng = np.random.default_rng(seed)
    x = np.linspace(0, 1, 60)
    x_test = np.concatenate([np.linspace(-0.3, -0.02, 15), np.linspace(1.02, 1.3, 15)])
    if kind in FAMILIES:
        params = sample_params(rng, kind)
        func = FAMILIES[kind]
        y = func(x, params) + rng.normal(0, 0.01, len(x))
        y_test = func(x_test, params)
        truth = {"family": kind, "params": [float(p) for p in params]}
    elif kind == "noise":
        y = rng.normal(0.5, 0.05, len(x)); y_test = np.full_like(x_test, 0.5); truth = {"family": kind}
    elif kind == "constant":
        y = 0.7 + rng.normal(0, 0.01, len(x)); y_test = np.full_like(x_test, 0.7); truth = {"family": kind}
    else:  # shuffled
        base = np.sin(6 * x) + x
        y = rng.permutation(base) + rng.normal(0, 0.01, len(x))
        y_test = np.full_like(x_test, float(np.mean(base))); truth = {"family": kind}

    const_bic = bic(float(np.var(y)), len(x), 1)

    tree, _score, pop_stats = symbolic_regression(x, y, seed=seed, **GROUP_FLAGS[group])
    with np.errstate(all="ignore"):
        sr_pred = evaluate_tree(tree, x_test)
        sr_train = evaluate_tree(tree, x)
    sr_mse = float(np.mean((sr_train - y) ** 2))
    sr_bic = bic(sr_mse, len(x), tree_size(tree))
    sr_abstain = (const_bic - sr_bic) < 10

    aic_pred, aic_model, aic_bic = aic_baseline(x, y, x_test)
    aic_abstain = (const_bic - aic_bic) < 10

    def rmse(pred):
        if not np.all(np.isfinite(pred)):
            return float("inf")
        return float(np.sqrt(np.mean((np.clip(pred, -1e6, 1e6) - y_test) ** 2)))

    return {
        "kind": kind, "seed": seed, "truth": truth,
        "group": group, "pop_stats": pop_stats,
        "sr": {"expression": to_string(tree), "size": tree_size(tree),
               "train_rmse": float(np.sqrt(sr_mse)), "ood_rmse": rmse(sr_pred),
               "abstain": bool(sr_abstain)},
        "aic": {"model": aic_model, "ood_rmse": rmse(aic_pred),
                "abstain": bool(aic_abstain)},
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path,
                        default=Path(__file__).parent / "results_sr04.json")
    args = parser.parse_args()
    records = []
    for group in ("B", "C", "D", "E"):
        seed = 20261230
        for family in FAMILIES:
            for _ in range(3):
                seed += 1
                record = run_case(family, seed, group)
                records.append(record)
                print(f"{group} {family} seed={seed} SR ood={record['sr']['ood_rmse']:.4f} "
                      f"size={record['sr']['size']} uniq={record['pop_stats']['unique_structures']}",
                      flush=True)
                args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
        for kind in ("noise", "shuffled", "constant"):
            for _ in range(2):
                seed += 1
                record = run_case(kind, seed, group)
                records.append(record)
                print(f"{group} {kind} seed={seed} abstain={record['sr']['abstain']}", flush=True)
                args.out.write_text(json.dumps(records, indent=2, ensure_ascii=False), encoding="utf-8")
    print("concluido")


if __name__ == "__main__":
    main()
