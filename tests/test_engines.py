"""Regressao dos motores de descoberta simbolica e aquisicao."""

import numpy as np
import pytest

from experiments.active_discovery import ad02, ad02b
from experiments.symbolic_discovery import sr03, sr04

X = ("x",)
ZERO = ("sub", ("mul", ("cos", X), X), ("mul", X, ("cos", X)))


@pytest.mark.parametrize("engine", [sr03, sr04])
@pytest.mark.parametrize(
    "tree",
    [("add", X, ZERO), ("add", ("sub", X, ("const", 2.0)), ZERO)],
)
def test_simplify_strong_preserves_value(engine, tree):
    x = np.array([0.5, 3.0])
    simplified = engine.simplify_strong(tree)
    np.testing.assert_allclose(
        engine.evaluate_tree(simplified, x), engine.evaluate_tree(tree, x))


@pytest.mark.parametrize("engine", [sr03, sr04])
@pytest.mark.parametrize("simplify_name", ["simplify", "simplify_strong"])
def test_div_identity_preserves_value_at_zero(engine, simplify_name):
    tree = ("div", X, X)
    x = np.array([0.0, 1e-7, -1e-7, 0.5])
    simplified = getattr(engine, simplify_name)(tree)
    np.testing.assert_allclose(
        engine.evaluate_tree(simplified, x), engine.evaluate_tree(tree, x))


@pytest.mark.parametrize("engine", [sr03, sr04])
@pytest.mark.parametrize("tree", [("add", X), ("sin",), ("div", X)])
def test_simplify_malformed_arity_unchanged(engine, tree):
    assert engine.simplify(tree) == tree
    assert engine.simplify_strong(tree) == tree


@pytest.mark.parametrize("engine", [sr03, sr04])
def test_simplify_strong_binary_extra_children_matches_evaluator(engine):
    tree = ("add", X, ("const", 5.0), ("const", -5.0), ("cos", X))
    x = np.array([0.25, 1.0])
    simplified = engine.simplify_strong(tree)
    np.testing.assert_allclose(
        engine.evaluate_tree(simplified, x), engine.evaluate_tree(tree, x))


def test_ad02b_family_definitions_are_local():
    assert ad02b.NEW_FAMILIES is not ad02.NEW_FAMILIES
    assert ad02b.SR_FLAGS is not ad02.SR_FLAGS
    assert ad02b.sample_new_params is not ad02.sample_new_params
    assert tuple(ad02b.NEW_FAMILIES) == tuple(ad02.NEW_FAMILIES)
    assert ad02b.SR_FLAGS == ad02.SR_FLAGS


def test_ad02b_refits_with_real_observations(monkeypatch):
    seen = []
    monkeypatch.setattr(ad02b, "fit_models",
                        lambda x, y: seen.append(y.copy()))
    monkeypatch.setattr(ad02b, "choose", lambda *args: 0.5)
    values = iter([10.0, 11.0, 12.0])
    xs, ys = ad02b.acquire_batch(
        "C", [0.0], [1.0], np.array([0.5]), np.random.default_rng(0),
        lambda _x: next(values), batch=3)
    assert xs == [0.5, 0.5, 0.5]
    assert ys == [10.0, 11.0, 12.0]
    assert list(seen[-1]) == [1.0, 10.0, 11.0]
