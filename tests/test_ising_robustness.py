"""Robustez do colapso: dados por replica e leave-one-size-out."""
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))


def test_replicas_e_leave_one_size_out():
    os.chdir(ROOT)
    from experiments.physics_emergence.ising_collapse import collapse_scatter
    from experiments.physics_emergence.ising_robustness import (
        THEORY,
        build_data,
        load_replicas,
    )

    groups = load_replicas()
    sizes = sorted({L for L, _ in groups})
    assert sizes == [16, 32, 64, 128]
    assert all(len(v) == 16 for v in groups.values())
    for drop in sizes:
        sub = build_data(groups, sizes=[s for s in sizes if s != drop])
        for column, (nu_t, y_t) in THEORY.items():
            assert collapse_scatter(sub, column, nu_t, y_t) < 2.0
