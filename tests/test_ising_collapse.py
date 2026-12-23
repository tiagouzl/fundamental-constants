"""Data collapse do Ising: curvas escaladas coincidem dentro do erro."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "experiments" / "physics_emergence"))


def test_colapso_com_expoentes_teoricos():
    import os

    os.chdir(ROOT)
    from ising_collapse import collapse_scatter, load

    data = load("ising_fss_fine.csv")
    assert {16, 32, 64, 128} == set(data)
    # sem escala o Binder espalha varias vezes o erro estatistico
    assert collapse_scatter(data, "binder_U4", 1e9, 0.0, x_range=(-0.004, 0.004)) > 2.0
    # com os expoentes teoricos, os tres observaveis colapsam
    assert collapse_scatter(data, "binder_U4", 1.0, 0.0) < 1.0
    assert collapse_scatter(data, "mean_abs_m", 1.0, 0.125) < 1.0
    assert collapse_scatter(data, "chi_abs", 1.0, -1.75) < 1.0
