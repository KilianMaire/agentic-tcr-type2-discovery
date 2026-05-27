"""Croisement état x TCR, détecte un signal planté, rejette le hasard."""
from __future__ import annotations

import numpy as np
import pandas as pd

from src.bridge import crossing


def _state_table(diff_axis, states=None):
    n = len(diff_axis)
    if states is None:
        states = ["progenitor"] * n
    return pd.DataFrame({"diff_axis": np.asarray(diff_axis, float),
                         "state": states},
                        index=[f"c{i}" for i in range(n)])


def test_clonotype_sizes():
    clono = ["a", "a", "b", "", "a", "c"]
    sizes = crossing.clonotype_sizes(clono)
    assert list(sizes) == [3, 3, 1, 1, 3, 1]  # vide = singleton


def test_clonality_axis_detects_planted_shift():
    """Clones expandus poussés vers le pôle effecteur (axe positif)."""
    rng = np.random.default_rng(0)
    n = 300
    clono = [""] * n  # fond = singletons (clonotype vide)
    diff = rng.normal(0, 1, n)
    # 100 cellules en clones expandus, décalées vers le haut
    for i in range(100):
        clono[i] = f"clone{i % 10}"  # 10 clones de 10 cellules
        diff[i] += 2.0
    out = crossing.clonality_axis(_state_table(diff), clono, n_perm=1000)
    assert out["delta_median"] > 0
    assert out["p_perm"] < 0.05


def test_clonality_axis_null_when_random():
    rng = np.random.default_rng(1)
    n = 300
    diff = rng.normal(0, 1, n)
    # moitié en clones expandus, moitié singletons, sans lien avec l'axe
    clono = [f"clone{i % 15}" for i in range(150)] + [""] * 150
    out = crossing.clonality_axis(_state_table(diff), clono, n_perm=1000)
    assert out["p_perm"] > 0.05


def test_reservoir_detects_true_bridging():
    """Clones plantés avec une cellule de chaque pôle, au-delà du hasard."""
    states, clono = [], []
    # 40 clones "pont": progéniteur + effecteur
    for i in range(40):
        states += ["progenitor", "th2_effector"]
        clono += [f"bridge{i}", f"bridge{i}"]
    # 160 cellules de fond, état unique tfh, clonotypes variés non-pont
    for i in range(160):
        states.append("tfh")
        clono.append(f"bg{i % 20}")
    tab = _state_table(np.zeros(len(states)), states)
    out = crossing.reservoir(tab, clono, n_perm=1000)
    assert out["frac_bridging"] > out["frac_bridging_null"]
    assert out["p_perm"] < 0.05


def test_reservoir_null_when_states_random():
    rng = np.random.default_rng(2)
    n = 400
    states = rng.choice(["progenitor", "th2_effector", "tfh", "treg"], n)
    clono = [f"clone{i % 40}" for i in range(n)]  # gros clones, états aléatoires
    tab = _state_table(np.zeros(n), states)
    out = crossing.reservoir(tab, clono, n_perm=1000)
    assert out["p_perm"] > 0.05
