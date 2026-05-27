"""Le scoring d'état doit retrouver un signal planté et rejeter le bruit."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd

from src.bridge import signatures
from src.bridge.state_scoring import score_states


def _adata(X, var_names, species="human"):
    n = X.shape[0]
    obs = pd.DataFrame({
        "cell_id": [f"c{i}" for i in range(n)],
        "species": species,
    })
    a = ad.AnnData(X=X.astype("float32"), obs=obs,
                   var=pd.DataFrame(index=var_names))
    a.uns["dataset"] = {"species": species}
    return a


def test_planted_states_recovered():
    """Deux groupes, l'un sur-exprimant les gènes progéniteur, l'autre effecteur."""
    mods = signatures.STATE_SIGNATURES_HUMAN
    genes = sorted({g for v in mods.values() for g in v}) + [f"bg{i}" for i in range(40)]
    gi = {g: i for i, g in enumerate(genes)}
    rng = np.random.default_rng(0)
    n = 200
    X = rng.normal(0.5, 0.1, size=(n, len(genes)))
    half = n // 2
    for g in mods["progenitor"]:
        X[:half, gi[g]] += 6.0
    for g in mods["th2_effector"]:
        X[half:, gi[g]] += 6.0
    a = _adata(np.clip(X, 0, None), genes)

    res = score_states(a)
    assert res.state_source == "score_genes"
    states = res.table["state"].to_numpy()
    # le premier groupe doit pencher progéniteur, le second effecteur
    assert (states[:half] == "progenitor").mean() > 0.6
    assert (states[half:] == "th2_effector").mean() > 0.6
    # axe de différenciation: négatif (progéniteur) vs positif (effecteur)
    diff = res.table["diff_axis"].to_numpy()
    assert diff[:half].mean() < diff[half:].mean()


def test_low_coverage_falls_back_to_noise():
    """Sans marqueur présent, on bascule sur le pseudo-état bruit."""
    genes = [f"gene{i}" for i in range(50)]
    rng = np.random.default_rng(1)
    a = _adata(rng.normal(1, 0.5, size=(120, 50)).clip(0), genes)
    res = score_states(a)
    assert res.state_source == "pseudocluster_noise"
    assert set(res.table["state"]) <= set(signatures.STATE_SIGNATURES_HUMAN)
