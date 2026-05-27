"""Génère des AnnData synthétiques minuscules conformes au schéma.

Permet aux chantiers B2, B3, B4 de développer avant que B1 livre les vraies
données. Lancer: python tests/fixtures/make_fixtures.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from src.common.schema import REQUIRED_OBS_COLUMNS  # noqa: E402

FIXTURE_DIR = Path(__file__).resolve().parent

HUMAN_TRBV = ["TRBV5-1", "TRBV19", "TRBV20-1", "TRBV28", "TRBV9"]
HUMAN_TRAV = ["TRAV12-1", "TRAV8-3", "TRAV26-1", "TRAV1-2", "TRAV41"]
MOUSE_TRBV = ["TRBV29", "TRBV3", "TRBV13-2", "TRBV1", "TRBV2"]
MOUSE_TRAV = ["TRAV6-5", "TRAV13-2", "TRAV7-2", "TRAV14", "TRAV9-2"]


def _make(dataset_id, species, allergen, n_cells=200, n_genes=50, seed=0):
    import anndata as ad
    import pandas as pd

    rng = np.random.default_rng(seed)
    X = rng.poisson(1.0, size=(n_cells, n_genes)).astype("float32")
    trbv = MOUSE_TRBV if species == "mouse" else HUMAN_TRBV
    trav = MOUSE_TRAV if species == "mouse" else HUMAN_TRAV
    # biais volontaire vers le premier V pour donner du signal aux tests
    p = np.array([0.4, 0.2, 0.2, 0.1, 0.1])
    bv = rng.choice(trbv, size=n_cells, p=p)
    av = rng.choice(trav, size=n_cells, p=p)
    donors = rng.choice([f"{dataset_id}_d{i}" for i in range(4)], size=n_cells)

    obs = pd.DataFrame({
        "cell_id": [f"{dataset_id}_{i}" for i in range(n_cells)],
        "donor_id": donors,
        "species": species,
        "allergen": allergen,
        "specificity": rng.choice(["specific", "bystander"], size=n_cells, p=[0.7, 0.3]),
        "condition": rng.choice(["allergic", "nonallergic"], size=n_cells),
        "tissue": rng.choice(["blood", "lung"], size=n_cells),
        "tcr_alpha_v": av,
        "tcr_alpha_j": rng.choice(["TRAJ18", "TRAJ21", "TRAJ42"], size=n_cells),
        "tcr_alpha_cdr3": ["CA" + "".join(rng.choice(list("AGSTLVDE"), 9)) + "F" for _ in range(n_cells)],
        "tcr_beta_v": bv,
        "tcr_beta_j": rng.choice(["TRBJ2-7", "TRBJ2-5", "TRBJ2-1"], size=n_cells),
        "tcr_beta_cdr3": ["CASS" + "".join(rng.choice(list("AGSTLVDE"), 8)) + "F" for _ in range(n_cells)],
        "clonotype_id": [f"{dataset_id}_ct{j}" for j in rng.integers(0, 60, size=n_cells)],
        "has_paired_tcr": True,
        "hla_dr": "" if species == "mouse" else rng.choice(["DRB1*04:01", "DRB1*15:01", ""], size=n_cells),
    })
    obs = obs[list(REQUIRED_OBS_COLUMNS)]
    obs.index = obs["cell_id"].astype(str)
    adata = ad.AnnData(X=X, obs=obs)
    adata.layers["counts"] = X.copy()
    adata.var_names = [f"gene{i}" for i in range(n_genes)]
    adata.uns["dataset"] = {
        "id": dataset_id, "species": species, "allergen": allergen,
        "platform": "fixture", "accession": "NA", "doi": "NA",
    }
    out = FIXTURE_DIR / f"{dataset_id}.h5ad"
    adata.write_h5ad(out)
    print(f"wrote {out} ({n_cells} cells)")


def main():
    _make("canf_human", "human", "can_f", seed=1)
    _make("hdm_mouse", "mouse", "der_p", seed=2)
    _make("helminth_mouse", "mouse", "nippostrongylus", seed=3)
    _make("hdm_human_seumois", "human", "der_p", seed=4)  # transcriptome, TCR vide en réel


if __name__ == "__main__":
    main()
