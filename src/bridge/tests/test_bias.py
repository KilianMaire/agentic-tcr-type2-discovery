"""Définition du biais: export B2 si présent, sinon fallback V majoritaire."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd

from src.bridge import bias


def _adata(beta_v, clono):
    n = len(beta_v)
    obs = pd.DataFrame({
        "cell_id": [f"c{i}" for i in range(n)],
        "tcr_beta_v": beta_v,
        "clonotype_id": clono,
    })
    return ad.AnnData(X=np.zeros((n, 2), dtype="float32"), obs=obs,
                      var=pd.DataFrame(index=["g0", "g1"]))


def test_fallback_majority_v(tmp_path):
    a = _adata(["TRBV1", "TRBV1", "TRBV1", "TRBV2", ""], ["x", "y", "z", "w", ""])
    res = bias.biased_mask(a, "ds", export_path=tmp_path / "absent.csv")
    assert res.bias_source == "fallback_majority_v"
    assert res.detail["majority_v"] == ["TRBV1"]
    assert list(res.mask) == [True, True, True, False, False]


def test_b2_export_by_clonotype(tmp_path):
    p = tmp_path / "biased_clonotypes.csv"
    pd.DataFrame({"dataset": ["ds", "ds"], "clonotype_id": ["y", "w"]}).to_csv(p, index=False)
    a = _adata(["TRBV1", "TRBV1", "TRBV2", "TRBV3"], ["x", "y", "z", "w"])
    res = bias.biased_mask(a, "ds", export_path=p)
    assert res.bias_source == "b2_export"
    assert list(res.mask) == [False, True, False, True]


def test_b2_export_filters_by_dataset(tmp_path):
    p = tmp_path / "biased_clonotypes.csv"
    pd.DataFrame({"dataset": ["other"], "clonotype_id": ["y"]}).to_csv(p, index=False)
    a = _adata(["TRBV1", "TRBV1"], ["x", "y"])
    res = bias.biased_mask(a, "ds", export_path=p)
    assert res.mask.sum() == 0  # rien pour ce dataset
