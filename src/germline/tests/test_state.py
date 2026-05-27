"""Tests du label d'état (state.py): scoring de marqueurs et fallback fixture."""
import numpy as np
import pandas as pd
import pytest

from src.germline import state


def _adata_with_markers():
    """AnnData jouet, 3 groupes de cellules sur-exprimant Th2 / Th1 / Treg."""
    import anndata as ad

    th2 = ["GATA3", "IL4", "IL5", "IL13"]
    th1 = ["TBX21", "IFNG", "CXCR3"]
    treg = ["FOXP3", "IL2RA", "CTLA4"]
    filler = [f"GENE{i}" for i in range(20)]
    genes = th2 + th1 + treg + filler
    rng = np.random.default_rng(0)
    n_each = 40
    blocks = []
    for hi in (th2, th1, treg):
        X = rng.poisson(0.5, size=(n_each, len(genes))).astype("float32")
        for g in hi:
            X[:, genes.index(g)] += rng.poisson(8.0, size=n_each)
        blocks.append(X)
    X = np.vstack(blocks)
    obs = pd.DataFrame(index=[f"c{i}" for i in range(X.shape[0])])
    adata = ad.AnnData(X=np.log1p(X), obs=obs)
    adata.var_names = genes
    truth = ["th2"] * n_each + ["th1"] * n_each + ["treg"] * n_each
    return adata, truth


def test_available_markers_case_insensitive():
    avail = state.available_markers(["Gata3", "il4", "Foxp3", "RandomGene"])
    assert "GATA3" not in avail["th2"]  # on renvoie le nom natif tel que vu
    assert "Gata3" in avail["th2"] and "il4" in avail["th2"]
    assert "Foxp3" in avail["treg"]


def test_score_states_recovers_planted_labels():
    adata, truth = _adata_with_markers()
    labels, src, detail = state.score_states(adata)
    assert src == "markers"
    acc = np.mean(labels.to_numpy() == np.array(truth))
    # le scoring n'a pas à être parfait, mais doit clairement battre le hasard (1/3)
    assert acc > 0.7, f"accuracy={acc}, detail={detail}"


def test_fallback_when_no_markers():
    import anndata as ad
    rng = np.random.default_rng(1)
    X = np.log1p(rng.poisson(1.0, size=(30, 10)).astype("float32"))
    adata = ad.AnnData(X=X, obs=pd.DataFrame(index=[f"c{i}" for i in range(30)]))
    adata.var_names = [f"gene{i}" for i in range(10)]
    labels, src, _ = state.score_states(adata)
    assert src == "fixture_pseudocluster_noise"
    assert set(labels.unique()).issubset({"th2", "th1", "treg", "unassigned"})


def test_native_state_mapping():
    df = pd.DataFrame({
        "dataset_id": ["asthma_airway_rahimi"] * 4,
        "annotation_native": [
            "6. CD4T : IL13, IL17RB",   # th2
            "1. CD4T : IFNG, CXCR6",    # th1
            "5. CD4T : FOXP3, IL2RA",   # treg
            "2. CD4T : KLF2, SELL",     # hors contraste
        ],
    })
    ns = state.native_state(df, "asthma_airway_rahimi")
    assert list(ns) == ["th2", "th1", "treg", "unassigned"]


def test_native_state_absent_returns_none():
    df = pd.DataFrame({"dataset_id": ["helminth_mouse"]})
    assert state.native_state(df, "helminth_mouse") is None
    # dataset configuré mais colonne absente -> None aussi
    df2 = pd.DataFrame({"dataset_id": ["asthma_airway_rahimi"]})
    assert state.native_state(df2, "asthma_airway_rahimi") is None


def test_to_binary_th2_maps_rest_and_na():
    df = pd.DataFrame({"state": ["th2", "th1", "treg", "tfh", "unassigned"]})
    b = state.to_binary_th2(df)
    assert b.iloc[0] == "th2"
    assert b.iloc[1] == "rest" and b.iloc[2] == "rest"
    assert pd.isna(b.iloc[3]) and pd.isna(b.iloc[4])
