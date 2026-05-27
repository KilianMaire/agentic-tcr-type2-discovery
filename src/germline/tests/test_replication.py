"""Tests D2 (replication.py): concordance et transfert inter-datasets."""
import numpy as np
import pandas as pd

from src.germline import signature, replication, cdr3_features
from src.germline.tests.test_signature import _build

_FEATS = [f"cdr3_beta_{n}" for n in cdr3_features.FEATURE_NAMES]


def test_type2_datasets_selection():
    df = pd.DataFrame({
        "dataset_id": ["a", "a", "b", "b"],
        "allergen": ["der_p", "der_p", "none", "none"],
    })
    assert replication.type2_datasets(df) == ["a"]


def test_cross_dataset_transfer_high_when_concordant():
    a = _build(seed=10, dataset_id="ds_a")
    b = _build(seed=11, dataset_id="ds_b")
    df = pd.concat([a, b], ignore_index=True)
    transfer = replication.cross_dataset_transfer(df, chain="beta")
    assert not transfer.empty
    # même direction de signal -> transfert nettement au-dessus du hasard
    assert transfer["auroc"].mean() > 0.8


def test_effect_concordance_sign_agreement():
    a = _build(seed=12, dataset_id="ds_a")
    b = _build(seed=13, dataset_id="ds_b")
    df = pd.concat([a, b], ignore_index=True)
    phys = signature.physchem_association(df, _FEATS)
    conc = replication.effect_concordance(phys)
    assert not conc.empty
    assert conc["sign_agreement"].iloc[0] >= 0.7


def test_run_d2_replicates_true_on_concordant_signal():
    a = _build(seed=14, dataset_id="ds_a")
    b = _build(seed=15, dataset_id="ds_b")
    df = pd.concat([a, b], ignore_index=True)
    d1_tables, _ = signature.run_d1(df, chain="beta", n_perm=50)
    _, d2 = replication.run_d2(df, d1_tables, chain="beta", n_perm=50)
    assert d2["n_type2_datasets"] == 2
    assert d2["mean_transfer_auroc"] > 0.7
    assert d2["transfer_null_pvalue"] < 0.05
    assert d2["n_surviving_controls"] >= 2
    assert d2["replicates"] is True


def test_run_d2_false_on_clonal_expansion_artifact():
    # signal porté UNIQUEMENT par un clone Th2 expandu dans chaque dataset
    a = _build(seed=20, dataset_id="ds_a", expanded=True)
    b = _build(seed=21, dataset_id="ds_b", expanded=True)
    df = pd.concat([a, b], ignore_index=True)
    d1_tables, _ = signature.run_d1(df, chain="beta", n_perm=50)
    _, d2 = replication.run_d2(df, d1_tables, chain="beta", n_perm=50)
    # le collapse clonal tue la survie -> pas de réplication, même si le transfert "voit" l'artefact
    assert d2["n_surviving_controls"] < 2
    assert d2["replicates"] is False
