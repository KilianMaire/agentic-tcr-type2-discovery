"""Tests D1 (signature.py) avec signal planté et contrôle d'expansion clonale.

On vérifie deux choses qui comptent scientifiquement:
  * quand une vraie séparation physicochimique Th2 vs reste existe et est portée
    par des clonotypes distincts, D1 la détecte ET elle survit au collapse clonal;
  * quand la "séparation" n'est portée que par un clone expandu, elle disparaît
    après collapse, ce qui est exactement le rôle du contrôle.
"""
import numpy as np
import pandas as pd

from src.germline import cdr3_features, signature, state


_AA = list("AGSTLV")


def _build(n_donors=6, per_donor=30, expanded=False, seed=0, dataset_id="ds_a"):
    """Construit un df tidy avec une séparation physicochimique Th2 vs reste.

    Th2 = CDR3 à cœur basique (charge +), reste = cœur acide (charge -). Si
    `expanded`, toutes les cellules Th2 partagent un seul clonotype et un seul CDR3
    (signal purement clonal); sinon chaque cellule a un clonotype distinct.
    """
    rng = np.random.default_rng(seed)
    rows = []
    i = 0
    for d in range(n_donors):
        for _ in range(per_donor):
            is_th2 = rng.random() < 0.5
            if is_th2:
                if expanded:
                    cdr3 = "CASSRRRRRRF"
                    clone = f"{dataset_id}_th2clone"
                else:
                    mid = "".join(rng.choice(_AA, 3))
                    cdr3 = f"CASSRR{mid}RRF"
                    clone = f"{dataset_id}_ct{i}"
            else:
                mid = "".join(rng.choice(_AA, 3))
                cdr3 = f"CASSDD{mid}DDF"
                clone = f"{dataset_id}_ct{i}"
            rows.append({
                "cell_id": f"{dataset_id}_{i}",
                "donor_id": f"{dataset_id}_d{d}",
                "dataset_id": dataset_id,
                "species": "mouse",
                "allergen": "nippostrongylus",
                "specificity": rng.choice(["specific", "bystander"]),
                "condition": "infected",
                "hla_dr": "",
                "clonotype_id": clone,
                "tcr_beta_v_norm": rng.choice(["TRBV1", "TRBV3"]),
                "tcr_beta_cdr3": cdr3,
                "state": "th2" if is_th2 else rng.choice(["th1", "treg"]),
            })
            i += 1
    df = pd.DataFrame(rows)
    df, _ = cdr3_features.add_cdr3_features(df, chain="beta")
    df["state_bin"] = state.to_binary_th2(df)
    return df


def test_physchem_detects_charge_separation():
    df = _build(seed=1)
    res = signature.physchem_association(df, [f"cdr3_beta_{n}" for n in cdr3_features.FEATURE_NAMES])
    charge = res[res["feature"] == "cdr3_beta_net_charge"]
    assert not charge.empty
    assert charge["qvalue"].iloc[0] < 0.05
    assert charge["effect"].iloc[0] > 0.5  # charge plus élevée chez Th2


def test_classifier_high_auroc_on_real_signal():
    df = _build(seed=2)
    res = signature.classifier_auroc(
        df, [f"cdr3_beta_{n}" for n in cdr3_features.FEATURE_NAMES], n_perm=50
    )
    assert not res.empty
    assert res["auroc"].iloc[0] > 0.8
    assert res["pvalue"].iloc[0] < 0.05


def test_control_expansion_artifact_vanishes_after_collapse():
    df = _build(seed=3, expanded=True)
    feats = [f"cdr3_beta_{n}" for n in cdr3_features.FEATURE_NAMES]
    raw = signature.classifier_auroc(df, feats, n_perm=20)
    collapsed = signature.classifier_auroc(signature.collapse_clones(df), feats, n_perm=20)
    # signal présent brut...
    assert not raw.empty and raw["auroc"].iloc[0] > 0.8
    # ...mais le clone Th2 unique s'effondre à 1 ligne, sous le seuil -> plus testable
    assert collapsed.empty or "ds_a" not in set(collapsed["dataset_id"])


def test_genuine_signal_survives_collapse():
    df = _build(seed=4, expanded=False)
    feats = [f"cdr3_beta_{n}" for n in cdr3_features.FEATURE_NAMES]
    collapsed = signature.classifier_auroc(signature.collapse_clones(df), feats, n_perm=20)
    assert not collapsed.empty
    assert collapsed["auroc"].iloc[0] > 0.8  # porté par des clones distincts, robuste


def test_run_d1_smoke():
    df = _build(seed=5)
    tables, summ = signature.run_d1(df, chain="beta", n_perm=20)
    assert "d1_physchem" in tables and "d1_classifier" in tables
    assert summ["auroc_raw"].get("ds_a", 0) > 0.7
