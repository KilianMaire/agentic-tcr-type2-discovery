"""Tests des features physicochimiques du CDR3."""
import math

import pandas as pd

from src.germline import cdr3_features as cf


def test_charge_sign():
    basic = cf.cdr3_features("CASSRRRRF", trim_ends=1)   # cœur riche en R (+)
    acidic = cf.cdr3_features("CASSDDDDF", trim_ends=1)  # cœur riche en D (-)
    assert basic["net_charge"] > acidic["net_charge"]
    assert basic["frac_basic"] > 0 and acidic["frac_acidic"] > 0


def test_empty_is_nan():
    feats = cf.cdr3_features("", trim_ends=1)
    assert all(math.isnan(v) for v in feats.values())


def test_length_uses_full_sequence():
    feats = cf.cdr3_features("CASSLAPGF", trim_ends=1)
    assert feats["length"] == 9.0


def test_add_cdr3_features_columns():
    df = pd.DataFrame({"tcr_beta_cdr3": ["CASSLAPGF", "CASSRRRRF", ""]})
    out, cols = cf.add_cdr3_features(df, chain="beta")
    assert set(cols) == {f"cdr3_beta_{n}" for n in cf.FEATURE_NAMES}
    assert math.isnan(out["cdr3_beta_length"].iloc[2])  # CDR3 vide -> NaN
    assert out["cdr3_beta_net_charge"].iloc[1] > out["cdr3_beta_net_charge"].iloc[0]
