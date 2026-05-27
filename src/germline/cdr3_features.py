"""Propriétés physicochimiques des CDR3, indépendantes de l'orthologie du gène V.

Pourquoi
--------
Le pont germline souris<->humain est fragile (voir ortholog_map.py). Le re-scope
demande donc de faire primer le CDR3 et ses propriétés physicochimiques sur
l'identité du gène V pour caractériser et répliquer une signature de type 2. Ces
features sont calculables à l'identique dans les deux espèces, sans orthologie.

Features par CDR3 (acide aminé):
  * length, longueur de la chaîne.
  * net_charge, charge nette approximative à pH 7 (K,R = +1, D,E = -1, H ~ +0.1).
  * hydrophobicity, hydrophobicité moyenne (échelle Kyte-Doolittle).
  * frac_aromatic, fraction de résidus aromatiques (F,W,Y).
  * frac_tiny, fraction de petits résidus (A,G,S).
  * frac_basic, frac_acidic, fractions de résidus basiques / acides.

On rogne optionnellement les résidus conservés des extrémités (C..F/W germline),
peu informatifs, pour se concentrer sur la boucle de contact antigénique.
"""
from __future__ import annotations

# Échelle d'hydrophobicité Kyte-Doolittle.
_KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
_AROMATIC = set("FWY")
_TINY = set("AGS")
_BASIC = set("KR")
_ACIDIC = set("DE")

FEATURE_NAMES = (
    "length", "net_charge", "hydrophobicity",
    "frac_aromatic", "frac_tiny", "frac_basic", "frac_acidic",
)


def _clean(seq: str) -> str:
    """Garde les 20 acides aminés standard en majuscule."""
    s = str(seq).strip().upper()
    return "".join(c for c in s if c in _KD)


def cdr3_features(seq: str, trim_ends: int = 1) -> dict:
    """Features physicochimiques d'un CDR3. Renvoie un dict (NaN si séquence vide).

    trim_ends: nombre de résidus rognés à chaque extrémité (conservés/germline).
    """
    import math

    s = _clean(seq)
    if len(s) > 2 * trim_ends:
        core = s[trim_ends: len(s) - trim_ends]
    else:
        core = s
    if not core:
        return {name: math.nan for name in FEATURE_NAMES}

    n = len(core)
    charge = sum((1.0 if c in _BASIC else 0.0) - (1.0 if c in _ACIDIC else 0.0)
                 + (0.1 if c == "H" else 0.0) for c in core)
    return {
        "length": float(len(s)),  # longueur du CDR3 entier, pas du cœur
        "net_charge": float(charge),
        "hydrophobicity": float(sum(_KD[c] for c in core) / n),
        "frac_aromatic": float(sum(c in _AROMATIC for c in core) / n),
        "frac_tiny": float(sum(c in _TINY for c in core) / n),
        "frac_basic": float(sum(c in _BASIC for c in core) / n),
        "frac_acidic": float(sum(c in _ACIDIC for c in core) / n),
    }


def add_cdr3_features(df, chain: str = "beta", trim_ends: int = 1):
    """Ajoute les features physicochimiques du CDR3 d'une chaîne au DataFrame tidy.

    Colonnes ajoutées: `cdr3_<chain>_<feature>`. Les cellules sans CDR3 ont des NaN.
    Renvoie une copie du df et la liste des colonnes ajoutées.
    """
    import pandas as pd

    cdr3_col = f"tcr_{chain}_cdr3"
    feats = df[cdr3_col].map(lambda s: cdr3_features(s, trim_ends=trim_ends))
    fdf = pd.DataFrame(list(feats), index=df.index)
    new_cols = [f"cdr3_{chain}_{name}" for name in FEATURE_NAMES]
    fdf.columns = new_cols
    out = pd.concat([df.copy(), fdf], axis=1)
    return out, new_cols
