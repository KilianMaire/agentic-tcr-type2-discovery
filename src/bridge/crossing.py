"""Croisement état de différenciation x TCR (D3).

Trois questions, chacune testée par permutation (cohérent avec le null empirique
de B2, robuste aux petits effectifs):

1. Clonalité vs axe de différenciation. Les cellules de clones expandus (taille
   >= 2) sont-elles décalées vers le pôle effecteur ou vers le pôle progéniteur
   par rapport aux singletons ? (`clonality_axis`)
2. Biais germline vs axe. Les cellules portant un clonotype/segment biaisé (export
   B2 ou fallback) sont-elles décalées le long de l'axe ? (`bias_axis`)
3. Réservoir progéniteur (logique ImmGenT généralisée). Quelle fraction des
   clonotypes expandus enjambe les deux pôles, c'est-à-dire possède au moins une
   cellule progéniteur ET une cellule effecteur ? Un réservoir TCF1+ alimentant
   des effecteurs clonaux laisse des clonotypes "pont". (`reservoir`)

Aucun seuil d'effet codé en dur, la significativité vient d'un null de permutation
des étiquettes. Sur du bruit (fixtures), aucune des trois ne doit ressortir.
"""
from __future__ import annotations

import numpy as np


def clonotype_sizes(clonotype_id) -> "np.ndarray":  # noqa: F821
    """Taille du clonotype de chaque cellule (clonotype vide = taille 1, isolé)."""
    import pandas as pd

    s = pd.Series(clonotype_id).astype(str).reset_index(drop=True)
    nonempty = s.str.len() > 0
    counts = s[nonempty].value_counts()
    sizes = np.ones(len(s), dtype=int)
    mapped = s.map(counts)
    sizes[nonempty.to_numpy()] = mapped[nonempty].to_numpy()
    return sizes


def _perm_delta_pvalue(values, group_mask, n_perm=2000, seed=0):
    """p bilatérale par permutation sur la différence de médiane entre groupes.

    Renvoie (delta_observé = médiane(groupe) - médiane(reste), p). Groupe et
    reste doivent être non vides, sinon (nan, nan).
    """
    values = np.asarray(values, dtype=float)
    g = np.asarray(group_mask, dtype=bool)
    if g.sum() == 0 or (~g).sum() == 0:
        return float("nan"), float("nan")
    obs = np.median(values[g]) - np.median(values[~g])
    rng = np.random.default_rng(seed)
    n = len(values)
    k = int(g.sum())
    count = 0
    for _ in range(n_perm):
        idx = rng.permutation(n)[:k]
        perm = np.zeros(n, dtype=bool)
        perm[idx] = True
        delta = np.median(values[perm]) - np.median(values[~perm])
        if abs(delta) >= abs(obs):
            count += 1
    return float(obs), (count + 1) / (n_perm + 1)


def _axis_split(diff_axis, mask, label, n_perm, seed):
    delta, p = _perm_delta_pvalue(diff_axis, mask, n_perm=n_perm, seed=seed)
    g = np.asarray(mask, dtype=bool)
    return {
        f"median_axis_{label}": float(np.median(diff_axis[g])) if g.any() else float("nan"),
        f"median_axis_not_{label}": float(np.median(diff_axis[~g])) if (~g).any() else float("nan"),
        "delta_median": delta,            # positif = groupe décalé vers effecteur
        "p_perm": p,
        f"n_{label}": int(g.sum()),
        f"n_not_{label}": int((~g).sum()),
    }


def clonality_axis(state_table, clonotype_id, n_perm=2000, seed=0) -> dict:
    """Q1, axe de différenciation des cellules de clones expandus vs singletons."""
    sizes = clonotype_sizes(clonotype_id)
    expanded = sizes >= 2
    diff = state_table["diff_axis"].to_numpy()
    out = _axis_split(diff, expanded, "expanded", n_perm, seed)
    out["max_clone_size"] = int(sizes.max())
    out["frac_expanded"] = float(expanded.mean())
    return out


def bias_axis(state_table, bias_mask, n_perm=2000, seed=0) -> dict:
    """Q2, axe de différenciation des cellules biaisées vs le reste."""
    diff = state_table["diff_axis"].to_numpy()
    return _axis_split(diff, np.asarray(bias_mask, bool), "biased", n_perm, seed)


def _count_bridging(codes, clono_codes, n_clono, expanded_mask, prog_code, eff_code):
    """Nb de clonotypes expandus ayant >= 1 cellule de chaque pôle. Vectorisé.

    expanded_mask est un booléen sur [0, n_clono). codes et clono_codes sont
    alignés sur les cellules.
    """
    has_prog = np.bincount(clono_codes[codes == prog_code], minlength=n_clono) > 0
    has_eff = np.bincount(clono_codes[codes == eff_code], minlength=n_clono) > 0
    return int(np.sum(expanded_mask & has_prog & has_eff))


def reservoir(state_table, clonotype_id, progenitor="progenitor",
              effector="th2_effector", n_perm=2000, seed=0) -> dict:
    """Q3, fraction de clonotypes expandus enjambant progéniteur et effecteur.

    Contrôle clé. Un gros clonotype touche plusieurs états par hasard, le pont
    n'est informatif que comparé à un null où les labels d'état sont rebattus
    entre cellules à tailles de clonotypes fixées. On rapporte la fraction
    observée, la moyenne du null et un p (le pont observé dépasse-t-il le hasard).
    Un p non significatif veut dire que le "réservoir" n'est qu'un effet de taille.
    """
    import pandas as pd

    s = pd.Series(clonotype_id).astype(str).reset_index(drop=True)
    keep = (s.str.len() > 0).to_numpy()
    states = state_table["state"].to_numpy()[keep]
    clono = s[keep].to_numpy()

    # codes entiers pour un null rapide
    uniq_states, codes = np.unique(states, return_inverse=True)
    state_to_code = {st: i for i, st in enumerate(uniq_states)}
    if progenitor not in state_to_code or effector not in state_to_code:
        return {"n_expanded_clonotypes": 0, "frac_bridging": float("nan"),
                "n_bridging": 0, "frac_bridging_null": float("nan"),
                "p_perm": float("nan")}
    prog_code, eff_code = state_to_code[progenitor], state_to_code[effector]

    uniq_clono, clono_codes = np.unique(clono, return_inverse=True)
    n_clono = len(uniq_clono)
    sizes = np.bincount(clono_codes, minlength=n_clono)
    expanded_mask = sizes >= 2
    n_exp = int(expanded_mask.sum())
    if n_exp == 0:
        return {"n_expanded_clonotypes": 0, "frac_bridging": float("nan"),
                "n_bridging": 0, "frac_bridging_null": float("nan"),
                "p_perm": float("nan")}

    obs = _count_bridging(codes, clono_codes, n_clono, expanded_mask,
                          prog_code, eff_code)
    rng = np.random.default_rng(seed)
    null = np.empty(n_perm)
    ge = 0
    for i in range(n_perm):
        perm = rng.permutation(codes)
        b = _count_bridging(perm, clono_codes, n_clono, expanded_mask,
                            prog_code, eff_code)
        null[i] = b
        if b >= obs:
            ge += 1
    return {
        "n_expanded_clonotypes": int(n_exp),
        "n_bridging": int(obs),
        "frac_bridging": float(obs / n_exp),
        "frac_bridging_null": float(null.mean() / n_exp),
        "p_perm": (ge + 1) / (n_perm + 1),
    }


def state_composition(state_table) -> dict:
    """Comptes par état, pour le rapport."""
    return state_table["state"].value_counts().to_dict()
