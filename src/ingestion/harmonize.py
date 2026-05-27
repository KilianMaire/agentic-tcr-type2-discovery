"""Assemblage d'objets AnnData conformes à docs/SCHEMA.md.

Toute la logique de mise en conformité passe par `build_anndata`, qui garantit
les colonnes obs obligatoires, le layer counts, X en log1p, et uns["dataset"].
Les harmoniseurs par dataset (voir datasets.py) préparent une table obs et une
matrice, puis délèguent ici.
"""
from __future__ import annotations

from src.common.schema import REQUIRED_OBS_COLUMNS

# Colonnes TCR remplies à vide pour les datasets sans VDJ (Seumois).
TCR_COLUMNS = (
    "tcr_alpha_v", "tcr_alpha_j", "tcr_alpha_cdr3",
    "tcr_beta_v", "tcr_beta_j", "tcr_beta_cdr3",
    "clonotype_id",
)


def build_anndata(X, counts, obs, var, uns_dataset):
    """Construit un AnnData conforme.

    X        matrice (cellules x gènes), sera normalisée log1p si non déjà fait.
    counts   comptes bruts, stockés en layers["counts"]. None autorisé quand le
             dépôt ne fournit pas de comptes bruts (relaxé le 2026-05-27, voir
             docs/SCHEMA.md). Dans ce cas la couche est omise, jamais remplie
             avec une matrice normalisée.
    obs      DataFrame, doit contenir au moins cell_id et donor_id, le reste est
             complété/réordonné ici.
    var      DataFrame des gènes (index = symboles).
    uns_dataset  dict descripteur (id, species, allergen, platform, accession,
             doi, counts_available, gex_processing).
    """
    import anndata as ad
    import numpy as np
    import scanpy as sc

    obs = _ensure_obs_columns(obs.copy(), species=uns_dataset["species"],
                              allergen=uns_dataset["allergen"])
    obs.index = obs["cell_id"].astype(str)

    adata = ad.AnnData(X=X.astype("float32"), obs=obs, var=var.copy())
    if counts is not None:
        adata.layers["counts"] = counts.astype("float32")
        # X attendu en log1p de comptes normalisés. Si X == counts, on normalise.
        if _looks_like_counts(adata.X):
            sc.pp.normalize_total(adata, target_sum=1e4)
            sc.pp.log1p(adata)
    adata.uns["dataset"] = dict(uns_dataset)
    return adata


def _looks_like_counts(X) -> bool:
    """Heuristique, X est des comptes bruts si toutes ses valeurs sont entières."""
    import numpy as np

    sample = X[:50] if X.shape[0] > 50 else X
    data = sample.data if hasattr(sample, "data") else np.asarray(sample).ravel()
    if data.size == 0:
        return True
    return bool(np.allclose(data, np.round(data)))


def _ensure_obs_columns(obs, species: str, allergen: str):
    """Ajoute les colonnes obligatoires manquantes avec des valeurs par défaut."""
    defaults = {
        "species": species,
        "allergen": allergen,
        "specificity": "unknown",
        "condition": "",
        "tissue": "",
        "hla_dr": "",
    }
    for col, val in defaults.items():
        if col not in obs.columns:
            obs[col] = val
    for col in TCR_COLUMNS:
        if col not in obs.columns:
            obs[col] = ""
    if "has_paired_tcr" not in obs.columns:
        obs["has_paired_tcr"] = _compute_paired(obs)
    # types stables et ordre du schéma
    obs["has_paired_tcr"] = obs["has_paired_tcr"].astype(bool)
    for col in REQUIRED_OBS_COLUMNS:
        if col != "has_paired_tcr":
            obs[col] = obs[col].astype(str).fillna("")
    # colonnes obligatoires d'abord, colonnes natives supplémentaires ensuite
    extra = [c for c in obs.columns if c not in REQUIRED_OBS_COLUMNS]
    return obs[list(REQUIRED_OBS_COLUMNS) + extra]


def _compute_paired(obs):
    """has_paired_tcr vrai si alpha (v) et beta (v) tous deux présents."""
    a = obs.get("tcr_alpha_v", "")
    b = obs.get("tcr_beta_v", "")
    a = a.fillna("").astype(str) if hasattr(a, "fillna") else a
    b = b.fillna("").astype(str) if hasattr(b, "fillna") else b
    if hasattr(a, "str"):
        return (a.str.len() > 0) & (b.str.len() > 0)
    return False
