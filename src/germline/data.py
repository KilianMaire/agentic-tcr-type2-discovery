"""Chargement et mise en forme des datasets pour l'analyse germline.

On lit les AnnData via le contrat partagé (`src.common.io.load_dataset`), jamais
par un chemin codé en dur, pour basculer fixture <-> processed sans toucher au code.
On ne garde que les cellules avec TCR apparié et on produit un DataFrame "tidy"
(une ligne par cellule) enrichi des noms de gènes normalisés et des clés
d'orthogroupe, prêt pour l'usage V/J, l'enrichissement et la convergence.
"""
from __future__ import annotations

from pathlib import Path

from src.common import io as common_io
from src.common.schema import validate_obs
from src.germline import ortholog_map as om


# Colonnes TCR qu'on normalise (gènes uniquement, pas les CDR3).
_GENE_COLS = ("tcr_alpha_v", "tcr_alpha_j", "tcr_beta_v", "tcr_beta_j")


def discover_dataset_ids(source: str = "fixture") -> list[str]:
    """Liste les dataset_id disponibles pour une source donnée.

    fixture  -> tests/fixtures/<id>.h5ad
    processed -> data/processed/<id>/cells.h5ad
    """
    if source == "fixture":
        return sorted(p.stem for p in common_io.FIXTURE_DIR.glob("*.h5ad"))
    if source == "processed":
        root = common_io.PROCESSED_DIR
        if not root.exists():
            return []
        return sorted(p.name for p in root.iterdir() if (p / "cells.h5ad").exists())
    raise ValueError(f"source inconnue: {source!r}")


def load_paired_cells(dataset_ids: list[str] | None = None, source: str = "fixture"):
    """Charge les datasets et renvoie un DataFrame tidy des cellules TCR appariées.

    Un dataset sans aucune cellule `has_paired_tcr` (ex Seumois, transcriptome
    seul) est ignoré avec une note. Un dataset absent en `processed` est ignoré
    (B1 livre par étapes), ce qui permet de relancer la pipeline au fil des livraisons.
    Renvoie (df, report) ou report est un dict id -> statut.
    """
    import pandas as pd

    if dataset_ids is None:
        dataset_ids = discover_dataset_ids(source)

    frames = []
    report: dict[str, str] = {}
    for ds_id in dataset_ids:
        try:
            adata = common_io.load_dataset(ds_id, source=source)
        except FileNotFoundError:
            report[ds_id] = "absent (non livré par B1)"
            continue

        problems = validate_obs(adata.obs)
        if problems:
            report[ds_id] = f"non conforme: {problems}"
            continue

        obs = adata.obs.copy()
        # coercition booléenne robuste de has_paired_tcr
        paired = obs["has_paired_tcr"].astype(str).str.lower().isin({"true", "1"})
        n_paired = int(paired.sum())
        if n_paired == 0:
            report[ds_id] = "aucune cellule TCR appariée (ignoré)"
            continue

        sub = obs.loc[paired].copy()
        sub["dataset_id"] = ds_id
        if "dataset" in adata.uns and isinstance(adata.uns["dataset"], dict):
            sub["platform"] = adata.uns["dataset"].get("platform", "")
        else:
            sub["platform"] = ""
        frames.append(sub)
        report[ds_id] = f"{n_paired} cellules appariées"

    if not frames:
        return pd.DataFrame(), report

    df = pd.concat(frames, ignore_index=True)

    # Normalisation des noms de gènes + clés d'orthogroupe.
    for col in _GENE_COLS:
        df[col + "_norm"] = df[col].map(om.normalize_gene)
    # clé d'orthogroupe pour V et J de chaque chaine (None si non appariable)
    for chain, vcol, jcol in (
        ("alpha", "tcr_alpha_v_norm", "tcr_alpha_j_norm"),
        ("beta", "tcr_beta_v_norm", "tcr_beta_j_norm"),
    ):
        df[f"{vcol}_og"] = [
            om.shared_ortholog_key(g, sp) for g, sp in zip(df[vcol], df["species"])
        ]
        df[f"{jcol}_og"] = [
            om.shared_ortholog_key(g, sp) for g, sp in zip(df[jcol], df["species"])
        ]

    return df, report
