"""Chargement des datasets harmonisés. Gelé sur main, voir docs/SCHEMA.md.

Les chantiers d'analyse passent toujours par load_dataset, jamais par un chemin
codé en dur, pour pouvoir basculer entre fixtures et données réelles.
"""
from __future__ import annotations

from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
PROCESSED_DIR = REPO_ROOT / "data" / "processed"
FIXTURE_DIR = REPO_ROOT / "tests" / "fixtures"


def dataset_path(dataset_id: str, source: str = "processed") -> Path:
    """source vaut 'processed' (vraies données B1) ou 'fixture' (synthétique)."""
    if source == "processed":
        return PROCESSED_DIR / dataset_id / "cells.h5ad"
    if source == "fixture":
        return FIXTURE_DIR / f"{dataset_id}.h5ad"
    raise ValueError(f"source inconnue: {source!r}")


def load_dataset(dataset_id: str, source: str = "processed"):
    """Charge un AnnData conforme. Import local d'anndata pour modules légers."""
    import anndata as ad

    path = dataset_path(dataset_id, source)
    if not path.exists():
        raise FileNotFoundError(
            f"{path} absent. Si source='processed', le chantier B1 n'a pas "
            f"encore livré ce dataset, développer avec source='fixture'."
        )
    return ad.read_h5ad(path)
