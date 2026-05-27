"""Écriture/mise à jour de data/processed/manifest.json.

Le manifest est la seule trace versionnée des données produites (data/ est
gitignored). Une entrée par dataset livré, voir docs/SCHEMA.md.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from src.ingestion.config import PROCESSED_DIR

MANIFEST_PATH = PROCESSED_DIR / "manifest.json"
SCHEMA_VERSION = 1


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def entry_for(adata, h5ad_path: Path) -> dict:
    """Construit l'entrée manifest d'un dataset à partir de son AnnData écrit."""
    n_cells = int(adata.n_obs)
    frac_paired = (float(adata.obs["has_paired_tcr"].mean())
                   if n_cells else 0.0)
    uns = dict(adata.uns.get("dataset", {}))
    return {
        "id": uns.get("id", h5ad_path.parent.name),
        "accession": uns.get("accession", ""),
        "doi": uns.get("doi", ""),
        "species": uns.get("species", ""),
        "allergen": uns.get("allergen", ""),
        "platform": uns.get("platform", ""),
        "version": SCHEMA_VERSION,
        "hash": file_sha256(h5ad_path),
        "n_cells": n_cells,
        "n_genes": int(adata.n_vars),
        "frac_paired_tcr": round(frac_paired, 4),
    }


def load() -> dict:
    if MANIFEST_PATH.exists():
        return json.loads(MANIFEST_PATH.read_text())
    return {"schema_version": SCHEMA_VERSION, "datasets": {}}


def upsert(entry: dict) -> dict:
    """Insère/remplace l'entrée d'un dataset et réécrit le manifest."""
    man = load()
    man["datasets"][entry["id"]] = entry
    MANIFEST_PATH.parent.mkdir(parents=True, exist_ok=True)
    MANIFEST_PATH.write_text(json.dumps(man, indent=2, sort_keys=True) + "\n")
    return man
