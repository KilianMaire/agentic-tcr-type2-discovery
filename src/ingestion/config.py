"""Lecture des descripteurs de datasets (configs/datasets/datasets.yaml).

Le YAML est édité par B1. Ce module donne un accès typé aux entrées sans
imposer de schéma rigide, les champs varient d'un dataset à l'autre.
"""
from __future__ import annotations

from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = REPO_ROOT / "configs" / "datasets" / "datasets.yaml"
RAW_DIR = REPO_ROOT / "data" / "raw"
PROCESSED_DIR = REPO_ROOT / "data" / "processed"


def load_datasets(path: Path = CONFIG_PATH) -> list[dict]:
    """Retourne la liste brute des descripteurs."""
    with path.open() as fh:
        doc = yaml.safe_load(fh)
    return doc["datasets"]


def get_dataset(dataset_id: str, path: Path = CONFIG_PATH) -> dict:
    """Descripteur d'un dataset par id, KeyError-like si absent."""
    for ds in load_datasets(path):
        if ds["id"] == dataset_id:
            return ds
    raise ValueError(f"dataset inconnu dans {path}: {dataset_id!r}")


def set_accession(dataset_id: str, accession: str, path: Path = CONFIG_PATH) -> None:
    """Met à jour le champ accession d'un dataset, commentaire de fin conservé.

    Édition texte ligne à ligne (pas de round-trip yaml) pour préserver les
    commentaires du fichier et ne toucher que la valeur ciblée.
    """
    lines = path.read_text().splitlines()
    in_target = False
    for i, line in enumerate(lines):
        stripped = line.strip()
        if stripped.startswith("- id:"):
            in_target = stripped.split("id:", 1)[1].strip() == dataset_id
        if in_target and stripped.startswith("accession:"):
            indent = line[: len(line) - len(line.lstrip())]
            comment = f"  #{line.split('#', 1)[1]}" if "#" in line else ""
            lines[i] = f'{indent}accession: "{accession}"{comment}'
            path.write_text("\n".join(lines) + "\n")
            return
    raise ValueError(f"champ accession introuvable pour {dataset_id!r}")
