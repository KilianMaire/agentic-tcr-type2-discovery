"""Téléchargement de fichiers déposés sur Zenodo, par identifiant de record.

Symétrique de geo.py mais pour les dépôts Zenodo (ex. la référence TCR
pan-maladie huARdb v2). Les fichiers sont mis en cache dans data/raw/<id>/, on
ne re-télécharge pas un fichier déjà présent avec la bonne taille.
"""
from __future__ import annotations

import json
import urllib.request
from pathlib import Path

API = "https://zenodo.org/api/records/{record}"
_UA = {"User-Agent": "meta-ingestion/0.1"}


def list_files(record: str) -> dict[str, str]:
    """Mappe nom de fichier -> URL de téléchargement pour un record Zenodo."""
    req = urllib.request.Request(API.format(record=record), headers=_UA)
    with urllib.request.urlopen(req, timeout=60) as resp:
        doc = json.load(resp)
    return {f["key"]: f["links"]["self"] for f in doc["files"]}


def download_file(record: str, filename: str, dest_dir: Path) -> Path:
    """Télécharge un fichier d'un record Zenodo dans dest_dir, cache si présent."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / filename
    url = list_files(record)[filename]
    req = urllib.request.Request(url, headers=_UA)
    with urllib.request.urlopen(req, timeout=1200) as resp:
        remote_size = int(resp.headers.get("Content-Length", "0"))
        if dest.exists() and remote_size and dest.stat().st_size == remote_size:
            return dest
        with dest.open("wb") as fh:
            while chunk := resp.read(1 << 20):
                fh.write(chunk)
    return dest
