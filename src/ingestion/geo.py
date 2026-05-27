"""Téléchargement de fichiers supplémentaires GEO et lecture 10x.

On passe par le FTP HTTPS de NCBI (ftp.ncbi.nlm.nih.gov), pas d'API key requise.
Les fichiers sont mis en cache dans data/raw/<dataset_id>/, on ne re-télécharge
pas un fichier déjà présent avec la bonne taille.
"""
from __future__ import annotations

import urllib.request
from pathlib import Path

GEO_SERIES_SUPPL = "https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}nnn/{acc}/suppl/"


def _series_stub(accession: str) -> str:
    """GSE181342 -> GSE181 (les 3 derniers chiffres deviennent nnn)."""
    digits = "".join(c for c in accession if c.isdigit())
    return accession.replace(digits[-3:], "", 1) if len(digits) >= 3 else accession


def list_supplementary(accession: str) -> list[str]:
    """Noms des fichiers du répertoire suppl/ d'une série GEO."""
    import re

    url = GEO_SERIES_SUPPL.format(stub=_series_stub(accession), acc=accession)
    with urllib.request.urlopen(url, timeout=60) as resp:
        html = resp.read().decode("utf-8", "replace")
    names = re.findall(r'href="(' + re.escape(accession) + r'[^"]+)"', html)
    # dédoublonne en gardant l'ordre
    seen: dict[str, None] = {}
    for n in names:
        seen.setdefault(n, None)
    return list(seen)


def download_file(accession: str, filename: str, dest_dir: Path) -> Path:
    """Télécharge un fichier suppl GEO dans dest_dir, cache si déjà présent."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / filename
    base = GEO_SERIES_SUPPL.format(stub=_series_stub(accession), acc=accession)
    url = base + filename
    req = urllib.request.Request(url, headers={"User-Agent": "meta-ingestion/0.1"})
    with urllib.request.urlopen(req, timeout=300) as resp:
        remote_size = int(resp.headers.get("Content-Length", "0"))
        if dest.exists() and remote_size and dest.stat().st_size == remote_size:
            return dest
        with dest.open("wb") as fh:
            while chunk := resp.read(1 << 20):
                fh.write(chunk)
    return dest


def download_series(accession: str, dest_dir: Path, only: list[str] | None = None) -> list[Path]:
    """Télécharge tous les fichiers suppl (ou un sous-ensemble `only`)."""
    files = list_supplementary(accession)
    if only is not None:
        files = [f for f in files if any(tok in f for tok in only)]
    return [download_file(accession, f, dest_dir) for f in files]


def read_10x_sample(prefix: Path) -> "ad.AnnData":  # noqa: F821
    """Lit un triplet 10x matrix/barcodes/features préfixé par `prefix`.

    `prefix` est le chemin complet sans le suffixe `_matrix.mtx.gz` etc.
    Garde les symboles de gènes comme var_names, ne conserve que les features
    de type Gene Expression si la colonne feature_type existe.
    """
    import gzip

    import anndata as ad
    import numpy as np
    import pandas as pd
    from scipy.io import mmread

    mtx = mmread(str(prefix.parent / (prefix.name + "_matrix.mtx.gz")))
    # 10x stocke gènes x cellules, AnnData veut cellules x gènes
    X = mtx.T.tocsr().astype("float32")

    with gzip.open(prefix.parent / (prefix.name + "_barcodes.tsv.gz"), "rt") as fh:
        barcodes = [ln.strip() for ln in fh]

    feats = pd.read_csv(
        prefix.parent / (prefix.name + "_features.tsv.gz"),
        sep="\t", header=None, compression="gzip",
    )
    feats.columns = (["gene_id", "gene_symbol", "feature_type"][: feats.shape[1]]
                     + [f"c{i}" for i in range(max(0, feats.shape[1] - 3))])

    var = pd.DataFrame(index=feats.get("gene_symbol", feats["gene_id"]).astype(str))
    var["gene_id"] = feats["gene_id"].values
    if "feature_type" in feats.columns:
        var["feature_type"] = feats["feature_type"].values

    adata = ad.AnnData(X=X, obs=pd.DataFrame(index=barcodes), var=var)
    if "feature_type" in adata.var.columns:
        keep = adata.var["feature_type"].values == "Gene Expression"
        if keep.any():
            adata = adata[:, keep].copy()
    adata.var_names_make_unique()
    return adata
