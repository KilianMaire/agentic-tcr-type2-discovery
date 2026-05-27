"""Réduction des annotations de contigs 10x VDJ en une ligne par cellule.

Entrée, un `filtered_contig_annotations.csv` 10x (colonnes barcode, chain,
v_gene, j_gene, cdr3, productive, umis, raw_clonotype_id...).
Sortie, un DataFrame indexé par barcode avec les colonnes TCR du schéma.

On garde la nomenclature V/J native (souris ou humaine), aucun mapping
orthologue, c'est le travail de B2.
"""
from __future__ import annotations

from pathlib import Path


def contigs_to_obs(path: Path):
    """Une ligne par barcode, chaîne alpha/beta la plus exprimée retenue."""
    import pandas as pd

    df = pd.read_csv(path, compression="infer")
    # 10x marque productive en bool ou en chaîne "True"/"None"
    prod = df["productive"].astype(str).str.lower().isin({"true", "1"})
    df = df[prod & df["chain"].isin(["TRA", "TRB"])].copy()
    df["umis"] = pd.to_numeric(df.get("umis", 0), errors="coerce").fillna(0)

    rows: dict[str, dict] = {}
    for chain, prefix in (("TRA", "alpha"), ("TRB", "beta")):
        sub = df[df["chain"] == chain].sort_values("umis", ascending=False)
        top = sub.drop_duplicates("barcode", keep="first").set_index("barcode")
        for bc, r in top.iterrows():
            cell = rows.setdefault(bc, {})
            cell[f"tcr_{prefix}_v"] = _clean(r.get("v_gene"))
            cell[f"tcr_{prefix}_j"] = _clean(r.get("j_gene"))
            cell[f"tcr_{prefix}_cdr3"] = _clean(r.get("cdr3"))
            ct = r.get("raw_clonotype_id")
            if _clean(ct):
                cell["clonotype_id"] = _clean(ct)

    out = pd.DataFrame.from_dict(rows, orient="index")
    out.index.name = "barcode"
    return out


def _clean(value) -> str:
    """Normalise None/NaN/'None' 10x en chaîne vide."""
    import pandas as pd

    if value is None or (isinstance(value, float) and pd.isna(value)):
        return ""
    s = str(value).strip()
    return "" if s.lower() in {"none", "nan", ""} else s
