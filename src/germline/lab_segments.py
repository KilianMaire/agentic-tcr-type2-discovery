"""Segments TCR d'intérêt fournis par l'utilisateur, et leur positionnement.

Ce module permet de désigner une liste de segments V/J "d'intérêt" (paramétrable)
et de les situer dans l'usage et la convergence observés sur les datasets publics.
On les référence avec leur double nomenclature (Arden historique <-> IMGT).

Le but est de répondre a Q1: ces segments sont-ils des cas isolés, ou la trace
d'un pattern V/J partagé des réponses type 2 (autres allergènes, autres espèces) ?
On reste prudent: l'orthologie souris<->humain de ces gènes est justement le
maillon faible (voir ortholog_map.py).

La liste par défaut (`LAB_SEGMENTS`) est un placeholder neutre, un exemple
générique de segment V de souris. Pour une analyse réelle, fournir ses propres
segments via `make_segments` ou en construisant un tuple de `LabSegment`.
"""
from __future__ import annotations

from dataclasses import dataclass

from src.germline import ortholog_map as om


@dataclass(frozen=True)
class LabSegment:
    imgt: str          # nom IMGT normalisé
    arden: str         # nom Arden historique, ou ''
    chain: str         # 'alpha' ou 'beta'
    kind: str          # 'V' ou 'J'
    species: str       # espèce d'observation
    note: str


def make_segments(specs) -> tuple["LabSegment", ...]:
    """Construit un tuple de segments d'intérêt à partir de specs (dicts ou tuples).

    Chaque spec doit fournir imgt, arden, chain, kind, species, note (les champs
    manquants prennent une valeur neutre). Permet de piloter l'analyse par config.
    """
    out: list[LabSegment] = []
    for s in specs:
        if isinstance(s, LabSegment):
            out.append(s)
        elif isinstance(s, dict):
            out.append(LabSegment(
                s.get("imgt", ""), s.get("arden", ""), s.get("chain", "beta"),
                s.get("kind", "V"), s.get("species", "mouse"), s.get("note", ""),
            ))
        else:
            out.append(LabSegment(*s))
    return tuple(out)


# Placeholder neutre par défaut: un exemple générique de segment V de souris.
# Remplacer par ses propres segments d'intérêt pour une analyse réelle.
LAB_SEGMENTS: tuple[LabSegment, ...] = (
    LabSegment("TRBV1", "", "beta", "V", "mouse",
               "segment V de souris (exemple générique)"),
)


def lab_segment_orthology(segments: tuple[LabSegment, ...] | None = None) -> list[dict]:
    """Statut d'orthologie de chaque segment d'intérêt (pour le rapport)."""
    rows = []
    for seg in (segments if segments is not None else LAB_SEGMENTS):
        res = om.ortholog_status(seg.imgt, seg.species)
        rows.append(
            {
                "imgt": seg.imgt,
                "arden": seg.arden,
                "chain": seg.chain,
                "kind": seg.kind,
                "species": seg.species,
                "ortholog_status": res.status,
                "ortholog_target": res.target,
                "confidence": res.confidence,
                "note": res.note,
            }
        )
    return rows


def _segment_col(seg: LabSegment) -> str:
    return f"tcr_{seg.chain}_{seg.kind.lower()}_norm"


def position_in_usage(df, usage_by_dataset_fn, segment_kinds=("TRBV", "TRAV", "TRAJ"),
                      segments=None):
    """Pour chaque segment d'intérêt, son rang et sa fréquence d'usage par dataset.

    df: tidy cells. usage_by_dataset_fn: usage.usage_by_dataset (injecté pour éviter
    un import circulaire et faciliter les tests). Renvoie un DataFrame:
    imgt, dataset_id, species, freq, rank, n_genes (rang 1 = plus fréquent).
    """
    import pandas as pd

    segs = segments if segments is not None else LAB_SEGMENTS

    # pré-calcule les tables d'usage par type de segment
    seg_to_kind = {"TRBV": "TRBV", "TRAV": "TRAV", "TRAJ": "TRAJ", "TRBJ": "TRBJ"}
    usage_tables = {}
    for kind in segment_kinds:
        usage_tables[kind] = usage_by_dataset_fn(df, seg_to_kind[kind])

    rows = []
    for seg in segs:
        kind = f"TR{seg.chain[0].upper()}{seg.kind}"  # ex beta+V -> TRBV
        table = usage_tables.get(kind)
        if table is None or table.empty:
            continue
        for (ds_id, species), g in table.groupby(["dataset_id", "species"], observed=True):
            g = g.sort_values("n", ascending=False).reset_index(drop=True)
            g["rank"] = g.index + 1
            hit = g[g["gene"] == seg.imgt]
            rows.append(
                {
                    "imgt": seg.imgt,
                    "dataset_id": ds_id,
                    "species": species,
                    "present": not hit.empty,
                    "freq": float(hit["freq"].iloc[0]) if not hit.empty else 0.0,
                    "rank": int(hit["rank"].iloc[0]) if not hit.empty else None,
                    "n_genes": int(g.shape[0]),
                }
            )
    return pd.DataFrame(rows)


def position_in_convergence(conv_result, segments=None):
    """Les CDR3 portant un segment d'intérêt tombent-ils dans des clusters convergents ?

    conv_result: ConvergenceResult (clusters non vide). Renvoie un DataFrame par
    segment beta d'intérêt: nb de cellules, nb dans un cluster convergent (>1 donneur),
    nb dans un cluster cross-dataset.
    """
    import pandas as pd

    clusters = conv_result.clusters
    summary = conv_result.summary
    if clusters is None or clusters.empty:
        return pd.DataFrame()

    conv_ids = set(summary.loc[summary["is_convergent"], "cdr3_cluster"])
    cross_ids = set(summary.loc[summary["is_cross_dataset"], "cdr3_cluster"])

    rows = []
    for seg in (segments if segments is not None else LAB_SEGMENTS):
        # le clustering porte sur une chaine donnée; on filtre sur le V de cette chaine
        v_col = f"tcr_{seg.chain}_v_norm"
        if v_col not in clusters.columns or seg.kind != "V":
            continue
        sub = clusters[clusters[v_col] == seg.imgt]
        if sub.empty:
            rows.append({"imgt": seg.imgt, "n_cells": 0, "n_in_convergent": 0,
                         "n_in_cross_dataset": 0})
            continue
        rows.append(
            {
                "imgt": seg.imgt,
                "n_cells": int(sub.shape[0]),
                "n_in_convergent": int(sub["cdr3_cluster"].isin(conv_ids).sum()),
                "n_in_cross_dataset": int(sub["cdr3_cluster"].isin(cross_ids).sum()),
            }
        )
    return pd.DataFrame(rows)
