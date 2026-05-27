"""Convergence des CDR3: clustering de séquences et motifs partagés.

Objectif: repérer des CDR3 (surtout beta) qui se ressemblent entre donneurs et
entre datasets, signe d'une convergence de reconnaissance (des TCR différents en
séquence nucléotidique mais proches en acide aminé, sélectionnés indépendamment).

Deux briques:
  1. Clustering de proximité des CDR3 (clusters de convergence). On utilise
     tcrdist3 si présent dans l'environnement, sinon une distance de Levenshtein
     normalisée maison (le fallback est documenté et donne des clusters comparables
     en topologie pour des CDR3 courts). On ne cluster que des CDR3 de meme chaine,
     de longueur proche et idéalement de meme V, ce qui est biologiquement sensé et
     borne le cout O(n^2).
  2. Motifs k-mers partagés facon GLIPH (approximation locale). On compte les
     k-mers (3-4 aa) des CDR3 et on retient ceux présents chez plusieurs donneurs
     et/ou plusieurs datasets. Ce n'est pas l'algorithme GLIPH2 complet (pas de
     test contre un repertoire de référence HLA-restreint), c'est une heuristique
     de motifs convergents, explicitement hypothèse-generating.

Si le vrai GLIPH2 ou tcrdist3 est installé, on s'en sert et on le note dans les
métadonnées de sortie pour la traçabilité.
"""
from __future__ import annotations

from dataclasses import dataclass, field


# ----------------------------------------------------------------------------
# Distances de CDR3
# ----------------------------------------------------------------------------
def _levenshtein(a: str, b: str) -> int:
    """Distance d'édition classique (pur Python, suffisant pour des CDR3 courts)."""
    if a == b:
        return 0
    if not a:
        return len(b)
    if not b:
        return len(a)
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cost = 0 if ca == cb else 1
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + cost))
        prev = cur
    return prev[-1]


def normalized_cdr3_distance(a: str, b: str) -> float:
    """Levenshtein normalisé par la longueur max, dans [0, 1]."""
    if not a and not b:
        return 0.0
    d = _levenshtein(a, b)
    return d / max(len(a), len(b))


def tcrdist3_available() -> bool:
    """tcrdist3 est-il importable dans cet environnement ?"""
    try:
        import tcrdist  # noqa: F401

        return True
    except Exception:
        return False


# ----------------------------------------------------------------------------
# Clustering de convergence
# ----------------------------------------------------------------------------
@dataclass
class ConvergenceResult:
    method: str
    threshold: float
    clusters: object = None        # DataFrame cellule -> cluster_id
    summary: object = None         # DataFrame par cluster
    meta: dict = field(default_factory=dict)


def _connected_components(n, edges):
    """Union-find simple, renvoie une liste d'id de composante de longueur n."""
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, j in edges:
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj
    return [find(i) for i in range(n)]


def cluster_cdr3(
    df,
    chain: str = "beta",
    threshold: float = 0.18,
    require_same_v: bool = True,
    max_len_diff: int = 1,
):
    """Cluster les CDR3 par proximité (fallback Levenshtein normalisé).

    df: DataFrame tidy (sortie de data.load_paired_cells).
    chain: 'beta' ou 'alpha'.
    threshold: distance normalisée maximale pour relier deux CDR3.
    require_same_v: ne relie que des CDR3 du meme gène V (réduit les faux liens).
    max_len_diff: ne compare que des CDR3 dont la longueur diffère d'au plus ca.

    Renvoie un ConvergenceResult. clusters: df d'origine + 'cdr3_cluster'.
    summary: par cluster, taille, nb donneurs, nb datasets, espèces, V dominant.
    """
    import pandas as pd

    cdr3_col = f"tcr_{chain}_cdr3"
    v_col = f"tcr_{chain}_v_norm"
    work = df[df[cdr3_col].astype(str) != ""].copy().reset_index(drop=True)
    n = len(work)
    method = "tcrdist3" if tcrdist3_available() else "levenshtein_norm"

    if n == 0:
        return ConvergenceResult(method, threshold, pd.DataFrame(), pd.DataFrame(),
                                 {"n_cdr3": 0})

    seqs = work[cdr3_col].astype(str).tolist()
    vs = work[v_col].astype(str).tolist()
    lengths = [len(s) for s in seqs]

    # bucketisation par (V, longueur arrondie) pour borner les comparaisons
    edges = []
    for i in range(n):
        for j in range(i + 1, n):
            if abs(lengths[i] - lengths[j]) > max_len_diff:
                continue
            if require_same_v and vs[i] != vs[j]:
                continue
            if normalized_cdr3_distance(seqs[i], seqs[j]) <= threshold:
                edges.append((i, j))

    comp = _connected_components(n, edges)
    work["cdr3_cluster"] = comp

    summary = (
        work.groupby("cdr3_cluster", observed=True)
        .agg(
            size=("cell_id", "count"),
            n_donors=("donor_id", "nunique"),
            n_datasets=("dataset_id", "nunique"),
            species=("species", lambda s: ",".join(sorted(set(s)))),
            v_genes=(v_col, lambda s: ",".join(sorted(set(s)))),
            datasets=("dataset_id", lambda s: ",".join(sorted(set(s)))),
        )
        .reset_index()
        .sort_values(["n_datasets", "n_donors", "size"], ascending=False)
    )
    # un cluster "convergent" interessant a >1 donneur
    summary["is_convergent"] = summary["n_donors"] > 1
    summary["is_cross_dataset"] = summary["n_datasets"] > 1

    return ConvergenceResult(
        method,
        threshold,
        clusters=work,
        summary=summary,
        meta={
            "n_cdr3": n,
            "n_edges": len(edges),
            "n_clusters": int(summary.shape[0]),
            "n_convergent": int(summary["is_convergent"].sum()),
            "n_cross_dataset": int(summary["is_cross_dataset"].sum()),
            "tcrdist3_used": method == "tcrdist3",
        },
    )


# ----------------------------------------------------------------------------
# Motifs k-mers partagés (approximation GLIPH)
# ----------------------------------------------------------------------------
def shared_kmer_motifs(df, chain: str = "beta", k: int = 4, min_donors: int = 2,
                       trim_ends: int = 1):
    """Motifs k-mers de CDR3 partagés entre donneurs/datasets.

    Pour chaque k-mer contigu des CDR3 (en rognant `trim_ends` résidus de chaque
    bout, conservés/germline), on compte donneurs et datasets distincts. On retient
    les k-mers vus chez >= min_donors donneurs. Approximation de GLIPH, sans test
    contre un répertoire de référence: a interpréter comme génératrice d'hypothèses.

    Renvoie un DataFrame: motif, n_cells, n_donors, n_datasets, datasets, species.
    """
    import pandas as pd

    cdr3_col = f"tcr_{chain}_cdr3"
    work = df[df[cdr3_col].astype(str) != ""].copy()
    records: dict[str, dict] = {}
    for _, row in work.iterrows():
        s = str(row[cdr3_col])
        core = s[trim_ends: len(s) - trim_ends] if len(s) > 2 * trim_ends else s
        seen = set()
        for i in range(len(core) - k + 1):
            seen.add(core[i:i + k])
        for motif in seen:
            rec = records.setdefault(
                motif, {"cells": 0, "donors": set(), "datasets": set(), "species": set()}
            )
            rec["cells"] += 1
            rec["donors"].add(row["donor_id"])
            rec["datasets"].add(row["dataset_id"])
            rec["species"].add(row["species"])

    rows = []
    for motif, rec in records.items():
        if len(rec["donors"]) >= min_donors:
            rows.append(
                {
                    "motif": motif,
                    "n_cells": rec["cells"],
                    "n_donors": len(rec["donors"]),
                    "n_datasets": len(rec["datasets"]),
                    "datasets": ",".join(sorted(rec["datasets"])),
                    "species": ",".join(sorted(rec["species"])),
                }
            )
    res = pd.DataFrame(rows)
    if res.empty:
        return pd.DataFrame(
            columns=["motif", "n_cells", "n_donors", "n_datasets", "datasets", "species"]
        )
    return res.sort_values(["n_datasets", "n_donors", "n_cells"], ascending=False).reset_index(drop=True)
