"""État effecteur CD4 par cellule (Th2 vs Th1 vs Treg), pour la question D1.

Pourquoi ce module existe
-------------------------
D1 demande s'il existe une signature TCR associée à l'état effecteur Th2,
séparable de Th1/Treg, à l'intérieur d'un même dataset. Il faut donc un label
d'état par cellule. Le schéma de données (gelé, voir docs/SCHEMA.md) ne porte pas
de colonne d'état, et le re-scope (PLAN.md, prompt B2) précise que le label
"vient de B3 ou des clusters transcriptionnels du dataset".

Ce module dérive l'état de façon autonome, sans importer le code de B3:
  * Source `markers` (défaut), scoring de modules de marqueurs canoniques sur le
    transcriptome via scanpy.score_genes, puis label = module au score maximal.
  * Source `bridge`, si B3 dépose un export convenu
    `data/processed/<id>/state_labels.csv` (colonnes cell_id, state), on le lit
    tel quel (lecture seule, jamais le code de B3).

Limite assumée, le transfert de signature d'état entre espèces et plateformes est
fragile (cross-species label transfer). On reste hypothèse-generating, le label
d'état est un proxy transcriptionnel, pas une vérité terrain.

Sur les fixtures (gènes synthétiques `gene0..`, aucun marqueur réel), aucun module
n'a de marqueur présent. On bascule alors sur un pseudo-clustering déterministe,
explicitement étiqueté bruit (`state_source='fixture_pseudocluster_noise'`), pour
exercer la mécanique D1/D2 de bout en bout sans donner de sens biologique.

Sources des marqueurs
---------------------
Modules CD4 effecteurs classiques, symboles HGNC/MGI (match insensible à la casse,
donc valables souris et humain):
  * Th2, GATA3 IL4 IL5 IL13 IL1RL1(ST2) IL17RB HPGDS PTGDR2(CRTH2) AREG IL9.
  * Th1, TBX21 IFNG CXCR3 STAT1 IL12RB2 CCL5 IL18R1.
  * Treg, FOXP3 IL2RA IKZF2 CTLA4 TNFRSF18 IL10 IKZF4.
Références usuelles, Zhu/Paul (Th differentiation), Wensveen/Mjösberg pour ST2/CRTH2
en type 2, Sakaguchi pour Treg. Le module Tfh (CXCR5 BCL6 PDCD1 IL21 ICOS) est
scoré pour information mais n'entre pas dans le contraste binaire Th2 vs Th1/Treg.
"""
from __future__ import annotations

from src.common import io as common_io

# Modules de marqueurs (symboles canoniques, match insensible à la casse).
MARKERS: dict[str, list[str]] = {
    "th2": ["GATA3", "IL4", "IL5", "IL13", "IL1RL1", "IL17RB", "HPGDS", "PTGDR2", "AREG", "IL9"],
    "th1": ["TBX21", "IFNG", "CXCR3", "STAT1", "IL12RB2", "CCL5", "IL18R1"],
    "treg": ["FOXP3", "IL2RA", "IKZF2", "CTLA4", "TNFRSF18", "IL10", "IKZF4"],
    "tfh": ["CXCR5", "BCL6", "PDCD1", "IL21", "ICOS"],
}

# Modules entrant dans le contraste D1 (Th2 vs le reste effecteur).
CORE_STATES = ("th2", "th1", "treg")


# Annotations natives utilisables comme label d'état gold-standard, par dataset.
# La clé est le dataset_id, la valeur indique la colonne obs native et le mapping
# cluster natif -> état cœur. Permet une analyse de sensibilité face au scoring de
# marqueurs (le label natif est l'annotation publiée des auteurs). On ne mappe que
# les clusters interprétables en Th2 / Th1 / Treg, les autres restent 'unassigned'
# et sortent du contraste.
NATIVE_STATE_MAP: dict[str, dict] = {
    # Rahimi (asthme, GSE297584), annotation des auteurs sur les CD4 T.
    "asthma_airway_rahimi": {
        "column": "annotation_native",
        "labels": {
            "6. CD4T : IL13, IL17RB": "th2",
            "1. CD4T : IFNG, CXCR6": "th1",
            "5. CD4T : FOXP3, IL2RA": "treg",
        },
    },
}


def native_state(df_dataset, dataset_id):
    """État depuis l'annotation native du dataset, ou None si non configurée/absente.

    df_dataset: sous-DataFrame tidy d'un seul dataset (porte les colonnes obs, dont
    l'annotation native conservée par data.load_paired_cells). Renvoie une Series
    indexée comme df_dataset, valeurs th2/th1/treg/unassigned.
    """
    import pandas as pd

    cfg = NATIVE_STATE_MAP.get(dataset_id)
    if cfg is None or cfg["column"] not in df_dataset.columns:
        return None
    mapped = df_dataset[cfg["column"]].astype(str).map(cfg["labels"])
    return mapped.fillna("unassigned")


def available_markers(var_names) -> dict[str, list[str]]:
    """Pour chaque module, la liste des marqueurs présents dans var_names.

    Le match est insensible à la casse (souris `Il4` ~ humain `IL4`).
    """
    present = {str(v).upper(): str(v) for v in var_names}
    out: dict[str, list[str]] = {}
    for module, genes in MARKERS.items():
        out[module] = [present[g] for g in genes if g in present]
    return out


def _standardized_mean_score(adata, genes):
    """Score = moyenne des expressions z-scorées des marqueurs présents.

    Repli robuste de scanpy.score_genes quand le panel est petit (ex panel ciblé
    type canf_human) ou que la sélection de gènes contrôle échoue. Sans correction
    de fond, mais sans dépendance à un pool de gènes contrôle.
    """
    import numpy as np

    idx = [list(adata.var_names).index(g) for g in genes]
    X = adata[:, idx].X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    mu = X.mean(axis=0)
    sd = X.std(axis=0)
    sd[sd == 0] = 1.0
    return ((X - mu) / sd).mean(axis=1)


def _score_with_scanpy(adata, avail: dict[str, list[str]]):
    """Score chaque module. scanpy.score_genes si possible, sinon moyenne z-scorée.

    Renvoie un dict module->Series (index cell_id).
    """
    import pandas as pd
    import scanpy as sc

    scores = {}
    for module, genes in avail.items():
        if not genes:
            continue
        try:
            key = f"_state_score_{module}"
            sc.tl.score_genes(adata, gene_list=genes, score_name=key,
                              ctrl_size=min(50, max(1, adata.n_vars - 1)))
            scores[module] = adata.obs[key].astype(float)
            del adata.obs[key]
        except Exception:
            vals = _standardized_mean_score(adata, genes)
            scores[module] = pd.Series(vals, index=adata.obs_names.astype(str))
    return scores


def _pseudostate_fallback(adata):
    """Fixtures sans marqueur, pseudo-états déterministes (bruit, sanity uniquement).

    KMeans à 3 groupes sur l'expression, mappés aux trois états cœur par taille de
    cluster décroissante. Aucun sens biologique, sert juste à fournir 3 classes
    pour exercer D1/D2 de bout en bout.
    """
    import numpy as np
    import pandas as pd
    from sklearn.cluster import KMeans

    X = adata.X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    n = X.shape[0]
    k = min(3, n)
    labels = KMeans(n_clusters=k, n_init=5, random_state=0).fit_predict(X)
    # ordre déterministe par taille de cluster
    order = pd.Series(labels).value_counts().index.tolist()
    mapping = {}
    for cl, state in zip(order, CORE_STATES):
        mapping[cl] = state
    states = [mapping.get(c, "unassigned") for c in labels]
    return pd.Series(states, index=adata.obs_names.astype(str))


def score_states(adata, margin: float = 0.0):
    """Score les modules et attribue un état par cellule.

    Renvoie (labels: Series cell_id->state, source: str, detail: dict).
    Règle d'attribution, état = module cœur (th2/th1/treg) au score le plus élevé,
    à condition que l'écart au deuxième dépasse `margin`, sinon 'unassigned'. Si
    moins de deux modules cœur ont des marqueurs présents, la séparation n'a pas de
    sens et on bascule sur le fallback fixture (bruit).
    """
    import numpy as np
    import pandas as pd

    avail = available_markers(adata.var_names)
    core_present = [m for m in CORE_STATES if avail.get(m)]
    detail = {"markers_found": {m: avail.get(m, []) for m in MARKERS}}

    if len(core_present) < 2:
        detail["reason"] = "moins de 2 modules cœur avec marqueurs présents"
        return _pseudostate_fallback(adata), "fixture_pseudocluster_noise", detail

    scores = _score_with_scanpy(adata, {m: avail[m] for m in core_present})
    score_df = pd.DataFrame(scores)  # colonnes = modules cœur présents
    top = score_df.idxmax(axis=1)
    sorted_vals = np.sort(score_df.to_numpy(), axis=1)
    gap = sorted_vals[:, -1] - sorted_vals[:, -2]
    labels = np.where(gap > margin, top.to_numpy(), "unassigned")
    detail["n_per_state"] = pd.Series(labels).value_counts().to_dict()
    return pd.Series(labels, index=adata.obs_names.astype(str)), "markers", detail


def _read_bridge_sidecar(dataset_id: str):
    """Lit l'export d'état de B3 si présent, sinon None. Lecture seule."""
    import pandas as pd

    path = common_io.PROCESSED_DIR / dataset_id / "state_labels.csv"
    if not path.exists():
        return None
    sc = pd.read_csv(path, dtype=str)
    if not {"cell_id", "state"}.issubset(sc.columns):
        return None
    return pd.Series(sc["state"].values, index=sc["cell_id"].astype(str))


def state_labels(dataset_id: str, source: str = "fixture", prefer_bridge: bool = True):
    """État par cellule d'un dataset. Renvoie (Series cell_id->state, state_source).

    Si `prefer_bridge` et un export B3 existe dans data/processed/<id>/, on l'utilise
    (state_source='bridge'). Sinon scoring de marqueurs, avec fallback fixture.
    """
    if prefer_bridge:
        bridge = _read_bridge_sidecar(dataset_id)
        if bridge is not None:
            return bridge, "bridge"
    adata = common_io.load_dataset(dataset_id, source=source)
    labels, src, _ = score_states(adata)
    return labels, src


def add_state_column(df, source: str = "fixture", prefer_bridge: bool = True,
                     prefer_native: bool = False):
    """Ajoute `state` et `state_source` au DataFrame tidy (clé dataset_id + cell_id).

    df: sortie de data.load_paired_cells. Renvoie (df enrichi, dict id->state_source).
    Les cellules sans état mappable restent 'unassigned'.

    Ordre de priorité par dataset, si `prefer_native` et une annotation native est
    configurée et présente, on l'utilise (state_source='native_annotation'); sinon
    le sidecar B3 si `prefer_bridge`; sinon le scoring de marqueurs (avec fallback
    fixture). Le label natif sert l'analyse de sensibilité demandée par la coordination.
    """
    df = df.copy()
    df["state"] = "unassigned"
    df["state_source"] = ""
    sources: dict[str, str] = {}
    for ds_id in sorted(df["dataset_id"].unique()):
        mask = df["dataset_id"] == ds_id
        native = native_state(df.loc[mask], ds_id) if prefer_native else None
        if native is not None:
            df.loc[mask, "state"] = native.values
            df.loc[mask, "state_source"] = "native_annotation"
            sources[ds_id] = "native_annotation"
            continue
        labels, src = state_labels(ds_id, source=source, prefer_bridge=prefer_bridge)
        sources[ds_id] = src
        mapped = df.loc[mask, "cell_id"].astype(str).map(labels)
        df.loc[mask, "state"] = mapped.fillna("unassigned").values
        df.loc[mask, "state_source"] = src
    return df, sources


def to_binary_th2(df):
    """Réduit `state` au contraste D1 binaire: 'th2' vs 'rest' (th1+treg).

    Les 'unassigned' et 'tfh' sont mis à NA (exclus du contraste). Renvoie une Series
    alignée sur df.index avec valeurs {'th2', 'rest', <NA>}.
    """
    import pandas as pd

    s = df["state"].astype(str)
    out = pd.Series(pd.NA, index=df.index, dtype="object")
    out[s == "th2"] = "th2"
    out[s.isin(["th1", "treg"])] = "rest"
    return out
