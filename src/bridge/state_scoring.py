"""Scoring des états de différenciation et axe progéniteur vs effecteur (D3).

`score_states` applique `scanpy.tl.score_genes` à chaque module de
`signatures.py`, en standardisant les scores pour les rendre comparables, puis:

* attribue un label d'état discret = argmax des scores standardisés,
* calcule l'axe de différenciation continu `diff_axis` = score effecteur Th2 moins
  score progéniteur (positif = pôle effecteur, négatif = pôle progéniteur TCF1+).

Garde-fou couverture génique. Si trop peu de marqueurs sont présents (cas des
fixtures, ou d'un panel ciblé type canf_human), le scoring n'a pas de sens. On
bascule alors sur un pseudo-état déterministe explicitement étiqueté bruit
(`state_source = pseudocluster_noise`), comme le fait B2, pour que la mécanique
aval tourne sans jamais faire passer du bruit pour un signal.
"""
from __future__ import annotations

from dataclasses import dataclass

from src.bridge import signatures

# Couverture minimale (fraction des marqueurs présents) pour un scoring crédible.
MIN_COVERAGE = 0.5
STATE_ORDER = ("progenitor", "tfh", "th2_effector", "treg")

# Labels d'état natifs (gold-standard du papier), par dataset, mappés sur l'axe.
# Définition de sensibilité demandée par le coordinateur, pour ne pas faire
# reposer le verdict sur le seul scoring de marqueurs. Les clusters hors axe
# type 2 (Th1, Th17/22, low-quality) tombent en "other" et ne pèsent ni sur le
# pôle progéniteur ni sur le pôle effecteur.
NATIVE_STATE_MAPS: dict[str, dict[str, str]] = {
    "asthma_airway_rahimi": {
        "2. CD4T : KLF2, SELL": "progenitor",     # SELL/KLF2, quiescent, proxy TCF1+
        "6. CD4T : IL13, IL17RB": "th2_effector",  # cluster Th2 natif (gold-standard)
        "5. CD4T : FOXP3, IL2RA": "treg",
        # '1. IFNG/CXCR6' (Th1), '4. IL4I1/IL22' (Th17/22), '3. low genes' -> other
    },
}


def native_states(adata, dataset_id: str) -> "StateResult | None":
    """Label d'état depuis l'annotation native du papier, si disponible.

    Renvoie un StateResult où `state` vient du cluster natif mappé sur l'axe, et
    `diff_axis` est un axe grossier (+1 effecteur, -1 progéniteur, 0 sinon).
    None si le dataset n'a pas de carte native ou pas la colonne annotation_native.
    """
    import pandas as pd

    mapping = NATIVE_STATE_MAPS.get(dataset_id)
    if not mapping or "annotation_native" not in adata.obs:
        return None
    ann = adata.obs["annotation_native"].astype(str)
    states = ann.map(mapping).fillna("other")
    diff = states.map({"th2_effector": 1.0, "progenitor": -1.0}).fillna(0.0)
    cell_ids = adata.obs["cell_id"].astype(str).to_numpy()
    table = pd.DataFrame({"state": states.to_numpy(),
                          "diff_axis": diff.to_numpy()}, index=cell_ids)
    table.index.name = "cell_id"
    return StateResult(table=table, state_source="native_annotation", coverage={})


@dataclass
class StateResult:
    """Sortie du scoring d'état pour un dataset."""

    table: "pd.DataFrame"  # noqa: F821  index = cell_id, scores + state + diff_axis
    state_source: str       # 'score_genes' ou 'pseudocluster_noise'
    coverage: dict          # fraction de marqueurs présents par module


def _coverage(modules, present) -> dict:
    return {
        state: (sum(g in present for g in genes) / len(genes) if genes else 0.0)
        for state, genes in modules.items()
    }


def score_states(adata, extra_th2: list[str] | None = None) -> StateResult:
    """Score les 4 états sur un AnnData conforme. Voir docstring du module."""
    import numpy as np
    import pandas as pd
    import scanpy as sc

    species = str(adata.uns.get("dataset", {}).get("species")
                  or adata.obs["species"].iloc[0])
    modules = signatures.for_species(species)
    if extra_th2:
        # raffinement Th2 piloté par Seumois, fusionné au module effecteur
        modules["th2_effector"] = sorted(set(modules["th2_effector"]) | set(extra_th2))

    present = set(adata.var_names)
    coverage = _coverage(modules, present)
    cell_ids = adata.obs["cell_id"].astype(str).to_numpy()

    overall = np.mean([coverage[s] for s in STATE_ORDER])
    if overall < MIN_COVERAGE:
        return _noise_fallback(adata, cell_ids, coverage)

    work = adata.copy()
    score_cols = {}
    for state in STATE_ORDER:
        genes = [g for g in modules[state] if g in present]
        sc.tl.score_genes(work, genes, score_name=f"score_{state}",
                           ctrl_size=min(50, max(10, len(genes) * 5)))
        score_cols[state] = work.obs[f"score_{state}"].to_numpy()

    scores = np.vstack([score_cols[s] for s in STATE_ORDER]).T  # cellules x 4
    # standardisation par état pour comparer des modules de tailles différentes
    z = (scores - scores.mean(0)) / (scores.std(0) + 1e-9)
    state_idx = z.argmax(1)
    states = np.array(STATE_ORDER)[state_idx]

    eff = score_cols[signatures.EFFECTOR_POLE]
    pro = score_cols[signatures.PROGENITOR_POLE]
    diff_axis = eff - pro

    table = pd.DataFrame({
        **{f"score_{s}": score_cols[s] for s in STATE_ORDER},
        "state": states,
        "diff_axis": diff_axis,
    }, index=cell_ids)
    table.index.name = "cell_id"
    return StateResult(table=table, state_source="score_genes", coverage=coverage)


def _noise_fallback(adata, cell_ids, coverage) -> StateResult:
    """Pseudo-états déterministes, étiquetés bruit. Aucun sens biologique."""
    import numpy as np
    import pandas as pd

    n = adata.n_obs
    idx = np.arange(n)
    states = np.array(STATE_ORDER)[idx % len(STATE_ORDER)]
    # axe pseudo-déterministe (moyenne d'expression centrée), juste pour faire
    # tourner l'aval, sans prétention biologique
    x = adata.X
    rowmean = np.asarray(x.mean(1)).ravel() if hasattr(x, "mean") else x.mean(1)
    diff_axis = (rowmean - rowmean.mean()) / (rowmean.std() + 1e-9)
    zeros = np.zeros(n)
    table = pd.DataFrame({
        "score_progenitor": zeros, "score_tfh": zeros,
        "score_th2_effector": zeros, "score_treg": zeros,
        "state": states, "diff_axis": diff_axis,
    }, index=cell_ids)
    table.index.name = "cell_id"
    return StateResult(table=table, state_source="pseudocluster_noise",
                       coverage=coverage)
