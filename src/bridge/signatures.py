"""Signatures d'état de différenciation CD4, axe type 2 (chantier B3, D3).

Quatre états le long de l'axe naïf/progéniteur -> effecteur, plus Treg:

* `progenitor`  progéniteur TCF1+ stem-like (TCF7, LEF1, SELL, CCR7, ...). C'est
  le pôle "réservoir" du résultat ImmGenT qu'on généralise hors HDM.
* `tfh`         Tfh-like (CXCR5, BCL6, PDCD1, ...), branche d'aide B.
* `th2_effector` effecteur Th2 terminal (GATA3, IL4, IL5, IL13, IL1RL1, ...).
* `treg`        régulateur (FOXP3, IL2RA, IKZF2, CTLA4).

Les marqueurs sont des symboles humains canoniques. `for_species` les traduit
vers la souris par capitalisation (Tcf7, Gata3, ...), suffisant pour ce noyau de
gènes canoniques (vérifié présent dans helminth_mouse et Seumois). C'est un pont
volontairement simple, sa fragilité cross-espèces est une limite portée dans
FINDINGS.md. L'axe de différenciation D3 (progéniteur vs effecteur) repose sur ces
modules, jamais sur l'identité d'un gène V.

`derive_seumois_th2` raffine le module effecteur Th2 de façon pilotée par les
données depuis hdm_human_seumois (cluster natif TH2 vs le reste), conformément à
la tâche, pour ancrer la signature humaine à l'allergène HDM réel.
"""
from __future__ import annotations

# Modules canoniques, symboles humains. Tenus courts et défendables, pas de
# liste exhaustive: des marqueurs de manuel pour chaque pôle de l'axe.
STATE_SIGNATURES_HUMAN: dict[str, list[str]] = {
    "progenitor": ["TCF7", "LEF1", "SELL", "CCR7", "IL7R", "BACH2", "SLAMF6"],
    "tfh": ["CXCR5", "BCL6", "PDCD1", "TOX2", "IL21"],
    "th2_effector": ["GATA3", "IL4", "IL5", "IL13", "IL1RL1", "CCR8", "HPGDS"],
    "treg": ["FOXP3", "IL2RA", "IKZF2", "CTLA4"],
}

# L'axe de différenciation D3, deux pôles contrastés.
PROGENITOR_POLE = "progenitor"
EFFECTOR_POLE = "th2_effector"


def for_species(species: str) -> dict[str, list[str]]:
    """Retourne les modules dans la nomenclature de l'espèce cible.

    human -> symboles tels quels. mouse -> capitalisation (TCF7 -> Tcf7), qui
    couvre le noyau canonique utilisé ici. Tout autre espèce lève une erreur.
    """
    if species == "human":
        return {k: list(v) for k, v in STATE_SIGNATURES_HUMAN.items()}
    if species == "mouse":
        return {k: [_to_mouse(g) for g in v]
                for k, v in STATE_SIGNATURES_HUMAN.items()}
    raise ValueError(f"espèce non supportée pour les signatures: {species!r}")


def _to_mouse(symbol: str) -> str:
    """TCF7 -> Tcf7, IL1RL1 -> Il1rl1. Première lettre majuscule, reste minuscule."""
    return symbol[:1].upper() + symbol[1:].lower()


def derive_seumois_th2(seumois_adata, n_top: int = 30) -> list[str]:
    """Gènes sur-exprimés dans le cluster TH2 natif de Seumois vs le reste.

    Renvoie jusqu'à n_top symboles (Wilcoxon, scanpy rank_genes_groups), filtrés
    aux gènes positifs et significatifs. Sert de signature Th2 humaine ancrée à
    l'allergène HDM, orthogonale au module canonique. Vide si le label natif ou
    les gènes ne sont pas exploitables (ex. fixtures).
    """
    import scanpy as sc

    obs = seumois_adata.obs
    if "celltype_native" not in obs or "TH2" not in set(obs["celltype_native"]):
        return []
    ad = seumois_adata.copy()
    ad.obs["_grp"] = (ad.obs["celltype_native"].astype(str) == "TH2").map(
        {True: "TH2", False: "rest"}
    )
    sc.tl.rank_genes_groups(ad, "_grp", groups=["TH2"], reference="rest",
                            method="wilcoxon")
    res = ad.uns["rank_genes_groups"]
    names = res["names"]["TH2"]
    lfc = res["logfoldchanges"]["TH2"]
    pvals = res["pvals_adj"]["TH2"]
    out = [str(n) for n, l, p in zip(names, lfc, pvals) if l > 0.5 and p < 0.05]
    return out[:n_top]
