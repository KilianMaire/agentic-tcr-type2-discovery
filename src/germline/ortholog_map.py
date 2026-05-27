"""Mapping orthologue souris <-> humain des segments V et J du TCR.

Pourquoi ce module existe
-------------------------
Comparer l'usage des gènes V/J entre un dataset souris (helminthe, HDM souris)
et un dataset humain (chien Can f) suppose de savoir quel gène souris "correspond"
à quel gène humain. Cette correspondance est, pour les gènes V du TCR, en grande
partie indéfinie. Les loci TRA et TRB de la souris et de l'humain ont subi des
expansions et contractions indépendantes apres la divergence des deux lignées
(environ 90 millions d'années). La majorité des gènes TRBV et TRAV n'ont donc
pas d'orthologue 1:1 identifiable, seulement des relations de famille floues.

Ce module assume cette limite. Il ne force aucune correspondance. Il fournit:
  * un petit ensemble curé de paires raisonnablement acceptées (confiance notée),
  * une liste explicite de gènes sans correspondance 1:1, avec la raison,
  * des fonctions qui renvoient un statut (`mapped`, `no_one_to_one`, `unknown`)
    plutôt que de deviner.

Un exemple immunologique classique est Trbv31 (Arden Vbeta14), un gène V de la
souris qui n'a pas d'orthologue humain 1:1 reconnu. Il est documenté comme tel
ci-dessous à titre d'illustration.

Sources
-------
* IMGT/GENE-DB, Lefranc et al., locus TRA et TRB souris (Mus musculus) et humain
  (Homo sapiens). https://www.imgt.org/genedb/
* IMGT Repertoire, tables de correspondance de nomenclature Arden <-> IMGT pour
  les gènes V beta de la souris. https://www.imgt.org/IMGTrepertoire/
* Bosselut, "T cell antigen recognition", et la littérature de comparaison des
  loci TR montrant l'absence d'orthologie 1:1 généralisée des gènes V.

Toute correspondance ci-dessous est de niveau hypothèse. Le pont souris<->humain
de ce module sert à générer des hypothèses, pas à prouver une orthologie.
"""
from __future__ import annotations

from dataclasses import dataclass


# ----------------------------------------------------------------------------
# Normalisation des noms de gènes
# ----------------------------------------------------------------------------
def normalize_gene(name: str) -> str:
    """Normalise un nom de gène vers la forme IMGT majuscule sans bruit.

    Accepte les variantes MGI souris ('Trbv31'), les espaces, les alleles
    ('TRBV31*01'). Retourne par ex 'TRBV31'. Une chaine vide reste vide.
    """
    if name is None:
        return ""
    s = str(name).strip().upper()
    if not s or s in {"NA", "NAN", "NONE"}:
        return ""
    # retirer l'allele IMGT eventuel
    s = s.split("*", 1)[0]
    s = s.replace(" ", "")
    return s


def gene_type(name: str) -> str:
    """Retourne 'TRAV', 'TRBV', 'TRAJ', 'TRBJ' ou '' selon le prefixe."""
    s = normalize_gene(name)
    for prefix in ("TRAV", "TRBV", "TRAJ", "TRBJ"):
        if s.startswith(prefix):
            return prefix
    return ""


# ----------------------------------------------------------------------------
# Correspondances curées (niveau hypothèse)
# ----------------------------------------------------------------------------
@dataclass(frozen=True)
class Ortholog:
    human: str
    mouse: str
    confidence: str  # 'positional', 'family', 'numbering'
    note: str


# Paires V curées. Volontairement minimal. La confiance est indiquée.
# 'family' = on rapproche au mieux par famille, sans pretendre a un 1:1 strict.
_V_ORTHOLOGS: tuple[Ortholog, ...] = (
    # TRAV1 / TRAV1-2 humain forme le sous-groupe invariant (MAIT/iNKT-like),
    # rapprochement de famille avec TRAV1 souris. Confiance famille.
    Ortholog("TRAV1-2", "TRAV1", "family", "sous-groupe TRAV1, semi-invariant"),
    # La famille TRAV12 existe dans les deux espèces mais n'est pas en bijection.
    # On note la proximité de famille sans imposer un membre précis.
    Ortholog("TRAV12-1", "TRAV12-1", "family", "famille TRAV12, pas de bijection membre a membre"),
)

# Pour les gènes J, la numérotation IMGT est largement parallèle entre souris et
# humain (meme nombre d'ordre de segments le long du locus), ce qui donne une
# correspondance "par numérotation". Elle reste approximative fonctionnellement.
# On la génère pour les segments effectivement rencontrés dans les datasets.
_J_NUMBERING_PARALLEL = {
    "TRAJ31": "TRAJ31",
    "TRAJ21": "TRAJ21",
    "TRAJ42": "TRAJ42",
    "TRBJ2-7": "TRBJ2-7",
    "TRBJ2-5": "TRBJ2-5",
    "TRBJ2-1": "TRBJ2-1",
    "TRBJ1-1": "TRBJ1-1",
}


# Gènes explicitement sans correspondance 1:1, avec la raison. La clé est le
# nom normalisé, la valeur (espèce d'origine, raison).
_NO_ONE_TO_ONE: dict[str, tuple[str, str]] = {
    # Exemple immunologique classique. Trbv31 (Arden Vbeta14) est en orientation
    # inversée a l'extrémité 3' du locus TRB souris. L'humain a TRBV30 dans une
    # position 3' analogue, mais ce n'est pas un orthologue 1:1 reconnu, les
    # familles ayant divergé. On refuse de forcer TRBV31 -> TRBV30.
    "TRBV31": ("mouse", "Arden Vbeta14, gène 3' inversé, pas d'orthologue humain 1:1 reconnu"),
    # Autre exemple de gène V de souris sans bijection humaine propre.
    "TRBV29": ("mouse", "famille divergente, pas de bijection humaine 1:1"),
    # TRBV30 humain, contrepartie positionnelle souvent évoquée pour TRBV31 souris,
    # mais on documente qu'on ne ferme pas la boucle.
    "TRBV30": ("human", "position 3' analogue a TRBV31 souris mais orthologie non établie"),
}


# Index dérivés pour les lookups.
def _build_index():
    human_to_mouse: dict[str, Ortholog] = {}
    mouse_to_human: dict[str, Ortholog] = {}
    for o in _V_ORTHOLOGS:
        human_to_mouse[o.human] = o
        mouse_to_human[o.mouse] = o
    for h, m in _J_NUMBERING_PARALLEL.items():
        o = Ortholog(h, m, "numbering", "numérotation IMGT parallèle, orthologie fonctionnelle approximative")
        human_to_mouse.setdefault(h, o)
        mouse_to_human.setdefault(m, o)
    return human_to_mouse, mouse_to_human


_HUMAN_TO_MOUSE, _MOUSE_TO_HUMAN = _build_index()


# ----------------------------------------------------------------------------
# API
# ----------------------------------------------------------------------------
@dataclass(frozen=True)
class MapResult:
    status: str          # 'mapped', 'no_one_to_one', 'unknown'
    target: str          # nom du gène cible, ou '' si non mappé
    confidence: str      # niveau de confiance, ou ''
    note: str            # explication


def ortholog_status(gene: str, species: str) -> MapResult:
    """Statut d'orthologie d'un gène donné de `species` ('mouse' ou 'human').

    Renvoie un MapResult. Ne devine jamais: un gène inconnu de nos tables et non
    listé comme 'sans 1:1' ressort en statut 'unknown', cible vide.
    """
    g = normalize_gene(gene)
    if not g:
        return MapResult("unknown", "", "", "nom vide")
    if g in _NO_ONE_TO_ONE:
        origin, reason = _NO_ONE_TO_ONE[g]
        return MapResult("no_one_to_one", "", "", reason)
    index = _MOUSE_TO_HUMAN if species == "mouse" else _HUMAN_TO_MOUSE
    if g in index:
        o = index[g]
        target = o.human if species == "mouse" else o.mouse
        return MapResult("mapped", target, o.confidence, o.note)
    return MapResult("unknown", "", "", "absent des tables curées, orthologie non établie")


def to_human(mouse_gene: str) -> MapResult:
    """Mappe un gène souris vers son orthologue humain (statut inclus)."""
    return ortholog_status(mouse_gene, "mouse")


def to_mouse(human_gene: str) -> MapResult:
    """Mappe un gène humain vers son orthologue souris (statut inclus)."""
    return ortholog_status(human_gene, "human")


def shared_ortholog_key(gene: str, species: str) -> str | None:
    """Clé d'orthogroupe commune aux deux espèces, pour aligner les tableaux.

    Renvoie une clé canonique (ex 'OG:TRBJ2-7') si le gène a un orthologue mappé,
    sinon None. Permet de comparer l'usage cross-espèces uniquement sur les gènes
    réellement appariables, sans contaminer la comparaison avec des gènes forcés.
    """
    res = ortholog_status(gene, species)
    if res.status != "mapped":
        return None
    g = normalize_gene(gene)
    if species == "mouse":
        human = res.target
        mouse = g
    else:
        human = g
        mouse = res.target
    return f"OG:{human}|{mouse}"


def no_one_to_one_table() -> list[dict]:
    """Liste documentée des gènes sans correspondance 1:1, pour le rapport."""
    return [
        {"gene": g, "origin_species": origin, "reason": reason}
        for g, (origin, reason) in sorted(_NO_ONE_TO_ONE.items())
    ]
