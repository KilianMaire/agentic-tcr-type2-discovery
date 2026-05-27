"""Contrat de données partagé. Gelé sur main, voir docs/SCHEMA.md.

Ne pas modifier hors d'une PR de coordination sur main.
"""
from __future__ import annotations

# Colonnes obligatoires de adata.obs, dans l'ordre documenté.
REQUIRED_OBS_COLUMNS: tuple[str, ...] = (
    "cell_id",
    "donor_id",
    "species",
    "allergen",
    "specificity",
    "condition",
    "tissue",
    "tcr_alpha_v",
    "tcr_alpha_j",
    "tcr_alpha_cdr3",
    "tcr_beta_v",
    "tcr_beta_j",
    "tcr_beta_cdr3",
    "clonotype_id",
    "has_paired_tcr",
    "hla_dr",
)

VALID_SPECIES = frozenset({"human", "mouse"})
VALID_SPECIFICITY = frozenset({"specific", "bystander", "unknown"})


def validate_obs(obs) -> list[str]:
    """Retourne la liste des problèmes de conformité. Vide = conforme.

    obs est un pandas.DataFrame. Import local pour garder ce module léger.
    """
    problems: list[str] = []
    for col in REQUIRED_OBS_COLUMNS:
        if col not in obs.columns:
            problems.append(f"colonne manquante: {col}")
    if "species" in obs.columns:
        bad = set(obs["species"].unique()) - VALID_SPECIES
        if bad:
            problems.append(f"species invalides: {sorted(bad)}")
    if "specificity" in obs.columns:
        bad = set(obs["specificity"].unique()) - VALID_SPECIFICITY
        if bad:
            problems.append(f"specificity invalides: {sorted(bad)}")
    return problems
