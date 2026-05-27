"""Statistiques QC par dataset, agrégées dans analyses/ingestion/QC.md.

On calcule les chiffres ici, le rendu Markdown est fait par cli.py qui assemble
le rapport complet (datasets livrés + blocages documentés).
"""
from __future__ import annotations

from src.common.schema import validate_obs


def qc_stats(adata) -> dict:
    """Chiffres clés d'un AnnData harmonisé, plus le verdict de conformité."""
    obs = adata.obs
    n = int(adata.n_obs)
    problems = validate_obs(obs)
    by_tissue = obs["tissue"].value_counts().to_dict() if n else {}
    by_condition = obs["condition"].value_counts().to_dict() if n else {}
    return {
        "n_cells": n,
        "n_genes": int(adata.n_vars),
        "n_donors": int(obs["donor_id"].nunique()) if n else 0,
        "donors": sorted(obs["donor_id"].unique().tolist()) if n else [],
        "frac_paired_tcr": round(float(obs["has_paired_tcr"].mean()), 4) if n else 0.0,
        "by_tissue": {str(k): int(v) for k, v in by_tissue.items()},
        "by_condition": {str(k): int(v) for k, v in by_condition.items()},
        "conformity_problems": problems,
    }
