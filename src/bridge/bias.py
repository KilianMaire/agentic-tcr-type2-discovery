"""Définition des clonotypes germline-biaisés à croiser avec l'état (D3).

Source primaire, l'export de B2 `analyses/germline/biased_clonotypes.csv`. On ne
lit jamais le code de B2, seulement ce CSV. Schéma attendu, tolérant: une colonne
de clonotype (`clonotype_id` ou `clonotype`) et/ou une colonne de gène V
(`tcr_beta_v`, `v_gene`, `trbv`), avec optionnellement une colonne `dataset` pour
filtrer. Toute cellule dont le clonotype ou le V figure dans l'export est marquée
biaisée.

Fallback quand le CSV n'existe pas encore (cas courant tant que B2 n'a pas livré
sur données réelles). On définit le biais à partir du dataset lui-même: le ou les
gènes TRBV majoritaires (proxy d'usage germline), comme le suggère le prompt. Le
biais sert alors uniquement à bâtir et valider la mécanique de croisement, pas à
conclure. La source est tracée (`bias_source`) pour que FINDINGS ne confonde
jamais un biais B2 réel avec ce proxy.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from src.common.io import REPO_ROOT

B2_EXPORT = REPO_ROOT / "analyses" / "germline" / "biased_clonotypes.csv"

_CLONO_COLS = ("clonotype_id", "clonotype", "raw_clonotype_id")
_V_COLS = ("tcr_beta_v", "v_gene", "trbv", "TRBV")


@dataclass
class BiasResult:
    mask: "np.ndarray"   # noqa: F821  booléen aligné sur adata.obs
    bias_source: str      # 'b2_export' ou 'fallback_majority_v'
    detail: dict          # gènes V / clonotypes retenus, comptes


def _first_col(df, names):
    for n in names:
        if n in df.columns:
            return n
    return None


def biased_mask(adata, dataset_id: str, export_path: Path = B2_EXPORT,
                top_v: int = 1) -> BiasResult:
    """Masque des cellules biaisées pour un dataset. Voir docstring du module."""
    import numpy as np
    import pandas as pd

    beta_v = adata.obs.get("tcr_beta_v")
    beta_v = beta_v.astype(str) if beta_v is not None else pd.Series([""] * adata.n_obs)
    clono = adata.obs.get("clonotype_id")
    clono = clono.astype(str) if clono is not None else pd.Series([""] * adata.n_obs)

    if export_path.exists():
        exp = pd.read_csv(export_path)
        if "dataset" in exp.columns:
            exp = exp[exp["dataset"].astype(str) == dataset_id]
        ccol = _first_col(exp, _CLONO_COLS)
        vcol = _first_col(exp, _V_COLS)
        biased_clonos = set(exp[ccol].astype(str)) if ccol else set()
        biased_vs = set(exp[vcol].astype(str)) if vcol else set()
        mask = (clono.isin(biased_clonos) | beta_v.isin(biased_vs)).to_numpy()
        return BiasResult(
            mask=mask, bias_source="b2_export",
            detail={"n_biased_clonotypes": len(biased_clonos),
                    "n_biased_v": len(biased_vs),
                    "n_cells_biased": int(mask.sum())},
        )

    # fallback: V TRBV majoritaire(s)
    counts = beta_v[beta_v.str.len() > 0].value_counts()
    top = list(counts.head(top_v).index)
    mask = beta_v.isin(top).to_numpy()
    return BiasResult(
        mask=mask, bias_source="fallback_majority_v",
        detail={"majority_v": top, "n_cells_biased": int(mask.sum())},
    )
