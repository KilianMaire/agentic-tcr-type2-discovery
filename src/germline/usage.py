"""Usage des segments TRAV / TRBV / TRAJ (et TRBJ) par dataset et par condition.

On compte la fréquence de chaque gène V/J au niveau cellule. Les comptes bruts
servent ensuite aux tests d'enrichissement (voir enrichment.py). On expose aussi
une vue "orthogroupe" pour les comparaisons cross-espèces, restreinte aux gènes
réellement appariables (clé d'orthogroupe non nulle).
"""
from __future__ import annotations

# Gène -> colonne normalisée correspondante dans le DataFrame tidy.
SEGMENT_COLS = {
    "TRAV": "tcr_alpha_v_norm",
    "TRAJ": "tcr_alpha_j_norm",
    "TRBV": "tcr_beta_v_norm",
    "TRBJ": "tcr_beta_j_norm",
}


def usage_counts(df, segment: str, group_cols: list[str]):
    """Table de comptes par gène x groupe pour un segment ('TRAV', 'TRBV'...).

    Renvoie un DataFrame long: group_cols + ['gene', 'n', 'freq'] ou freq est la
    fraction au sein du groupe. Ignore les valeurs de gène vides.
    """
    import pandas as pd

    col = SEGMENT_COLS[segment]
    sub = df[df[col].astype(str) != ""].copy()
    if sub.empty:
        return pd.DataFrame(columns=group_cols + ["gene", "n", "freq"])

    grouped = (
        sub.groupby(group_cols + [col], observed=True)
        .size()
        .reset_index(name="n")
        .rename(columns={col: "gene"})
    )
    totals = grouped.groupby(group_cols, observed=True)["n"].transform("sum")
    grouped["freq"] = grouped["n"] / totals
    return grouped.sort_values(group_cols + ["n"], ascending=[True] * len(group_cols) + [False])


def usage_by_dataset(df, segment: str):
    """Usage par dataset (toutes cellules appariées confondues)."""
    return usage_counts(df, segment, ["dataset_id", "species"])


def usage_by_condition(df, segment: str):
    """Usage par dataset x condition (allergique vs non, infecté vs naif...)."""
    return usage_counts(df, segment, ["dataset_id", "species", "condition"])


def usage_by_specificity(df, segment: str):
    """Usage par dataset x spécificité (specific vs bystander)."""
    return usage_counts(df, segment, ["dataset_id", "species", "specificity"])


def usage_orthogroup(df, chain: str = "beta", segment_kind: str = "V"):
    """Usage cross-espèces sur clés d'orthogroupe, gènes appariables seulement.

    chain in {'alpha','beta'}, segment_kind in {'V','J'}. Renvoie un DataFrame
    long: ['dataset_id','species','og','n','freq'] restreint aux cellules dont
    le gène a un orthologue mappé (clé non nulle).
    """
    import pandas as pd

    base = f"tcr_{chain}_{segment_kind.lower()}_norm"
    og_col = base + "_og"
    if og_col not in df.columns:
        return pd.DataFrame(columns=["dataset_id", "species", "og", "n", "freq"])

    sub = df[df[og_col].notna()].copy()
    if sub.empty:
        return pd.DataFrame(columns=["dataset_id", "species", "og", "n", "freq"])

    grouped = (
        sub.groupby(["dataset_id", "species", og_col], observed=True)
        .size()
        .reset_index(name="n")
        .rename(columns={og_col: "og"})
    )
    totals = grouped.groupby(["dataset_id", "species"], observed=True)["n"].transform("sum")
    grouped["freq"] = grouped["n"] / totals
    return grouped.sort_values(["dataset_id", "n"], ascending=[True, False])
