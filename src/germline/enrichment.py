"""Tests d'enrichissement de l'usage V/J, avec correction des tests multiples.

Question type: tel gène TRBV est-il sur-représenté chez les cellules allergiques
vs non allergiques (ou specific vs bystander), au sein d'un dataset ? On teste
chaque gène par un Fisher exact sur une table 2x2 (gène vs reste) x (groupe A vs B),
puis on corrige par Benjamini-Hochberg (FDR) sur l'ensemble des gènes testés
dans un meme dataset/segment.

On teste toujours dataset par dataset. On ne pool jamais les espèces dans un meme
test, l'orthologie V étant trop fragile (voir ortholog_map.py). La comparaison
cross-espèces se fait qualitativement sur les orthogroupes, pas par un test poolé.
"""
from __future__ import annotations


def benjamini_hochberg(pvalues):
    """Corrige une liste de p-values par Benjamini-Hochberg. Renvoie les q-values.

    Implémentation directe, sans dépendance externe lourde. Préserve l'ordre
    d'entrée. Les NaN ne sont pas attendus ici (tests toujours définis).
    """
    import numpy as np

    p = np.asarray(pvalues, dtype=float)
    n = p.size
    if n == 0:
        return np.array([], dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / (np.arange(n) + 1)
    # imposer la monotonicité en remontant depuis la plus grande
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    out = np.empty(n, dtype=float)
    out[order] = q
    return out


def _two_group_split(df, group_col, group_a, group_b):
    """Sépare df en deux masques sur group_col. Renvoie (mask_a, mask_b)."""
    a = df[group_col].astype(str) == str(group_a)
    b = df[group_col].astype(str) == str(group_b)
    return a, b


def enrichment_test(df, segment_col, group_col, group_a, group_b, min_count=3):
    """Enrichissement gène par gène entre deux groupes, au sein d'un df (1 dataset).

    df: cellules d'un seul dataset (filtrer en amont).
    segment_col: colonne de gène normalisée (ex 'tcr_beta_v_norm').
    group_col: ex 'condition'. group_a vs group_b: ex 'allergic' vs 'nonallergic'.
    min_count: on ne teste pas un gène vu moins de min_count fois au total (bruit).

    Renvoie un DataFrame: gene, n_a, n_b, freq_a, freq_b, odds_ratio, pvalue, qvalue,
    log2_fold (freq_a/freq_b). Trié par qvalue.
    """
    import numpy as np
    import pandas as pd
    from scipy.stats import fisher_exact

    mask_a, mask_b = _two_group_split(df, group_col, group_a, group_b)
    sub = df[(mask_a | mask_b) & (df[segment_col].astype(str) != "")].copy()
    if sub.empty:
        return pd.DataFrame(
            columns=["gene", "n_a", "n_b", "freq_a", "freq_b", "odds_ratio", "log2_fold", "pvalue", "qvalue"]
        )

    in_a = sub[group_col].astype(str) == str(group_a)
    total_a = int(in_a.sum())
    total_b = int((~in_a).sum())
    if total_a == 0 or total_b == 0:
        return pd.DataFrame(
            columns=["gene", "n_a", "n_b", "freq_a", "freq_b", "odds_ratio", "log2_fold", "pvalue", "qvalue"]
        )

    genes = sub[segment_col].value_counts()
    genes = genes[genes >= min_count].index.tolist()

    rows = []
    for g in genes:
        is_g = sub[segment_col] == g
        a_g = int((is_g & in_a).sum())
        b_g = int((is_g & ~in_a).sum())
        a_not = total_a - a_g
        b_not = total_b - b_g
        # table [[gène&A, gène&B],[reste&A, reste&B]]
        odds, p = fisher_exact([[a_g, b_g], [a_not, b_not]])
        freq_a = a_g / total_a
        freq_b = b_g / total_b
        # log2 fold avec pseudo-compte pour éviter les infinis
        l2f = float(np.log2((freq_a + 1e-9) / (freq_b + 1e-9)))
        rows.append(
            {
                "gene": g,
                "n_a": a_g,
                "n_b": b_g,
                "freq_a": freq_a,
                "freq_b": freq_b,
                "odds_ratio": float(odds),
                "log2_fold": l2f,
                "pvalue": float(p),
            }
        )

    res = pd.DataFrame(rows)
    if res.empty:
        res["qvalue"] = []
        return res
    res["qvalue"] = benjamini_hochberg(res["pvalue"].to_numpy())
    return res.sort_values(["qvalue", "pvalue"]).reset_index(drop=True)


def enrichment_per_dataset(df, segment_col, group_col, group_a, group_b, min_count=3):
    """Lance enrichment_test pour chaque dataset séparément, concatène les résultats.

    Ajoute une colonne dataset_id. La correction BH est faite dataset par dataset
    (famille de tests = les gènes d'un meme dataset/segment), ce qui est le bon
    niveau: on ne mélange pas des datasets de plateformes différentes dans une
    meme correction.
    """
    import pandas as pd

    out = []
    for ds_id, g in df.groupby("dataset_id", observed=True):
        res = enrichment_test(g, segment_col, group_col, group_a, group_b, min_count=min_count)
        if not res.empty:
            res.insert(0, "dataset_id", ds_id)
            out.append(res)
    if not out:
        return pd.DataFrame()
    return pd.concat(out, ignore_index=True)
