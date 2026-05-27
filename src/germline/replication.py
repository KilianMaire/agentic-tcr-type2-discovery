"""D2, la signature Th2 de D1 réplique-t-elle entre datasets type 2 indépendants ?

Question (PLAN.md, D2): la signature TCR de type 2 trouvée intra-dataset (D1) se
retrouve-t-elle dans d'autres datasets type 2 indépendants (asthme humain Rahimi,
helminthe souris, sous-ensemble type 2 de la référence pan-maladie) ?

On ne pool jamais deux datasets dans un même test (batch, plateformes, définitions
de spécificité différentes). La réplication se mesure par concordance entre des
analyses faites séparément, et surtout par transfert: un classifieur entraîné sur
un dataset prédit-il l'état Th2 dans un autre, sur les seules features
physicochimiques du CDR3 (indépendantes de l'orthologie du gène V) ?

Trois mesures:
  1. Concordance de direction d'effet physicochimique (corrélation de Spearman des
     vecteurs d'effet par feature entre paires de datasets, et accord de signe).
  2. Motifs CDR3 enrichis côté Th2 partagés entre datasets (recouvrement).
  3. Transfert de classifieur, AUROC train-sur-A / test-sur-B. C'est la preuve la
     plus forte de réplication, et elle est sans orthologie.
"""
from __future__ import annotations

from src.germline import cdr3_features as cf


def type2_datasets(df):
    """Datasets de type 2 présents dans df (allergène non vide / réponse type 2).

    Un dataset est retenu si au moins une cellule porte un allergène autre que
    'none'/'' (HDM, Can f, helminthe...). Le whole-transcriptome sans TCR a déjà été
    écarté en amont (data.load_paired_cells).
    """
    out = []
    for ds_id, g in df.groupby("dataset_id", observed=True):
        allergens = set(g["allergen"].astype(str).str.lower())
        if allergens - {"none", "", "nan"}:
            out.append(ds_id)
    return sorted(out)


# ----------------------------------------------------------------------------
# 1. Concordance de direction d'effet physicochimique
# ----------------------------------------------------------------------------
def effect_concordance(physchem_df, datasets=None):
    """Concordance des effets physicochimiques (D1) entre paires de datasets.

    physchem_df: sortie de signature.physchem_association (colonnes dataset_id,
    feature, effect). Renvoie un DataFrame par paire de datasets: spearman des
    vecteurs d'effet, fraction de features de même signe, n_features comparées.
    """
    import numpy as np
    import pandas as pd
    from scipy.stats import spearmanr

    if physchem_df.empty:
        return pd.DataFrame(columns=["dataset_a", "dataset_b", "n_features",
                                     "spearman", "sign_agreement"])
    pivot = physchem_df.pivot_table(index="feature", columns="dataset_id", values="effect")
    cols = list(pivot.columns) if datasets is None else [d for d in datasets if d in pivot.columns]
    rows = []
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            a, b = pivot[cols[i]], pivot[cols[j]]
            both = (~a.isna()) & (~b.isna())
            n = int(both.sum())
            if n < 3:
                continue
            va, vb = a[both].to_numpy(), b[both].to_numpy()
            rho = spearmanr(va, vb).correlation if n >= 3 else np.nan
            sign = float(np.mean(np.sign(va) == np.sign(vb)))
            rows.append({"dataset_a": cols[i], "dataset_b": cols[j], "n_features": n,
                         "spearman": float(rho) if rho == rho else np.nan,
                         "sign_agreement": sign})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# 2. Motifs Th2 partagés entre datasets
# ----------------------------------------------------------------------------
def shared_state_motifs(motif_df, q_thresh=0.1, min_log2_fold=0.0):
    """Motifs enrichis côté Th2 (q < seuil, fold > seuil) partagés entre datasets.

    motif_df: sortie de signature.motif_state_enrichment. Renvoie un DataFrame:
    motif, n_datasets, datasets, où n_datasets >= 2 signale une réplication du motif.
    """
    import pandas as pd

    if motif_df.empty:
        return pd.DataFrame(columns=["motif", "n_datasets", "datasets"])
    enr = motif_df[(motif_df["qvalue"] < q_thresh) & (motif_df["log2_fold"] > min_log2_fold)]
    if enr.empty:
        return pd.DataFrame(columns=["motif", "n_datasets", "datasets"])
    grp = enr.groupby("motif")["dataset_id"].agg(lambda s: sorted(set(s)))
    rows = [{"motif": m, "n_datasets": len(ds), "datasets": ",".join(ds)}
            for m, ds in grp.items()]
    return (pd.DataFrame(rows).sort_values(["n_datasets", "motif"], ascending=[False, True])
            .reset_index(drop=True))


# ----------------------------------------------------------------------------
# 3. Transfert de classifieur entre datasets (sans orthologie)
# ----------------------------------------------------------------------------
def cross_dataset_transfer(df, chain="beta", state_col="state_bin", pos="th2",
                           min_per_class=5):
    """AUROC d'un classifieur entraîné sur un dataset et testé sur un autre.

    Features = physicochimie du CDR3 (indépendante de l'orthologie). Pour chaque
    paire ordonnée (A train, B test), AUROC sur les labels de B. Renvoie un
    DataFrame: train, test, n_train, n_test, auroc. Une AUROC > 0.5 reproductible
    indique que la signature physicochimique Th2 se transfère entre datasets.
    """
    import numpy as np
    import pandas as pd
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.metrics import roc_auc_score

    feature_cols = [f"cdr3_{chain}_{name}" for name in cf.FEATURE_NAMES]
    by_ds = {}
    for ds_id, g in df.groupby("dataset_id", observed=True):
        sub = g[g[state_col].astype("string").isin([pos, "rest"])].dropna(subset=feature_cols)
        if sub.empty:
            continue
        y = (sub[state_col].astype("string") == pos).to_numpy().astype(int)
        if y.sum() < min_per_class or (1 - y).sum() < min_per_class:
            continue
        by_ds[ds_id] = (sub[feature_cols].to_numpy(dtype=float), y)

    rows = []
    for a in by_ds:
        Xa, ya = by_ds[a]
        clf = make_pipeline(StandardScaler(),
                            LogisticRegression(max_iter=1000, class_weight="balanced"))
        clf.fit(Xa, ya)
        for b in by_ds:
            if a == b:
                continue
            Xb, yb = by_ds[b]
            if len(np.unique(yb)) < 2:
                continue
            proba = clf.predict_proba(Xb)[:, 1]
            rows.append({"train": a, "test": b, "n_train": len(ya), "n_test": len(yb),
                         "auroc": float(roc_auc_score(yb, proba))})
    return pd.DataFrame(rows)


def _mean_transfer_auroc_from_arrays(by_ds):
    """Moyenne des AUROC de transfert à partir d'un dict ds->(X, y) déjà filtré."""
    import numpy as np
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.metrics import roc_auc_score

    aucs = []
    for a, (Xa, ya) in by_ds.items():
        if len(np.unique(ya)) < 2:
            continue
        clf = make_pipeline(StandardScaler(),
                            LogisticRegression(max_iter=1000, class_weight="balanced"))
        clf.fit(Xa, ya)
        for b, (Xb, yb) in by_ds.items():
            if a == b or len(np.unique(yb)) < 2:
                continue
            aucs.append(roc_auc_score(yb, clf.predict_proba(Xb)[:, 1]))
    return float(np.mean(aucs)) if aucs else float("nan")


def transfer_null_pvalue(df, chain="beta", state_col="state_bin", pos="th2",
                         min_per_class=5, n_perm=200, seed=0):
    """Significativité du transfert inter-dataset contre un null de permutation.

    On permute les labels d'état à l'intérieur de chaque dataset (ce qui détruit
    l'association état<->CDR3 mais préserve la structure par dataset et la
    composition), on recalcule la moyenne des AUROC de transfert, et on compare à
    l'observé. Renvoie (mean_auroc_obs, pvalue, n_perm_effectifs). Aucun seuil codé
    en dur, le gate D2 s'appuie sur ce null.
    """
    import numpy as np

    feature_cols = [f"cdr3_{chain}_{name}" for name in cf.FEATURE_NAMES]
    by_ds = {}
    for ds_id, g in df.groupby("dataset_id", observed=True):
        sub = g[g[state_col].astype("string").isin([pos, "rest"])].dropna(subset=feature_cols)
        if sub.empty:
            continue
        y = (sub[state_col].astype("string") == pos).to_numpy().astype(int)
        if y.sum() < min_per_class or (1 - y).sum() < min_per_class:
            continue
        by_ds[ds_id] = (sub[feature_cols].to_numpy(dtype=float), y)

    if len(by_ds) < 2:
        return float("nan"), float("nan"), 0

    obs = _mean_transfer_auroc_from_arrays(by_ds)
    if np.isnan(obs):
        return obs, float("nan"), 0

    rng = np.random.default_rng(seed)
    null = []
    for _ in range(n_perm):
        permuted = {ds: (X, rng.permutation(y)) for ds, (X, y) in by_ds.items()}
        val = _mean_transfer_auroc_from_arrays(permuted)
        if not np.isnan(val):
            null.append(val)
    if not null:
        return obs, float("nan"), 0
    null = np.asarray(null)
    pval = (np.sum(null >= obs) + 1) / (len(null) + 1)
    return obs, float(pval), len(null)


# ----------------------------------------------------------------------------
# Driver D2
# ----------------------------------------------------------------------------
def controls_survival(d1_tables, datasets, alpha=0.05):
    """Datasets où la signature D1 survit aux contrôles, via les p de permutation.

    Un dataset survit si son classifieur brut ET son classifieur après collapse
    clonal sont significatifs (pvalue < alpha, p issue de la permutation propre à
    chaque test, pas de seuil d'AUROC codé en dur). Le contrôle bystander est exigé
    en plus quand il est disponible pour ce dataset. Renvoie la liste des datasets
    survivants (restreinte à `datasets`).
    """
    raw = d1_tables.get("d1_classifier")
    collapsed = d1_tables.get("d1_classifier_clone_collapsed")
    bystander = d1_tables.get("d1_classifier_bystander")

    def _sig(tbl):
        if tbl is None or tbl.empty:
            return {}
        return {r["dataset_id"]: (r["pvalue"] < alpha and r["auroc"] > 0.5)
                for _, r in tbl.iterrows()}

    raw_ok, coll_ok, by_ok = _sig(raw), _sig(collapsed), _sig(bystander)
    survivors = []
    for ds in datasets:
        if not raw_ok.get(ds, False):
            continue
        if not coll_ok.get(ds, False):  # l'expansion clonale ne doit pas porter le signal
            continue
        if ds in by_ok and not by_ok[ds]:  # si testable en bystander, doit tenir
            continue
        survivors.append(ds)
    return survivors


def run_d2(df, d1_tables, chain="beta", n_perm=200):
    """Exécute D2 et renvoie (dict de tables, résumé). Restreint aux datasets type 2.

    Le flag `replicates` colle au go/no-go de PLAN.md: la signature doit répliquer
    sur >= 2 datasets type 2 ET survivre aux contrôles. Concrètement:
      * transfert inter-dataset significatif contre un null de permutation (p<0.05),
      * et >= 2 datasets type 2 où la signature survit aux contrôles (expansion
        clonale, et bystander quand testable), via controls_survival.
    Construit ainsi, replicates=true est impossible sur du bruit (transfert non
    significatif) comme sur un artefact purement clonal (le collapse tue la survie).
    La concordance de signe est rapportée mais ne fait pas partie du gate (mesurée
    non discriminante, ~0.93 sur bruit).
    """
    t2 = type2_datasets(df)
    df2 = df[df["dataset_id"].isin(t2)].copy()

    tables = {}
    tables["d2_effect_concordance"] = effect_concordance(d1_tables["d1_physchem"], datasets=t2)
    tables["d2_shared_state_motifs"] = shared_state_motifs(d1_tables["d1_motif_state"])
    tables["d2_cross_dataset_transfer"] = cross_dataset_transfer(df2, chain=chain)

    transfer = tables["d2_cross_dataset_transfer"]
    conc = tables["d2_effect_concordance"]

    obs_transfer, transfer_p, n_null = transfer_null_pvalue(df2, chain=chain, n_perm=n_perm)
    survivors = controls_survival(d1_tables, t2)

    summary = {
        "type2_datasets": t2,
        "n_type2_datasets": len(t2),
        "mean_transfer_auroc": float(transfer["auroc"].mean()) if not transfer.empty else None,
        "transfer_auroc_obs": obs_transfer if obs_transfer == obs_transfer else None,
        "transfer_null_pvalue": transfer_p if transfer_p == transfer_p else None,
        "transfer_null_n": n_null,
        "datasets_surviving_controls": survivors,
        "n_surviving_controls": len(survivors),
        "mean_sign_agreement_reported_only": float(conc["sign_agreement"].mean()) if not conc.empty else None,
        "n_motifs_shared_ge2_datasets": int((tables["d2_shared_state_motifs"]["n_datasets"] >= 2).sum())
        if not tables["d2_shared_state_motifs"].empty else 0,
        "replicates": None,
    }
    if len(t2) >= 2 and transfer_p == transfer_p:
        summary["replicates"] = bool(
            transfer_p < 0.05 and len(survivors) >= 2
        )
    return tables, summary
