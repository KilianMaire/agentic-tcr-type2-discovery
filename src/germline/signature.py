"""D1, signature TCR associée à l'état effecteur Th2, séparable de Th1/Treg.

Question (PLAN.md, D1): à l'intérieur d'un même dataset, existe-t-il une signature
TCR (usage V/J, motifs CDR3, propriétés physicochimiques du CDR3) associée à l'état
Th2, séparable de Th1/Treg ? Le CDR3 et ses propriétés priment sur l'identité du
gène V, l'orthologie étant fragile.

On teste toujours dataset par dataset (jamais de pool inter-dataset, batch). Le
contraste est binaire, Th2 vs reste (Th1+Treg), label produit par `state.py`.

Trois familles de preuve, plus les contrôles de confusion obligatoires.
  1. Physicochimie du CDR3, Mann-Whitney par feature (Th2 vs reste), effet = AUC,
     correction BH sur les features d'un même dataset/chaîne.
  2. Usage V/J, enrichissement Fisher par gène (réutilise enrichment.py) sur le
     contraste d'état.
  3. Motifs CDR3, k-mers enrichis côté Th2 (Fisher + BH).
  4. Force intégrative, classifieur logistique Th2 vs reste sur les features
     physicochimiques, AUROC en validation croisée groupée par donneur, p par
     permutation des labels. C'est la mesure résumant "séparable ou non".

Contrôles (une signature qui disparaît après contrôle n'est pas retenue):
  * Expansion clonale, on réduit à une cellule par clonotype et on relance. Une
    signature portée seulement par quelques clones expandus ne survit pas.
  * Déséquilibre antigénique, on restreint aux cellules bystander (hors réponse
    antigène-spécifique) et on relance.
  * Restriction HLA, sur les datasets humains typés, on calcule la composition
    d'état par allèle HLA-DR, pour repérer si la séparation Th2 n'est portée que par
    un seul allèle. C'est un contrôle descriptif (composition seulement), le pont
    HLA-restreint complet relève du chantier B4. La souris n'a pas de HLA, non
    applicable.
"""
from __future__ import annotations

from src.germline import enrichment, cdr3_features as cf


# ----------------------------------------------------------------------------
# 1. Physicochimie du CDR3
# ----------------------------------------------------------------------------
def physchem_association(df, feature_cols, state_col="state_bin",
                         pos="th2", neg="rest"):
    """Mann-Whitney Th2 vs reste pour chaque feature, par dataset.

    Renvoie un DataFrame: dataset_id, feature, n_pos, n_neg, median_pos, median_neg,
    auc (P(feature plus grand chez Th2)), effect (2*auc-1, dans [-1,1]), pvalue,
    qvalue (BH par dataset). auc>0.5 = feature plus élevée chez Th2.
    """
    import numpy as np
    import pandas as pd
    from scipy.stats import mannwhitneyu

    rows = []
    for ds_id, g in df.groupby("dataset_id", observed=True):
        pos_mask = g[state_col].astype("string") == pos
        neg_mask = g[state_col].astype("string") == neg
        feats_p, feats_q = [], []
        recs = []
        for feat in feature_cols:
            a = g.loc[pos_mask, feat].to_numpy(dtype=float)
            b = g.loc[neg_mask, feat].to_numpy(dtype=float)
            a = a[~np.isnan(a)]
            b = b[~np.isnan(b)]
            if len(a) < 3 or len(b) < 3:
                continue
            try:
                u, p = mannwhitneyu(a, b, alternative="two-sided")
            except ValueError:
                continue
            auc = u / (len(a) * len(b))
            recs.append({
                "dataset_id": ds_id, "feature": feat,
                "n_pos": len(a), "n_neg": len(b),
                "median_pos": float(np.median(a)), "median_neg": float(np.median(b)),
                "auc": float(auc), "effect": float(2 * auc - 1), "pvalue": float(p),
            })
            feats_p.append(p)
        if recs:
            q = enrichment.benjamini_hochberg([r["pvalue"] for r in recs])
            for r, qq in zip(recs, q):
                r["qvalue"] = float(qq)
            rows.extend(recs)
    if not rows:
        return pd.DataFrame(columns=["dataset_id", "feature", "n_pos", "n_neg",
                                     "median_pos", "median_neg", "auc", "effect",
                                     "pvalue", "qvalue"])
    return pd.DataFrame(rows).sort_values(["dataset_id", "qvalue"]).reset_index(drop=True)


# ----------------------------------------------------------------------------
# 2. Usage V/J par état
# ----------------------------------------------------------------------------
def usage_state_enrichment(df, segment_col="tcr_beta_v_norm",
                           state_col="state_bin", min_count=3):
    """Enrichissement d'usage V/J chez Th2 vs reste, par dataset (Fisher + BH)."""
    return enrichment.enrichment_per_dataset(
        df, segment_col, state_col, "th2", "rest", min_count=min_count
    )


# ----------------------------------------------------------------------------
# 3. Motifs CDR3 enrichis par état
# ----------------------------------------------------------------------------
def motif_state_enrichment(df, chain="beta", k=4, state_col="state_bin",
                           pos="th2", neg="rest", trim_ends=1, min_cells=4):
    """k-mers de CDR3 enrichis côté Th2 vs reste, par dataset (Fisher + BH).

    Renvoie: dataset_id, motif, n_pos, n_neg, freq_pos, freq_neg, log2_fold, pvalue,
    qvalue. Hypothèse-generating (pas de référence HLA-restreinte, voir convergence.py).
    """
    import numpy as np
    import pandas as pd
    from scipy.stats import fisher_exact

    cdr3_col = f"tcr_{chain}_cdr3"
    out = []
    for ds_id, g in df.groupby("dataset_id", observed=True):
        sub = g[(g[state_col].astype("string").isin([pos, neg])) &
                (g[cdr3_col].astype(str) != "")].copy()
        is_pos = sub[state_col].astype("string") == pos
        n_pos, n_neg = int(is_pos.sum()), int((~is_pos).sum())
        if n_pos < min_cells or n_neg < min_cells:
            continue
        # comptes de cellules portant chaque motif, par côté
        counts: dict[str, list[int]] = {}
        for seq, p in zip(sub[cdr3_col].astype(str), is_pos):
            core = seq[trim_ends: len(seq) - trim_ends] if len(seq) > 2 * trim_ends else seq
            for kmer in {core[i:i + k] for i in range(len(core) - k + 1)}:
                rec = counts.setdefault(kmer, [0, 0])
                rec[0 if p else 1] += 1
        recs = []
        for motif, (cp, cn) in counts.items():
            if cp + cn < min_cells:
                continue
            odds, pval = fisher_exact([[cp, cn], [n_pos - cp, n_neg - cn]])
            fp, fn = cp / n_pos, cn / n_neg
            recs.append({
                "dataset_id": ds_id, "motif": motif, "n_pos": cp, "n_neg": cn,
                "freq_pos": fp, "freq_neg": fn,
                "log2_fold": float(np.log2((fp + 1e-9) / (fn + 1e-9))),
                "pvalue": float(pval),
            })
        if recs:
            q = enrichment.benjamini_hochberg([r["pvalue"] for r in recs])
            for r, qq in zip(recs, q):
                r["qvalue"] = float(qq)
            out.extend(recs)
    if not out:
        return pd.DataFrame(columns=["dataset_id", "motif", "n_pos", "n_neg",
                                     "freq_pos", "freq_neg", "log2_fold",
                                     "pvalue", "qvalue"])
    return pd.DataFrame(out).sort_values(["dataset_id", "qvalue"]).reset_index(drop=True)


# ----------------------------------------------------------------------------
# 4. Classifieur Th2 vs reste sur features physicochimiques
# ----------------------------------------------------------------------------
def _cv_auroc(X, y, groups, n_splits=4, seed=0):
    """AUROC en validation croisée groupée (par donneur). Renvoie (auroc, n_splits_eff).

    Logistic regression standardisée. GroupKFold pour qu'aucun donneur ne soit à la
    fois en train et en test (évite la fuite par clones du même individu). Si trop
    peu de groupes ou une seule classe, renvoie NaN.
    """
    import numpy as np
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.model_selection import GroupKFold
    from sklearn.metrics import roc_auc_score

    y = np.asarray(y)
    groups = np.asarray(groups)
    if len(np.unique(y)) < 2:
        return float("nan"), 0
    n_groups = len(np.unique(groups))
    splits = min(n_splits, n_groups)
    if splits < 2:
        return float("nan"), 0

    gkf = GroupKFold(n_splits=splits)
    scores = np.full(X.shape[0], np.nan)
    for tr, te in gkf.split(X, y, groups):
        if len(np.unique(y[tr])) < 2:
            continue
        clf = make_pipeline(
            StandardScaler(),
            LogisticRegression(max_iter=1000, class_weight="balanced"),
        )
        clf.fit(X[tr], y[tr])
        scores[te] = clf.predict_proba(X[te])[:, 1]
    valid = ~np.isnan(scores)
    if valid.sum() == 0 or len(np.unique(y[valid])) < 2:
        return float("nan"), splits
    return float(roc_auc_score(y[valid], scores[valid])), splits


def classifier_auroc(df, feature_cols, state_col="state_bin", pos="th2",
                     group_col="donor_id", n_perm=200, seed=0):
    """AUROC Th2 vs reste par dataset, p par permutation des labels.

    Renvoie: dataset_id, n_pos, n_neg, n_donors, auroc, auroc_perm_mean, pvalue,
    n_splits. La permutation rebat les labels en gardant la structure de groupe,
    p = (#perm >= observé + 1) / (n_perm + 1).
    """
    import numpy as np
    import pandas as pd

    rng = np.random.default_rng(seed)
    rows = []
    for ds_id, g in df.groupby("dataset_id", observed=True):
        sub = g[g[state_col].astype("string").isin([pos, "rest"])].copy()
        sub = sub.dropna(subset=list(feature_cols))
        if sub.empty:
            continue
        y = (sub[state_col].astype("string") == pos).to_numpy().astype(int)
        X = sub[list(feature_cols)].to_numpy(dtype=float)
        groups = sub[group_col].astype(str).to_numpy()
        n_pos, n_neg = int(y.sum()), int((1 - y).sum())
        if n_pos < 5 or n_neg < 5:
            continue
        obs, splits = _cv_auroc(X, y, groups, seed=seed)
        if np.isnan(obs):
            continue
        perms = []
        for _ in range(n_perm):
            yp = rng.permutation(y)
            a, _ = _cv_auroc(X, yp, groups, seed=seed)
            if not np.isnan(a):
                perms.append(a)
        perms = np.asarray(perms) if perms else np.array([0.5])
        pval = (np.sum(perms >= obs) + 1) / (len(perms) + 1)
        rows.append({
            "dataset_id": ds_id, "n_pos": n_pos, "n_neg": n_neg,
            "n_donors": int(len(np.unique(groups))),
            "auroc": obs, "auroc_perm_mean": float(perms.mean()),
            "pvalue": float(pval), "n_splits": splits,
        })
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# Contrôles de confusion
# ----------------------------------------------------------------------------
def collapse_clones(df):
    """Réduit à une cellule par (dataset_id, clonotype_id) pour neutraliser l'expansion.

    Les cellules sans clonotype_id gardent chacune leur identité (clé de repli sur
    cell_id). Renvoie un df de mêmes colonnes.
    """
    import pandas as pd

    d = df.copy()
    key = d["clonotype_id"].astype(str)
    fallback = key.isin({"", "nan", "none", "NA"})
    d["_clone_key"] = d["dataset_id"].astype(str) + "|" + key
    d.loc[fallback, "_clone_key"] = (
        d.loc[fallback, "dataset_id"].astype(str) + "|cell|" + d.loc[fallback, "cell_id"].astype(str)
    )
    out = d.drop_duplicates(subset="_clone_key", keep="first").drop(columns="_clone_key")
    return out.reset_index(drop=True)


def hla_composition(df, state_col="state_bin", pos="th2"):
    """Composition d'état par allèle HLA-DR (datasets humains typés seulement).

    Renvoie: dataset_id, hla_dr, n_pos, n_neg, frac_pos. Sert à vérifier que la
    séparation Th2 n'est pas portée par un seul allèle (déséquilibre HLA).
    """
    import pandas as pd

    sub = df[(df["species"].astype(str) == "human") &
             (df["hla_dr"].astype(str) != "") &
             (df[state_col].astype("string").isin([pos, "rest"]))].copy()
    if sub.empty:
        return pd.DataFrame(columns=["dataset_id", "hla_dr", "n_pos", "n_neg", "frac_pos"])
    rows = []
    for (ds_id, hla), g in sub.groupby(["dataset_id", "hla_dr"], observed=True):
        is_pos = g[state_col].astype("string") == pos
        n_pos, n_neg = int(is_pos.sum()), int((~is_pos).sum())
        rows.append({"dataset_id": ds_id, "hla_dr": hla, "n_pos": n_pos,
                     "n_neg": n_neg, "frac_pos": n_pos / max(n_pos + n_neg, 1)})
    return pd.DataFrame(rows).sort_values(["dataset_id", "hla_dr"]).reset_index(drop=True)


# ----------------------------------------------------------------------------
# Driver D1
# ----------------------------------------------------------------------------
def run_d1(df, chain="beta", n_perm=200):
    """Exécute D1 complet (preuves + contrôles) et renvoie un dict de tables + résumé.

    `df` doit déjà porter `state_bin` (voir state.to_binary_th2) et les features CDR3
    (voir cdr3_features.add_cdr3_features). On calcule la signature brute puis sous
    chaque contrôle, pour pouvoir juger de la robustesse.
    """
    import numpy as np

    feature_cols = [f"cdr3_{chain}_{name}" for name in cf.FEATURE_NAMES]
    v_col = f"tcr_{chain}_v_norm"

    tables = {}
    tables["d1_physchem"] = physchem_association(df, feature_cols)
    tables["d1_usage_state"] = usage_state_enrichment(df, segment_col=v_col)
    tables["d1_motif_state"] = motif_state_enrichment(df, chain=chain)
    tables["d1_classifier"] = classifier_auroc(df, feature_cols, n_perm=n_perm)
    tables["d1_hla_composition"] = hla_composition(df)

    # contrôles, classifieur recalculé sous chaque condition
    collapsed = collapse_clones(df)
    tables["d1_classifier_clone_collapsed"] = classifier_auroc(collapsed, feature_cols, n_perm=n_perm)
    bystander = df[df["specificity"].astype(str) == "bystander"]
    tables["d1_classifier_bystander"] = classifier_auroc(bystander, feature_cols, n_perm=n_perm)

    def _auroc_map(tbl):
        if tbl.empty:
            return {}
        return {r["dataset_id"]: round(float(r["auroc"]), 3) for _, r in tbl.iterrows()}

    summary = {
        "chain": chain,
        "n_cells_with_state": int(df["state_bin"].astype("string").isin(["th2", "rest"]).sum()),
        "auroc_raw": _auroc_map(tables["d1_classifier"]),
        "auroc_clone_collapsed": _auroc_map(tables["d1_classifier_clone_collapsed"]),
        "auroc_bystander": _auroc_map(tables["d1_classifier_bystander"]),
        "physchem_sig_qlt0.1": int((tables["d1_physchem"].get("qvalue", []) < 0.1).sum())
        if not tables["d1_physchem"].empty else 0,
        "usage_state_sig_qlt0.1": int((tables["d1_usage_state"].get("qvalue", []) < 0.1).sum())
        if not tables["d1_usage_state"].empty else 0,
        "motif_state_sig_qlt0.1": int((tables["d1_motif_state"].get("qvalue", []) < 0.1).sum())
        if not tables["d1_motif_state"].empty else 0,
    }
    return tables, summary
