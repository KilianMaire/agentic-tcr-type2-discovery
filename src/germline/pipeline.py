"""Pipeline de convergence germline cross-dataset (chantier B2).

Relançable sur fixtures (`source='fixture'`) puis sur les vraies données B1
(`source='processed'`) sans changer le code. Produit dans analyses/germline/:
  * tables/  : usage V/J, enrichissements, table de convergence, positionnement segments
  * figures/ : barplots d'usage, clusters de convergence, focus segments d'intérêt
  * run_summary.json : métadonnées du run (source, datasets, méthodes, compteurs)

Usage:
    python -m src.germline.pipeline --source fixture
    python -m src.germline.pipeline --source processed

Les figures (analyses/**/figures/) sont gitignored. Les tables issues de fixtures
sont synthétiques et ne doivent pas etre commitées comme si elles étaient réelles.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from src.germline import (
    data, usage, enrichment, convergence, lab_segments,
    state, cdr3_features, signature, replication,
)

ANALYSES_DIR = Path(__file__).resolve().parents[2] / "analyses" / "germline"
TABLES_DIR = ANALYSES_DIR / "tables"
FIGURES_DIR = ANALYSES_DIR / "figures"

SEGMENTS = ("TRAV", "TRBV", "TRAJ")


def _ensure_dirs():
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)


def _save_table(df, name):
    path = TABLES_DIR / name
    df.to_csv(path, index=False)
    return path


# ----------------------------------------------------------------------------
# Figures (matplotlib, sans style imposé)
# ----------------------------------------------------------------------------
def _fig_usage(df, segment, lab_imgt):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    u = usage.usage_by_dataset(df, segment)
    if u.empty:
        return None
    datasets = sorted(u["dataset_id"].unique())
    fig, axes = plt.subplots(1, len(datasets), figsize=(4.5 * len(datasets), 4), squeeze=False)
    for ax, ds in zip(axes[0], datasets):
        g = u[u["dataset_id"] == ds].sort_values("freq", ascending=True)
        colors = ["#c0392b" if gene in lab_imgt else "#34607d" for gene in g["gene"]]
        ax.barh(g["gene"], g["freq"], color=colors)
        ax.set_title(f"{ds}\n{segment} usage")
        ax.set_xlabel("fréquence")
    fig.suptitle(f"Usage {segment} par dataset (rouge = segment d'intérêt)")
    fig.tight_layout()
    out = FIGURES_DIR / f"usage_{segment}.png"
    fig.savefig(out, dpi=120)
    plt.close(fig)
    return out


def _fig_convergence(conv):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if conv.summary is None or conv.summary.empty:
        return None
    s = conv.summary
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.scatter(s["n_donors"], s["size"], c=s["n_datasets"], cmap="viridis", s=30)
    ax.set_xlabel("nb donneurs dans le cluster")
    ax.set_ylabel("taille du cluster (cellules)")
    ax.set_title(f"Clusters de convergence CDR3 ({conv.method})")
    cbar = fig.colorbar(ax.collections[0], ax=ax)
    cbar.set_label("nb datasets")
    fig.tight_layout()
    out = FIGURES_DIR / "convergence_clusters.png"
    fig.savefig(out, dpi=120)
    plt.close(fig)
    return out


def _fig_d1_controls(d1_summary):
    """AUROC Th2 vs reste, brut vs sous contrôles, par dataset."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    raw = d1_summary.get("auroc_raw", {})
    if not raw:
        return None
    datasets = sorted(raw)
    collapsed = d1_summary.get("auroc_clone_collapsed", {})
    bystander = d1_summary.get("auroc_bystander", {})
    x = np.arange(len(datasets))
    w = 0.25
    fig, ax = plt.subplots(figsize=(1.6 * len(datasets) + 3, 4))
    ax.bar(x - w, [raw.get(d, np.nan) for d in datasets], w, label="brut")
    ax.bar(x, [collapsed.get(d, np.nan) for d in datasets], w, label="1 cellule/clone")
    ax.bar(x + w, [bystander.get(d, np.nan) for d in datasets], w, label="bystander")
    ax.axhline(0.5, color="grey", ls="--", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels(datasets, rotation=30, ha="right")
    ax.set_ylabel("AUROC Th2 vs reste")
    ax.set_ylim(0.4, 1.0)
    ax.set_title("D1, séparabilité Th2 et robustesse aux contrôles")
    ax.legend()
    fig.tight_layout()
    out = FIGURES_DIR / "d1_signature_controls.png"
    fig.savefig(out, dpi=120)
    plt.close(fig)
    return out


def _fig_d2_transfer(transfer):
    """Heatmap des AUROC de transfert train-sur-A / test-sur-B."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    if transfer is None or transfer.empty:
        return None
    datasets = sorted(set(transfer["train"]) | set(transfer["test"]))
    idx = {d: i for i, d in enumerate(datasets)}
    M = np.full((len(datasets), len(datasets)), np.nan)
    for _, r in transfer.iterrows():
        M[idx[r["train"]], idx[r["test"]]] = r["auroc"]
    fig, ax = plt.subplots(figsize=(1.1 * len(datasets) + 2, 1.1 * len(datasets) + 2))
    im = ax.imshow(M, vmin=0.3, vmax=0.9, cmap="RdBu_r")
    ax.set_xticks(range(len(datasets)))
    ax.set_yticks(range(len(datasets)))
    ax.set_xticklabels(datasets, rotation=30, ha="right")
    ax.set_yticklabels(datasets)
    ax.set_xlabel("test")
    ax.set_ylabel("train")
    ax.set_title("D2, transfert AUROC physicochimique inter-datasets")
    for i in range(len(datasets)):
        for j in range(len(datasets)):
            if not np.isnan(M[i, j]):
                ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=8)
    fig.colorbar(im, ax=ax, shrink=0.8, label="AUROC")
    fig.tight_layout()
    out = FIGURES_DIR / "d2_transfer_auroc.png"
    fig.savefig(out, dpi=120)
    plt.close(fig)
    return out


def _biased_clonotypes(df, usage_state, lab_imgt, chain="beta"):
    """Export pour B3, clonotypes portant un biais Th2 (V enrichi) ou un segment d'intérêt.

    Convention de dépendance (prompt B3): B2 expose analyses/germline/biased_clonotypes.csv.
    On flague un clonotype si son V beta est enrichi côté Th2 (q<0.1, fold>0) dans son
    dataset, ou s'il porte un segment d'intérêt. Colonnes: dataset_id, clonotype_id,
    donor_id, state, tcr_beta_v, tcr_beta_cdr3, basis.
    """
    import pandas as pd

    v_col = f"tcr_{chain}_v_norm"
    biased_v: dict[str, set] = {}
    if usage_state is not None and not usage_state.empty:
        sig = usage_state[(usage_state["qvalue"] < 0.1) & (usage_state["log2_fold"] > 0)]
        for ds_id, g in sig.groupby("dataset_id", observed=True):
            biased_v[ds_id] = set(g["gene"])

    rows = []
    for _, r in df.iterrows():
        ds_id = r["dataset_id"]
        v = r.get(v_col, "")
        basis = []
        if v in biased_v.get(ds_id, set()):
            basis.append("th2_enriched_V")
        if v in lab_imgt:
            basis.append("segment_of_interest")
        if not basis:
            continue
        rows.append({
            "dataset_id": ds_id,
            "clonotype_id": r.get("clonotype_id", ""),
            "donor_id": r.get("donor_id", ""),
            "state": r.get("state", "unassigned"),
            "tcr_beta_v": v,
            "tcr_beta_cdr3": r.get("tcr_beta_cdr3", ""),
            "basis": "+".join(basis),
        })
    cols = ["dataset_id", "clonotype_id", "donor_id", "state", "tcr_beta_v",
            "tcr_beta_cdr3", "basis"]
    if not rows:
        return pd.DataFrame(columns=cols)
    return pd.DataFrame(rows).drop_duplicates().reset_index(drop=True)[cols]


# ----------------------------------------------------------------------------
# Run
# ----------------------------------------------------------------------------
def run(source: str = "fixture", dataset_ids=None):
    _ensure_dirs()
    lab_imgt = {seg.imgt for seg in lab_segments.LAB_SEGMENTS}

    df, load_report = data.load_paired_cells(dataset_ids, source=source)
    summary = {"source": source, "load_report": load_report}

    if df.empty:
        summary["status"] = "aucune donnée appariée disponible"
        (ANALYSES_DIR / "run_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))
        return summary

    summary["n_cells"] = int(df.shape[0])
    summary["datasets"] = sorted(df["dataset_id"].unique().tolist())
    summary["species"] = sorted(df["species"].unique().tolist())

    # 1. Usage V/J par dataset, condition, spécificité
    for segment in SEGMENTS:
        _save_table(usage.usage_by_dataset(df, segment), f"usage_{segment}_by_dataset.csv")
        _save_table(usage.usage_by_condition(df, segment), f"usage_{segment}_by_condition.csv")
        _save_table(usage.usage_by_specificity(df, segment), f"usage_{segment}_by_specificity.csv")
        _fig_usage(df, segment, lab_imgt)
    _save_table(usage.usage_orthogroup(df, "beta", "V"), "usage_orthogroup_beta_V.csv")

    # 2. Enrichissement: allergic vs non, et specific vs bystander, par dataset
    enr_cond = enrichment.enrichment_per_dataset(
        df, "tcr_beta_v_norm", "condition", "allergic", "nonallergic", min_count=3
    )
    enr_spec = enrichment.enrichment_per_dataset(
        df, "tcr_beta_v_norm", "specificity", "specific", "bystander", min_count=3
    )
    _save_table(enr_cond, "enrichment_TRBV_allergic_vs_non.csv")
    _save_table(enr_spec, "enrichment_TRBV_specific_vs_bystander.csv")
    summary["enrichment_sig_qlt0.1"] = {
        "allergic_vs_non": int((enr_cond.get("qvalue", []) < 0.1).sum()) if not enr_cond.empty else 0,
        "specific_vs_bystander": int((enr_spec.get("qvalue", []) < 0.1).sum()) if not enr_spec.empty else 0,
    }

    # 3. Convergence CDR3 + motifs
    conv = convergence.cluster_cdr3(df, chain="beta", threshold=0.18)
    _save_table(conv.summary, "convergence_clusters_beta.csv")
    motifs = convergence.shared_kmer_motifs(df, chain="beta", k=4, min_donors=2)
    _save_table(motifs, "shared_motifs_beta.csv")
    _fig_convergence(conv)
    summary["convergence"] = conv.meta
    summary["n_shared_motifs"] = int(motifs.shape[0])
    summary["n_cross_dataset_motifs"] = int((motifs["n_datasets"] > 1).sum()) if not motifs.empty else 0

    # 4. Positionnement des segments d'intérêt
    pos_usage = lab_segments.position_in_usage(df, usage.usage_by_dataset)
    pos_conv = lab_segments.position_in_convergence(conv)
    ortho = lab_segments.lab_segment_orthology()
    _save_table(pos_usage, "lab_segments_usage_position.csv")
    if not pos_conv.empty:
        _save_table(pos_conv, "lab_segments_convergence_position.csv")
    import pandas as pd
    _save_table(pd.DataFrame(ortho), "lab_segments_orthology.csv")
    _save_table(pd.DataFrame(om_no_one_to_one()), "ortholog_no_one_to_one.csv")

    summary["lab_segments_orthology"] = {r["imgt"]: r["ortholog_status"] for r in ortho}

    # ------------------------------------------------------------------
    # 5. D1, signature TCR d'état Th2 vs Th1/Treg (intra-dataset) + contrôles
    # ------------------------------------------------------------------
    df, state_sources = state.add_state_column(df, source=source)
    df, _feat_cols = cdr3_features.add_cdr3_features(df, chain="beta")
    df["state_bin"] = state.to_binary_th2(df)
    summary["state_sources"] = state_sources
    summary["state_composition"] = df["state"].value_counts().to_dict()

    n_perm = 200 if source == "processed" else 50  # plus court sur fixtures
    d1_tables, d1_summary = signature.run_d1(df, chain="beta", n_perm=n_perm)
    for name, tbl in d1_tables.items():
        _save_table(tbl, f"{name}.csv")
    _fig_d1_controls(d1_summary)
    summary["D1"] = d1_summary

    # ------------------------------------------------------------------
    # 6. D2, réplication de la signature entre datasets type 2
    # ------------------------------------------------------------------
    d2_tables, d2_summary = replication.run_d2(df, d1_tables, chain="beta", n_perm=n_perm)
    for name, tbl in d2_tables.items():
        _save_table(tbl, f"{name}.csv")
    _fig_d2_transfer(d2_tables["d2_cross_dataset_transfer"])
    summary["D2"] = d2_summary

    # ------------------------------------------------------------------
    # 7. Export pour B3, clonotypes biaisés (dépendance inter-chantier)
    # ------------------------------------------------------------------
    biased = _biased_clonotypes(df, d1_tables.get("d1_usage_state"), lab_imgt, chain="beta")
    _save_table(biased, "biased_clonotypes.csv")
    summary["n_biased_clonotypes"] = int(biased.shape[0])

    (ANALYSES_DIR / "run_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False)
    )
    return summary


def om_no_one_to_one():
    from src.germline import ortholog_map as om
    return om.no_one_to_one_table()


def main():
    ap = argparse.ArgumentParser(description="Pipeline convergence germline B2")
    ap.add_argument("--source", default="fixture", choices=["fixture", "processed"])
    ap.add_argument("--datasets", nargs="*", default=None)
    args = ap.parse_args()
    summary = run(source=args.source, dataset_ids=args.datasets)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
