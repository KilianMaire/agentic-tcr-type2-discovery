"""Sensibilité du verdict D1/D2 à la définition du label d'état Th2.

Demande de coordination, avant de figer le no-go Rahimi x helminthe, comparer deux
définitions de l'état Th2 côte à côte:
  * `markers`, scoring de modules de marqueurs (state.py, défaut),
  * `native`, annotation publiée des auteurs comme gold-standard quand elle existe
    (Rahimi, cluster CD4T IL13/IL17RB), marqueurs ailleurs (helminthe, pas
    d'annotation native exploitable).

Pour chaque définition, on rapporte les mêmes métriques que le run principal:
AUROC D1 par dataset (brut + collapse clonal), `transfer_null_pvalue`,
`n_surviving_controls`, et le nombre de motifs Th2 partagés. On affiche explicitement
que les contrôles bystander et HLA ne sont exercés sur aucun dataset (les deux sont
specificity=unknown et hla_dr vide).

Usage:
    python -m src.germline.sensitivity_state --source processed \
        --datasets asthma_airway_rahimi helminth_mouse
"""
from __future__ import annotations

import argparse
import json

from src.germline import data, cdr3_features, signature, replication, state


def _run_one(df, n_perm):
    """D1 + D2 pour un df déjà porteur de state_bin. Renvoie un dict de métriques."""
    d1_tables, d1_summary = signature.run_d1(df, chain="beta", n_perm=n_perm)
    _, d2_summary = replication.run_d2(df, d1_tables, chain="beta", n_perm=n_perm)

    def _pval(tbl):
        if tbl is None or tbl.empty:
            return {}
        return {r["dataset_id"]: round(float(r["pvalue"]), 4) for _, r in tbl.iterrows()}

    return {
        "n_th2": int((df["state_bin"].astype("string") == "th2").sum()),
        "n_rest": int((df["state_bin"].astype("string") == "rest").sum()),
        "auroc_raw": d1_summary["auroc_raw"],
        "auroc_raw_pvalue": _pval(d1_tables.get("d1_classifier")),
        "auroc_clone_collapsed": d1_summary["auroc_clone_collapsed"],
        "auroc_clone_collapsed_pvalue": _pval(d1_tables.get("d1_classifier_clone_collapsed")),
        "physchem_sig_qlt0.1": d1_summary["physchem_sig_qlt0.1"],
        "usage_state_sig_qlt0.1": d1_summary["usage_state_sig_qlt0.1"],
        "motif_state_sig_qlt0.1": d1_summary["motif_state_sig_qlt0.1"],
        "transfer_auroc_obs": d2_summary["transfer_auroc_obs"],
        "transfer_null_pvalue": d2_summary["transfer_null_pvalue"],
        "n_surviving_controls": d2_summary["n_surviving_controls"],
        "n_motifs_shared_ge2_datasets": d2_summary["n_motifs_shared_ge2_datasets"],
        "mean_sign_agreement_reported_only": d2_summary["mean_sign_agreement_reported_only"],
        "replicates": d2_summary["replicates"],
    }


def run(source="processed", dataset_ids=None, n_perm=200):
    if dataset_ids is None:
        dataset_ids = ["asthma_airway_rahimi", "helminth_mouse"]
    df0, report = data.load_paired_cells(dataset_ids, source=source)
    df0, _ = cdr3_features.add_cdr3_features(df0, chain="beta")

    # exercice des contrôles antigène/HLA, factuel
    bystander_testable = {}
    hla_testable = {}
    for ds_id, g in df0.groupby("dataset_id", observed=True):
        bystander_testable[ds_id] = bool((g["specificity"].astype(str) == "bystander").any())
        hla_testable[ds_id] = bool((g["hla_dr"].astype(str) != "").any())

    results = {}
    for label, prefer_native in (("markers", False), ("native", True)):
        df, sources = state.add_state_column(df0, source=source, prefer_native=prefer_native)
        df["state_bin"] = state.to_binary_th2(df)
        results[label] = {"state_sources": sources, **_run_one(df, n_perm)}

    out = {
        "load_report": report,
        "bystander_testable_per_dataset": bystander_testable,
        "hla_testable_per_dataset": hla_testable,
        "definitions": results,
    }
    return out


def _print_side_by_side(out):
    defs = out["definitions"]
    datasets = sorted(set(d for v in defs.values() for d in v["auroc_raw"]))
    print("\n================ Sensibilité du label d'état (D1/D2) ================")
    print(f"bystander exercé: {out['bystander_testable_per_dataset']}")
    print(f"HLA exercé:       {out['hla_testable_per_dataset']}")
    print("(les deux faux partout => contrôles bystander et HLA NON exercés)\n")
    for label, r in defs.items():
        print(f"--- définition: {label}  (sources={r['state_sources']}) ---")
        print(f"  n_th2={r['n_th2']}  n_rest={r['n_rest']}")
        for ds in datasets:
            ar = r["auroc_raw"].get(ds)
            arp = r["auroc_raw_pvalue"].get(ds)
            ac = r["auroc_clone_collapsed"].get(ds)
            acp = r["auroc_clone_collapsed_pvalue"].get(ds)
            print(f"  {ds}: AUROC brut={ar} (p={arp})  collapse={ac} (p={acp})")
        print(f"  physchem_sig={r['physchem_sig_qlt0.1']}  usage_sig={r['usage_state_sig_qlt0.1']}  motif_sig={r['motif_state_sig_qlt0.1']}")
        print(f"  transfer_auroc={r['transfer_auroc_obs']}  transfer_null_pvalue={r['transfer_null_pvalue']}")
        print(f"  n_surviving_controls={r['n_surviving_controls']}  motifs_shared>=2={r['n_motifs_shared_ge2_datasets']}")
        print(f"  sign_agreement(rapporté)={r['mean_sign_agreement_reported_only']}")
        print(f"  >>> replicates={r['replicates']}\n")


def main():
    ap = argparse.ArgumentParser(description="Sensibilité D1/D2 au label d'état")
    ap.add_argument("--source", default="processed", choices=["fixture", "processed"])
    ap.add_argument("--datasets", nargs="*", default=None)
    ap.add_argument("--n-perm", type=int, default=200)
    args = ap.parse_args()
    out = run(source=args.source, dataset_ids=args.datasets, n_perm=args.n_perm)
    _print_side_by_side(out)
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
