"""Pipeline B3, axe de différenciation et empreinte TCR (D3).

Usage:
    python -m src.bridge.pipeline --source fixture     # sanity (bruit)
    python -m src.bridge.pipeline --source processed   # verdict réel (données B1)

Pour chaque dataset type 2 avec TCR apparié:
  1. score les états de différenciation (signatures.py / state_scoring.py),
  2. définit les clonotypes biaisés (export B2 ou fallback, bias.py),
  3. croise état x clonalité x biais (crossing.py),
  4. écrit une table par dataset + figures, agrège un run_summary.json,
  5. met à jour le verdict D3 dans analyses/bridge/FINDINGS.md.

Support principal INTRA-souris (helminth_mouse, whole-transcriptome + TCR).
Extension humaine: asthma_airway_rahimi. Seumois (sans TCR) sert uniquement à
dériver la signature Th2 humaine, jamais de socle de croisement TCR. pandisease
est écarté du coeur D3 (recadré en référence TCR, sans condition ni label type 2,
matrice 3000 HVG).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from src.bridge import bias, crossing, signatures
from src.bridge.state_scoring import native_states, score_states
from src.common.io import REPO_ROOT, load_dataset

ANALYSES_DIR = REPO_ROOT / "analyses" / "bridge"
TABLES_DIR = ANALYSES_DIR / "tables"
FIGURES_DIR = ANALYSES_DIR / "figures"
SUMMARY_PATH = ANALYSES_DIR / "run_summary.json"
# interface cross-chantier (consommée par B2), versionnée, hors tables/ gitignored
STATE_LABELS_DIR = ANALYSES_DIR / "state_labels"

# Politique de définition d'état exportée: le label natif gold-standard prime
# quand il existe, sinon le scoring de marqueurs. Source unique d'état du projet.
EXPORTED_DEFINITION_POLICY = "native_annotation si dispo, sinon marker_score"

# datasets type 2 avec TCR apparié, croisés pour D3. (id, role)
TCR_DATASETS = ("helminth_mouse", "asthma_airway_rahimi")
SEUMOIS_ID = "hdm_human_seumois"  # source de la signature Th2 humaine, sans TCR


def _human_th2_extra(source: str) -> list[str]:
    """Signature Th2 dérivée de Seumois, si disponible (humain)."""
    try:
        seumois = load_dataset(SEUMOIS_ID, source=source)
    except FileNotFoundError:
        return []
    return signatures.derive_seumois_th2(seumois)


def _controls_not_exercised(adata) -> dict:
    """Trace les contrôles que les données ne permettent pas (D2/B2 et D3).

    bystander, exige specificity != unknown. HLA, exige hla_dr renseigné. Les deux
    datasets D3 sont specificity=unknown et hla_dr vide, donc non exerçables.
    """
    spec = set(adata.obs["specificity"].astype(str).unique())
    hla = adata.obs["hla_dr"].astype(str)
    return {
        "bystander_testable": spec != {"unknown"},
        "hla_testable": bool((hla.str.len() > 0).any()),
        "note": "specificity=unknown et hla_dr vide -> bystander et HLA non exercés"
        if spec == {"unknown"} and not (hla.str.len() > 0).any() else "",
    }


def _crossing_block(state, adata, b, clono, n_perm) -> dict:
    """Métriques de croisement pour une définition d'état donnée."""
    return {
        "state_source": state.state_source,
        "coverage": {k: round(v, 3) for k, v in state.coverage.items()},
        "state_composition": crossing.state_composition(state.table),
        "clonality_axis": crossing.clonality_axis(state.table, clono, n_perm=n_perm),
        "bias_axis": crossing.bias_axis(state.table, b.mask, n_perm=n_perm),
        "reservoir": crossing.reservoir(state.table, clono, n_perm=n_perm),
    }


def run_dataset(dataset_id: str, source: str, th2_extra: list[str],
                n_perm: int) -> dict:
    adata = load_dataset(dataset_id, source=source)
    species = str(adata.uns.get("dataset", {}).get("species")
                  or adata.obs["species"].iloc[0])
    extra = th2_extra if species == "human" else []
    b = bias.biased_mask(adata, dataset_id)
    clono = adata.obs["clonotype_id"].astype(str).to_numpy()

    # définition 1, scoring de marqueurs (toujours disponible)
    marker_state = score_states(adata, extra_th2=extra)
    definitions = {"marker_score": _crossing_block(marker_state, adata, b, clono, n_perm)}

    # définition 2, label natif gold-standard si le dataset en a un (ex. Rahimi)
    native = native_states(adata, dataset_id)
    if native is not None:
        definitions["native_annotation"] = _crossing_block(native, adata, b, clono, n_perm)

    # définition de référence (politique: natif d'abord), exportée comme source unique
    exported_definition = (native.state_source if native is not None
                           else marker_state.state_source)
    if source == "processed" and marker_state.state_source != "pseudocluster_noise":
        _export_state_labels(dataset_id, marker_state, native, exported_definition)

    res = {
        "dataset": dataset_id,
        "species": species,
        "n_cells": int(adata.n_obs),
        "frac_paired_tcr": float(adata.obs["has_paired_tcr"].mean()),
        "bias_source": b.bias_source,
        "bias_detail": b.detail,
        "th2_signature_extra_from_seumois": extra,
        "controls_not_exercised": _controls_not_exercised(adata),
        "exported_state_definition": exported_definition,
        "state_definitions": definitions,
    }

    # table par cellule (gitignored), définition marqueurs + état natif si présent
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    tab = marker_state.table.copy()
    tab["clonotype_id"] = clono
    tab["clonotype_size"] = crossing.clonotype_sizes(clono)
    tab["biased"] = b.mask
    if native is not None:
        tab["state_native"] = native.table["state"].to_numpy()
    tab.to_csv(TABLES_DIR / f"{dataset_id}_state_tcr.csv")
    _plot_dataset(dataset_id, tab)
    return res


def _export_state_labels(dataset_id: str, marker_state, native, reference: str) -> None:
    """Écrit l'interface d'état consommée par B2 (source unique du projet).

    Colonnes: cell_id, state (= définition de référence retenue), diff_axis,
    state_marker (scoring), state_native (label gold-standard si dispo), et
    reference_definition. On expose les deux définitions plutôt qu'une seule, pour
    que la divergence marqueurs/natif soit lisible en aval, le champ `state` porte
    la définition de référence (politique: natif d'abord).
    """
    STATE_LABELS_DIR.mkdir(parents=True, exist_ok=True)
    out = marker_state.table[["diff_axis"]].copy()
    out["state_marker"] = marker_state.table["state"].to_numpy()
    if native is not None:
        out["state_native"] = native.table["state"].to_numpy()
        out["state"] = out["state_native"]
    else:
        out["state"] = out["state_marker"]
    out["reference_definition"] = reference
    out = out[["state", "diff_axis", "state_marker"]
              + (["state_native"] if native is not None else [])
              + ["reference_definition"]]
    out.to_csv(STATE_LABELS_DIR / f"{dataset_id}.csv")


def _plot_dataset(dataset_id: str, tab) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    expanded = tab["clonotype_size"] >= 2
    axes[0].hist([tab.loc[~expanded, "diff_axis"], tab.loc[expanded, "diff_axis"]],
                 bins=30, label=["singleton", "expandu"], density=True)
    axes[0].set_xlabel("axe différenciation (progéniteur < 0 < effecteur)")
    axes[0].set_title(f"{dataset_id}: clonalité vs axe")
    axes[0].legend()
    comp = tab["state"].value_counts()
    axes[1].bar(comp.index.astype(str), comp.values)
    axes[1].set_title("composition d'état")
    axes[1].tick_params(axis="x", rotation=30)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / f"{dataset_id}_state_tcr.png", dpi=110)
    plt.close(fig)


def _associated(block: dict) -> dict:
    """Un dataset montre-t-il l'association D3 sous ce bloc de croisement ?

    Critère: décalage clonalité/axe significatif (p_perm < 0.05) ET réservoir au
    delà du null (reservoir p_perm < 0.05). On rapporte les deux séparément, le
    réservoir étant le test le plus exigeant (un simple décalage peut n'être que
    de l'expansion d'effecteurs, le pont progéniteur<->effecteur est la vraie
    signature de réservoir).
    """
    ca, rv = block["clonality_axis"], block["reservoir"]
    clon_sig = ca["p_perm"] is not None and ca["p_perm"] < 0.05
    res_sig = rv.get("p_perm") is not None and rv["p_perm"] < 0.05
    return {
        "state_source": block["state_source"],
        "clonality_delta_median": ca["delta_median"],
        "clonality_p": ca["p_perm"],
        "reservoir_frac_bridging": rv["frac_bridging"],
        "reservoir_frac_null": rv.get("frac_bridging_null"),
        "reservoir_p": rv.get("p_perm"),
        "clonality_significant": bool(clon_sig),
        "reservoir_significant": bool(res_sig),
        "state_associated": bool(clon_sig and res_sig),
    }


def _verdict(results: list[dict]) -> dict:
    """Verdict D3 par définition d'état, par dataset, côte à côte.

    Aucun dataset n'est imposé comme primaire pour les deux définitions:
    helminth_mouse n'a pas de label natif, donc seule la définition marqueurs y
    existe; Rahimi a les deux. On expose chaque (définition, dataset) avec son
    verdict d'association, le narratif tranché vit dans FINDINGS.md.
    """
    definitions = set()
    for r in results:
        definitions.update(r.get("state_definitions", {}).keys())

    out = {}
    for d in sorted(definitions):
        per_dataset = {}
        for r in results:
            block = r.get("state_definitions", {}).get(d)
            if block and block["state_source"] != "pseudocluster_noise":
                per_dataset[r["dataset"]] = _associated(block)
        out[d] = per_dataset
    return out


def main(argv=None) -> dict:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", choices=["fixture", "processed"], default="processed")
    ap.add_argument("--n-perm", type=int, default=2000)
    args = ap.parse_args(argv)

    th2_extra = _human_th2_extra(args.source)
    results = []
    for ds in TCR_DATASETS:
        try:
            results.append(run_dataset(ds, args.source, th2_extra, args.n_perm))
        except FileNotFoundError:
            results.append({"dataset": ds, "status": "absent (B1 non livré)"})

    summary = {
        "source": args.source,
        "exported_definition_policy": EXPORTED_DEFINITION_POLICY,
        "th2_signature_extra_from_seumois": th2_extra,
        "datasets": results,
        "D3": _verdict([r for r in results if "status" not in r]),
    }
    ANALYSES_DIR.mkdir(parents=True, exist_ok=True)
    SUMMARY_PATH.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(f"[B3] run {args.source}: D3={summary['D3']}")
    print(f"[B3] résumé écrit dans {SUMMARY_PATH}")
    return summary


if __name__ == "__main__":
    main()
