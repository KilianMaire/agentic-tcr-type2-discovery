"""Orchestration de l'ingestion B1.

Usage:
    python -m src.ingestion <dataset_id> [<dataset_id> ...]
    python -m src.ingestion --all          # tous les datasets harmonisables
    python -m src.ingestion --qc-only       # régénère seulement analyses/ingestion/QC.md

Pour chaque dataset harmonisable, télécharge dans data/raw/<id>/, harmonise en
data/processed/<id>/cells.h5ad, valide via src.common.schema.validate_obs, met
à jour le manifest, puis régénère le rapport QC.
"""
from __future__ import annotations

import sys
from pathlib import Path

from src.common.schema import validate_obs
from src.ingestion import config, manifest
from src.ingestion.datasets import HARMONIZERS
from src.ingestion.qc import qc_stats

ANALYSES_DIR = config.REPO_ROOT / "analyses" / "ingestion"
QC_PATH = ANALYSES_DIR / "QC.md"

# Décisions d'harmonisation à signaler aux chantiers consommateurs.
_CAVEATS = {
    "helminth_mouse": (
        "donor_id encode le réplicat (rep1/rep2), pas un animal unique, les "
        "échantillons GEO sont des pools. Échantillon medLN_MLN (GEX seul, "
        "hashtag, GSM6211080-83) exclu de l'objet apparié faute de VDJ. "
        "specificity=unknown, tri 4get+ (rapporteur IL-4) et non dosage de "
        "spécificité antigénique."
    ),
    "hdm_human_seumois": (
        "transcriptome seul, colonnes TCR vides et has_paired_tcr=False. "
        "specificity heuristique: TNEG -> bystander, TEFF/TH2/TREG -> specific "
        "(à revisiter par B3). condition mappée depuis diseasegroup natif "
        "(AR/AS_AL -> allergic, AS_NA/HC -> nonallergic), valeur native "
        "conservée dans obs['diseasegroup_native']. GSE146046 (donneur unique "
        "AS3E4d_4013) non ingéré, hors cohorte principale."
    ),
    "asthma_airway_rahimi": (
        "objet construit depuis l'h5ad CD4 traité des auteurs (X log-normalisé) "
        "+ comptes bruts réassemblés depuis les matrices CellRanger par "
        "échantillon. Doublets annotés exclus. specificity=unknown: les états "
        "Th2 sont définis transcriptionnellement (cluster natif 6. CD4T IL13, "
        "IL17RB), pas par dosage allergène-spécifique, caveat porté. tissue: "
        "bal (lavage bronchoalvéolaire) et bronchial_brush (brossage). 3 "
        "asthmatiques allergiques + 3 sains. DOI = preprint bioRxiv, version "
        "publiée Mucosal Immunol 2026 (mêmes accessions GSE297584/dbGaP). FASTQ "
        "bruts sous dbGaP phs004253 (accès contrôlé), non requis ici. Licence "
        "CC-BY-NC-ND (version publiée)."
    ),
    "pandisease_tcr_ref": (
        "RÔLE RECADRÉ par le coordinateur (2026-05-27): référence TCR CD4 à "
        "grande échelle, PAS un dataset type 2. Ne compte pas dans le go/no-go "
        "D2. Le dépôt Zenodo (huARdb v2, CC-BY 4.0) ne contient AUCUN compte "
        "brut (X = matrice intégrée log-normalisée, 3000 gènes HVG), d'où "
        "counts omis et counts_available=False, gex_processing="
        "integrated_lognorm_hvg3000. AUCUNE condition asthme/allergie/dermatite "
        "parmi les 68 études (cancer/auto-immun/infection/IBD), donc condition "
        "laissée vide. AUCUN label Th2 natif (sous-types CD4: Cycling, IFNG+, "
        "TFH, Tm, Tn, Treg), label natif conservé dans obs['cell_subtype_native']; "
        "le programme type 2 est à dériver de novo par B2 (GATA3/IL4/IL5/IL13/"
        "IL1RL1/CCR4/CCR8 présents dans les HVG). Compartiment CD4 entier ingéré "
        "(cell_subtype_v3 = CD4+ *), pas de sous-échantillonnage (le signal de "
        "convergence vit dans la queue des clonotypes rares). study_name natif "
        "conservé. 2 cohortes (AML, Kawasaki) absentes du dépôt public (EGA)."
    ),
}


def ingest_one(dataset_id: str) -> "ad.AnnData":  # noqa: F821
    if dataset_id not in HARMONIZERS:
        raise SystemExit(
            f"{dataset_id} n'a pas d'harmoniseur (non déposé ou accès contrôlé). "
            f"Voir analyses/ingestion/QC.md pour le statut."
        )
    descriptor = config.get_dataset(dataset_id)
    harmonizer, only = HARMONIZERS[dataset_id]
    raw_dir = config.RAW_DIR / dataset_id

    accession = str(descriptor["accession"])
    if accession.startswith("GSE"):
        print(f"[{dataset_id}] téléchargement de {accession} ...")
        from src.ingestion import geo
        geo.download_series(accession, raw_dir, only=only)
    else:
        # source non-GEO (ex. Zenodo), le harmoniseur télécharge ce dont il a besoin
        print(f"[{dataset_id}] source {accession}, téléchargement délégué à l'harmoniseur ...")

    print(f"[{dataset_id}] harmonisation ...")
    adata = harmonizer(raw_dir, descriptor)

    problems = validate_obs(adata.obs)
    if problems:
        raise SystemExit(f"[{dataset_id}] NON CONFORME: {problems}")

    out = config.PROCESSED_DIR / dataset_id / "cells.h5ad"
    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out)
    manifest.upsert(manifest.entry_for(adata, out))
    print(f"[{dataset_id}] écrit {out} ({adata.n_obs} cellules), manifest à jour.")
    return adata


def _status_line(ds: dict) -> tuple[str, str]:
    """(statut, note) pour un dataset non harmonisé, lu depuis le descripteur."""
    acc = str(ds.get("accession", ""))
    # le rôle blocked prime, même quand une accession existe (ex. EGA contrôlé)
    if ds.get("role") == "blocked" or acc.startswith("NONE"):
        return "bloqué", ds.get("notes", "aucun dataset public lié")
    if acc.startswith("TODO") or "PENDING" in acc:
        return "en attente", ds.get("notes", "non déposé")
    return "à ingérer", ds.get("notes", "")


def write_qc() -> None:
    """Régénère analyses/ingestion/QC.md depuis les h5ad présents + le config."""
    import anndata as ad

    ANALYSES_DIR.mkdir(parents=True, exist_ok=True)
    lines = [
        "# QC ingestion (B1)",
        "",
        "Rapport régénéré par `python -m src.ingestion --qc-only`. Conformité",
        "vérifiée via `src.common.schema.validate_obs` sur chaque `.h5ad` produit.",
        "",
    ]
    for ds in config.load_datasets():
        ds_id = ds["id"]
        h5ad = config.PROCESSED_DIR / ds_id / "cells.h5ad"
        lines.append(f"## {ds_id}")
        lines.append("")
        lines.append(f"Source: {ds.get('source', '')}. DOI: {ds.get('doi', '')}.")
        lines.append("")
        if h5ad.exists():
            adata = ad.read_h5ad(h5ad)
            s = qc_stats(adata)
            conform = "conforme" if not s["conformity_problems"] else \
                f"NON CONFORME: {s['conformity_problems']}"
            # au-delà de ~20 donneurs (référence multi-études), on tronque pour
            # garder le rapport lisible, le compte exact reste en tête de ligne.
            donors = s["donors"]
            shown = ", ".join(donors[:20])
            if len(donors) > 20:
                shown += f", ... (+{len(donors) - 20} autres)"
            lines += [
                f"Accession: {adata.uns['dataset'].get('accession', '')}. "
                f"Plateforme: {adata.uns['dataset'].get('platform', '')}.",
                "",
                f"- cellules: {s['n_cells']}",
                f"- gènes: {s['n_genes']}",
                f"- donneurs: {s['n_donors']} ({shown})",
                f"- fraction TCR appariée: {s['frac_paired_tcr']}",
                f"- par tissu: {s['by_tissue']}",
                f"- par condition: {s['by_condition']}",
                f"- conformité schéma: {conform}",
                "",
            ]
            if _CAVEATS.get(ds_id):
                lines += [f"Notes d'harmonisation: {_CAVEATS[ds_id]}", ""]
        else:
            status, note = _status_line(ds)
            lines += [
                f"Statut: {status}. Accession déclarée: {ds.get('accession', '')}.",
                "",
                f"{note}",
                "",
            ]
            if ds.get("data_availability"):
                lines += ["Data availability (vérifié par B1):", "",
                          ds["data_availability"].strip(), ""]
    QC_PATH.write_text("\n".join(lines) + "\n")
    print(f"QC écrit dans {QC_PATH}")


def main(argv: list[str] | None = None) -> None:
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        raise SystemExit(__doc__)
    if "--qc-only" in argv:
        write_qc()
        return
    if "--all" in argv:
        targets = list(HARMONIZERS)
    else:
        targets = [a for a in argv if not a.startswith("--")]
    for ds_id in targets:
        ingest_one(ds_id)
    write_qc()


if __name__ == "__main__":
    main()
