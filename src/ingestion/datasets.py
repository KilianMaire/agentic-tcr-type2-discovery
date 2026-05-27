"""Harmoniseurs par dataset. Chacun produit un AnnData conforme au schéma.

On garde la nomenclature V/J native (souris ou humaine), aucun mapping
orthologue ici, c'est le travail de B2. Les harmoniseurs s'appuient sur geo.py
pour le téléchargement/lecture et sur harmonize.build_anndata pour la mise en
conformité finale.
"""
from __future__ import annotations

from pathlib import Path

from src.ingestion import geo, zenodo
from src.ingestion.harmonize import build_anndata
from src.ingestion.tcr import contigs_to_obs

# ---------------------------------------------------------------------------
# helminth_mouse, Radtke 2022 eLife, GSE181342
# ---------------------------------------------------------------------------

# nom de sample GEO -> (tissue schéma, label réplicat). Les 4 échantillons
# appariés GEX+VDJ. "_1"/"_2" sont des réplicats (pools), pas des animaux
# uniques, voir QC. medLN_MLN (GEX seul, hashtag) est exclu de l'objet apparié.
_RADTKE_SAMPLES = {
    "GSE181342_217393_Lung_1": ("lung", "rep1"),
    "GSE181342_217394_MLN_1": ("mln", "rep1"),
    "GSE181342_217395_Lung_2": ("lung", "rep2"),
    "GSE181342_217396_MLN_2": ("mln", "rep2"),
}


def harmonize_helminth_mouse(raw_dir: Path, descriptor: dict):
    """4 échantillons 10x GEX+VDJ, MLN et poumon, d10 post Nippostrongylus."""
    import anndata as ad
    import pandas as pd

    parts = []
    for sample, (tissue, rep) in _RADTKE_SAMPLES.items():
        prefix = raw_dir / sample
        adata = geo.read_10x_sample(prefix)
        contigs = contigs_to_obs(
            raw_dir / (sample + "_filtered_contig_annotations.csv.gz")
        )

        obs = adata.obs.copy()
        obs.index = [bc.split("-")[0] if "-" in bc else bc for bc in obs.index]
        # les barcodes contigs gardent parfois le suffixe -1, on aligne sur le nu
        contigs.index = [bc.split("-")[0] if "-" in bc else bc
                         for bc in contigs.index]
        obs = obs.join(contigs, how="left")

        obs["donor_id"] = f"nb_{rep}"
        obs["tissue"] = tissue
        obs["condition"] = "infected"
        obs["specificity"] = "unknown"  # tri 4get+ (rapporteur IL-4), pas un dosage de spécificité
        obs["cell_id"] = [f"{sample}_{bc}" for bc in obs.index]
        adata.obs = obs.reset_index(drop=True)
        adata.obs_names = obs["cell_id"].values
        parts.append(adata)

    merged = ad.concat(parts, join="outer", index_unique=None, fill_value=0)
    merged.obs = merged.obs.fillna("")

    counts = merged.X.copy()
    uns = {
        "id": descriptor["id"], "species": descriptor["species"],
        "allergen": descriptor["allergen"], "platform": "10x 5' GEX+VDJ",
        "accession": descriptor["accession"], "doi": descriptor["doi"],
    }
    return build_anndata(merged.X, counts, merged.obs, merged.var, uns)


# ---------------------------------------------------------------------------
# hdm_human_seumois, Seumois 2020 Sci Immunol, GSE146170 (transcriptome seul)
# ---------------------------------------------------------------------------

_SEUMOIS_SUBSETS = ("TEFF", "TH2", "TNEG", "TREG")
# diseasegroup natif -> condition schéma. AR allergic rhinitis, AS_AL asthme
# allergique, AS_NA asthme non allergique, HC contrôle sain.
_SEUMOIS_CONDITION = {
    "AR": "allergic", "AS_AL": "allergic",
    "AS_NA": "nonallergic", "HC": "nonallergic",
}


def harmonize_hdm_human_seumois(raw_dir: Path, descriptor: dict):
    """4 sous-ensembles CD4 (TEFF/TH2/TNEG/TREG), pas de TCR (transcriptome seul)."""
    import anndata as ad
    import pandas as pd
    from scipy.sparse import csr_matrix

    parts = []
    for subset in _SEUMOIS_SUBSETS:
        umi_path = raw_dir / f"GSE146170_allergen_{subset}_umi.txt.gz"
        ann_path = raw_dir / f"GSE146170_allergen_{subset}_annotation.txt.gz"

        umi = pd.read_csv(umi_path, sep="\t", index_col=0, compression="gzip")
        ann = pd.read_csv(ann_path, sep="\t", index_col=0, compression="gzip")

        X = csr_matrix(umi.T.values.astype("float32"))  # cellules x gènes
        cells = umi.columns.to_list()
        ann = ann.reindex(cells)

        obs = pd.DataFrame(index=cells)
        obs["donor_id"] = "seumois_" + ann["donor"].astype(str)
        obs["tissue"] = "blood"
        obs["diseasegroup_native"] = ann["diseasegroup"].astype(str)
        obs["condition"] = ann["diseasegroup"].map(_SEUMOIS_CONDITION).fillna("")
        obs["celltype_native"] = ann["celltype"].astype(str)
        # TNEG = fraction CD154-négative (bystander), les autres sont réactives
        obs["specificity"] = obs["celltype_native"].map(
            lambda c: "bystander" if c.upper() == "TNEG" else "specific"
        )
        obs["cell_id"] = [f"{subset}_{c}" for c in cells]
        # transcriptome seul, colonnes TCR laissées vides, has_paired_tcr False
        obs["has_paired_tcr"] = False

        var = pd.DataFrame(index=umi.index.astype(str))
        adata = ad.AnnData(X=X, obs=obs.reset_index(drop=True), var=var)
        adata.obs_names = obs["cell_id"].values
        parts.append(adata)

    merged = ad.concat(parts, join="outer", index_unique=None, fill_value=0)
    merged.obs = merged.obs.fillna("")

    counts = merged.X.copy()
    uns = {
        "id": descriptor["id"], "species": descriptor["species"],
        "allergen": descriptor["allergen"], "platform": "10x 3' GEX (no VDJ)",
        "accession": descriptor["accession"], "doi": descriptor["doi"],
    }
    return build_anndata(merged.X, counts, merged.obs, merged.var, uns)


# ---------------------------------------------------------------------------
# asthma_airway_rahimi, Rahimi 2025 (Mucosal Immunol 2026), GSE297584
# ---------------------------------------------------------------------------
# group natif -> condition schéma. AA asthme allergique, HC contrôle sain.
_RAHIMI_CONDITION = {"AA": "allergic", "HC": "nonallergic"}
# sample_type natif -> tissue schéma. bal lavage bronchoalvéolaire, brush
# brossage bronchique (épithélium des voies aériennes).
_RAHIMI_TISSUE = {"bal": "bal", "brush": "bronchial_brush"}


def _align_counts(raw_X, raw_genes, target_genes):
    """Réaligne une matrice de comptes (cellules x raw_genes) sur target_genes.

    Les gènes cibles absents du brut deviennent des colonnes nulles. Premier
    occurrence retenue en cas de symbole dupliqué côté brut.
    """
    import numpy as np
    from scipy.sparse import csr_matrix, lil_matrix

    pos = {}
    for i, g in enumerate(raw_genes):
        pos.setdefault(g, i)
    src_cols, dst_cols = [], []
    for j, g in enumerate(target_genes):
        i = pos.get(g)
        if i is not None:
            src_cols.append(i)
            dst_cols.append(j)
    raw_csc = raw_X[:, src_cols].tocsc()
    out = lil_matrix((raw_X.shape[0], len(target_genes)), dtype="float32")
    out[:, dst_cols] = raw_csc
    return out.tocsr()


def harmonize_asthma_airway_rahimi(raw_dir: Path, descriptor: dict):
    """CD4 BAL + brossage bronchique, 3 asthmatiques allergiques + 3 sains.

    Part de l'objet CD4 traité des auteurs (GSE297584_cd4_data.h5ad, X
    log-normalisé, TCR apparié déjà annoté en obs). Les comptes bruts sont
    réassemblés depuis les matrices CellRanger par échantillon (GSE297584_RAW.tar).
    Les doublets annotés sont exclus.
    """
    import tarfile

    import anndata as ad
    import numpy as np
    import scanpy as sc
    from scipy.sparse import vstack

    cd4 = ad.read_h5ad(raw_dir / "GSE297584_cd4_data.h5ad")
    cd4 = cd4[cd4.obs["annotation"] != "doublets"].copy()

    raw_root = raw_dir / "RAW"
    if not raw_root.exists():
        with tarfile.open(raw_dir / "GSE297584_RAW.tar") as tf:
            raw_root.mkdir(parents=True, exist_ok=True)
            tf.extractall(raw_root)

    counts_blocks, order = [], []
    for chan in cd4.obs["Channel"].cat.categories:
        mask = (cd4.obs["Channel"] == chan).to_numpy()
        if not mask.any():
            continue
        h5 = next(raw_root.glob(f"GSM*_{chan}_raw_feature_bc_matrix.h5"))
        raw = sc.read_10x_h5(str(h5))
        raw_pos = {bc: i for i, bc in enumerate(raw.obs_names)}
        sub = cd4[mask]
        rows = [raw_pos[bc.rsplit("-", 1)[0] + "-1"] for bc in sub.obs_names]
        block = _align_counts(raw.X[rows], list(raw.var_names), list(cd4.var_names))
        counts_blocks.append(block)
        order.append(np.where(mask)[0])

    order = np.concatenate(order)
    cd4 = cd4[order].copy()  # aligne l'ordre des cellules sur les blocs de comptes
    counts = vstack(counts_blocks).tocsr()

    o = cd4.obs
    import pandas as pd
    obs = pd.DataFrame(index=cd4.obs_names)
    obs["cell_id"] = ["rahimi_" + str(b) for b in cd4.obs_names]
    obs["donor_id"] = "rahimi_" + o["donor"].astype(str)
    st = o["sample_type"].astype(str)
    obs["tissue"] = st.map(_RAHIMI_TISSUE).fillna(st)
    obs["condition"] = o["group"].astype(str).map(_RAHIMI_CONDITION).fillna("")
    # Th2 défini transcriptionnellement (annotation), pas par dosage antigénique
    obs["specificity"] = "unknown"
    obs["annotation_native"] = o["annotation"].astype(str)
    obs["sample_type_native"] = o["sample_type"].astype(str)
    obs["group_native"] = o["group"].astype(str)
    obs["tcr_alpha_v"] = o["TRA_v_gene"].astype(str)
    obs["tcr_alpha_j"] = o["TRA_j_gene"].astype(str)
    obs["tcr_alpha_cdr3"] = o["TRA_cdr3"].astype(str)
    obs["tcr_beta_v"] = o["TRB_v_gene"].astype(str)
    obs["tcr_beta_j"] = o["TRB_j_gene"].astype(str)
    obs["tcr_beta_cdr3"] = o["TRB_cdr3"].astype(str)
    obs["clonotype_id"] = o["clone"].astype(str)

    uns = {
        "id": descriptor["id"], "species": descriptor["species"],
        "allergen": descriptor["allergen"], "platform": "10x 5' GEX+VDJ",
        "accession": descriptor["accession"], "doi": descriptor["doi"],
        "counts_available": True, "gex_processing": "raw+lognorm",
    }
    return build_anndata(cd4.X, counts, obs, cd4.var, uns)


# ---------------------------------------------------------------------------
# pandisease_tcr_ref, huARdb v2 / TCR-DeepInsight, Cell Discov 2025
# Zenodo 10.5281/zenodo.12741480, CC-BY 4.0
# ---------------------------------------------------------------------------
# Réalité du dépôt (vérifié 2026-05-27, voir QC.md): matrice intégrée
# log-normalisée, 3000 gènes HVG, AUCUN compte brut. 68 études cancer /
# auto-immun / infection / IBD, AUCUNE condition asthme/allergie/dermatite, et
# AUCUN label Th2 natif (sous-types CD4: Cycling, IFNG+, TFH, Tm, Tn, Treg).
# Arbitrage coordinateur (2026-05-27): ingérer le compartiment CD4 + TCR
# apparié en entier comme référence TCR à grande échelle, PAS comme dataset
# type 2. Ne compte pas dans le go/no-go D2. Th2 seulement de novo par B2.
_PANDISEASE_RECORD = "12741480"
_PANDISEASE_GEX = "human_gex_reference_v2.h5ad"


def harmonize_pandisease_tcr_ref(raw_dir: Path, descriptor: dict):
    """Compartiment CD4 (cell_subtype_v3 = CD4+ *) avec TCR apparié, ~1.14M cellules.

    X est la matrice intégrée log-normalisée 3000 HVG du dépôt, aucun compte
    brut disponible (counts omis, counts_available=False). On garde la
    nomenclature V/J native et les labels natifs (cell_subtype_v3, study_name)
    pour que B2 dérive un programme type 2 de novo.
    """
    import anndata as ad

    gex = zenodo.download_file(_PANDISEASE_RECORD, _PANDISEASE_GEX, raw_dir)

    backed = ad.read_h5ad(gex, backed="r")
    mask = backed.obs["cell_subtype_v3"].astype(str).str.startswith("CD4+")
    adata = backed[mask.to_numpy()].to_memory()
    backed.file.close()

    o = adata.obs
    import pandas as pd
    obs = pd.DataFrame(index=adata.obs_names)
    obs["cell_id"] = [f"huardb_{b}" for b in adata.obs_names]
    obs["donor_id"] = "huardb_" + o["individual"].astype(str)
    obs["tissue"] = ""  # non renseigné par cellule dans le dépôt
    obs["condition"] = ""  # pas de label maladie par cellule (niveau étude seul)
    obs["specificity"] = "unknown"
    obs["cell_subtype_native"] = o["cell_subtype_v3"].astype(str)
    obs["study_native"] = o["study_name"].astype(str)
    obs["sample_native"] = o["sample_name"].astype(str)
    obs["tcr_alpha_v"] = o["TRAV"].astype(str)
    obs["tcr_alpha_j"] = o["TRAJ"].astype(str)
    obs["tcr_alpha_cdr3"] = o["CDR3a"].astype(str)
    obs["tcr_beta_v"] = o["TRBV"].astype(str)
    obs["tcr_beta_j"] = o["TRBJ"].astype(str)
    obs["tcr_beta_cdr3"] = o["CDR3b"].astype(str)
    obs["clonotype_id"] = o["tcr"].astype(str)

    var = adata.var.copy()
    uns = {
        "id": descriptor["id"], "species": descriptor["species"],
        "allergen": descriptor["allergen"], "platform": "10x 5' GEX+VDJ (intégré)",
        "accession": descriptor["accession"], "doi": descriptor["doi"],
        "counts_available": False, "gex_processing": "integrated_lognorm_hvg3000",
    }
    return build_anndata(adata.X, None, obs, var, uns)


# registre id -> (harmoniseur, liste de tokens de fichiers à télécharger)
HARMONIZERS = {
    "helminth_mouse": (harmonize_helminth_mouse, None),
    "hdm_human_seumois": (harmonize_hdm_human_seumois, None),
    "asthma_airway_rahimi": (harmonize_asthma_airway_rahimi,
                             ["cd4_data.h5ad", "RAW.tar"]),
    # source Zenodo: le harmoniseur télécharge lui-même (cli ne passe pas par geo)
    "pandisease_tcr_ref": (harmonize_pandisease_tcr_ref, None),
}
