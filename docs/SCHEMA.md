# Contrat de données (gelé sur main)

Ce schéma est l'interface entre l'ingestion (B1) et les analyses (B2, B3, B4). Il ne change que par PR sur main, avec coordination. Tant qu'il est gelé, chaque chantier peut développer sans toucher au code des autres.

## Objet par dataset

Un fichier `.h5ad` (AnnData) par dataset, dans `data/processed/<dataset_id>/cells.h5ad`.

- `adata.X`, meilleure expression disponible (log1p normalisée en règle générale).
- `adata.layers["counts"]`, comptes bruts. **Optionnel** (relaxé le 2026-05-27). Quand le dépôt ne fournit pas de comptes bruts (ex. matrice intégrée log-normalisée), on omet la couche. Interdit d'y stocker une matrice normalisée: une couche nommée `counts` contient des comptes bruts ou n'existe pas.
- `adata.obs`, métadonnées par cellule (colonnes ci-dessous).
- `adata.uns["dataset"]`, descripteur (id, espèce, allergène, plateforme, accession, doi), plus deux champs de provenance d'expression:
  - `counts_available` (bool), comptes bruts présents dans `layers["counts"]` ou non.
  - `gex_processing` (str), nature de la matrice `X`, ex `raw+lognorm`, `integrated_lognorm_hvg3000`. Permet aux analyses d'état (B3) de juger si un re-scoring de novo est fiable.

## Colonnes obligatoires de `adata.obs`

| colonne | type | description |
|---|---|---|
| `cell_id` | str | identifiant unique de cellule |
| `donor_id` | str | individu ou souris |
| `species` | str | `human` ou `mouse` |
| `allergen` | str | ex `der_p`, `can_f`, `nippostrongylus`, `none` |
| `specificity` | str | `specific`, `bystander`, `unknown` |
| `condition` | str | ex `allergic`, `nonallergic`, `infected`, `naive` |
| `tissue` | str | ex `blood`, `lung`, `mln` |
| `tcr_alpha_v` | str | gène TRAV appelé (nomenclature IMGT native), ou vide |
| `tcr_alpha_j` | str | gène TRAJ, ou vide |
| `tcr_alpha_cdr3` | str | CDR3a acide aminé, ou vide |
| `tcr_beta_v` | str | gène TRBV, ou vide |
| `tcr_beta_j` | str | gène TRBJ, ou vide |
| `tcr_beta_cdr3` | str | CDR3b acide aminé, ou vide |
| `clonotype_id` | str | clé de clonotype intra-dataset, ou vide |
| `has_paired_tcr` | bool | alpha et beta présents |
| `hla_dr` | str | si typé/imputé, sinon vide (réservé B4) |

Les gènes V/J restent en nomenclature native (souris ou humaine). Le mapping orthologue est la responsabilité de B2, dans `src/germline/`, jamais dans l'ingestion.

## Manifest

`data/processed/manifest.json`, liste des datasets livrés avec leur version, accession, hash, nombre de cellules, fraction avec TCR apparié. Produit et mis à jour par B1.

## Fixtures

`tests/fixtures/` contient des `.h5ad` synthétiques minuscules respectant ce schéma, pour développer hors données réelles. Générés par `tests/fixtures/make_fixtures.py`.
