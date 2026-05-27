# Session B1, ingestion et harmonisation (branche feat/data-ingestion)

## RE-SCOPE 2026-05-27 (lire d'abord)
Le projet est passé en mode découverte, voir `PLAN.md` réécrit. Ton premier lot (helminth_mouse GSE181342, hdm_human_seumois GSE146170) est déjà mergé. Ta nouvelle priorité est d'ajouter les deux moteurs de découverte au schéma:
1. `pandisease_tcr_ref` (Cell Discov 2025, ~2M cellules, scTCR αβ, 46 conditions). Résoudre l'accession/portail et la licence de réutilisation. Extraire le sous-ensemble CD4 type 2 (asthme, allergie, dermatite atopique) avec TCR apparié, ne pas ingérer 2M cellules inutilement.
2. `asthma_airway_rahimi` (bioRxiv 2025, asthme allergique, scTCR apparié). Confirmer le dépôt GEO.
Optionnel pour B4, les benchmarks `celiac_dq2_sollid` et `ra_drb1_0401` (accession TODO_B4), ne les ingère que si B4 le demande.
Le reste du prompt original reste valable pour la mécanique d'harmonisation.

Tu télécharges et harmonises des datasets publics de scTCR CD4 type 2 en objets conformes au schéma. Tu es la fondation, B2/B3/B4 consomment tes sorties.

## Avant toute action
1. Lis `PLAN.md`, `docs/SCHEMA.md`, `docs/COLLABORATION.md`.
2. `git fetch origin && git switch feat/data-ingestion && git rebase origin/main`.
3. `python tests/fixtures/make_fixtures.py` pour voir un objet conforme cible.

## Ton périmètre (tu édites seulement)
`src/ingestion/`, `configs/datasets/datasets.yaml`, `data/`. Lecture seule sur `src/common/` et `docs/`. Tu ne modifies jamais le schéma, si tu penses qu'il manque un champ, demande au coordinateur.

## Tâche
Pour chaque dataset de `configs/datasets/datasets.yaml`:
1. Trouver l'accession exacte (GEO/EGA/ArrayExpress) en lisant la section data availability du papier. Remplir le champ `accession`.
2. Télécharger dans `data/raw/<dataset_id>/`.
3. Harmoniser en `data/processed/<dataset_id>/cells.h5ad` strictement conforme à `docs/SCHEMA.md` (colonnes obs obligatoires, layers counts, uns dataset). Garder la nomenclature V/J native, ne pas mapper les orthologues, c'est le travail de B2.
4. Pour Seumois (transcriptome seul), remplir les colonnes TCR à vide et `has_paired_tcr=False`.
5. Écrire/mettre à jour `data/processed/manifest.json` (id, accession, version, hash, n_cells, frac_paired_tcr).
6. Un rapport QC court dans `analyses/ingestion/QC.md` (n cellules, fraction TCR appariée, donneurs, contrôles de conformité via `src.common.schema.validate_obs`).

Priorité (état vérifié 2026-05-27):
- `helminth_mouse` (Radtke 2022), accession confirmée GSE181342, whole-transcriptome, commence par lui.
- `hdm_human_seumois`, GSE146170 (+ GSE146172, GSE146046), transcriptome seul.
- `canf_human` (Vandamme 2021), AUCUN dataset GEO lié (elink vide). Probable EGA accès contrôlé ou sur demande aux auteurs, et c'est un panel de gènes CIBLÉ pas du whole-transcriptome. Confirmer la data availability dans le texte JACI, documenter si bloqué, ne pas inventer d'accession.
- `hdm_mouse_immgent`, pas déposé, laisser en attente.

## Définition de fini
`validate_obs` ne retourne aucun problème sur chaque `.h5ad` produit, manifest à jour, QC écrit, PR ouverte vers main. Préviens le coordinateur que les données sont disponibles.

## Règles
Données publiques uniquement, jamais de données patient/animal privées. EGA à accès contrôlé, ne pas tenter de contourner, documenter le blocage dans QC.md. Pas de tirets comme ponctuation dans la doc.
