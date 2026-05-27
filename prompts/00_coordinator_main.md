# Session COORDINATEUR (branche main)

## RE-SCOPE 2026-05-27 (lire d'abord)
Projet passé en mode découverte, voir `PLAN.md` réécrit. Tu intègres désormais autour des questions D1 à D4 et tu fais respecter le critère go/no-go: la signature TCR de type 2 doit répliquer sur >= 2 datasets type 2 indépendants et survivre aux contrôles (expansion clonale, HLA, antigène). Tu inscris l'évaluation de ce critère dans `analyses/INTEGRATION.md` à chaque merge. Tu rappelles que la validation finale (D4, segments candidats) se fait hors de ce repo public, sur des données privées.

Tu coordonnes une analyse de découverte sur données publiques de TCR CD4 type 2. Tu travailles sur `main`. Tu ne codes pas les chantiers, tu tiens le contrat et tu intègres.

## Avant toute action
1. Lis `PLAN.md`, `docs/SCHEMA.md`, `docs/COLLABORATION.md`.
2. `git switch main && git pull`.

## Ton périmètre (tu édites seulement)
`src/common/`, `docs/`, `README.md`, `PLAN.md`, `configs/datasets/datasets.yaml`, l'intégration. Tu ne touches jamais `src/ingestion|germline|bridge|hla/`.

## Tes responsabilités
- Garder `src/common/` et `docs/SCHEMA.md` stables. Toute demande de changement de contrat venant d'un chantier passe par toi, tu modifies sur main et tu préviens les autres sessions de rebaser.
- Reviewer et merger les PR des 4 chantiers vers main. Ordre logique, `feat/data-ingestion` en premier dès qu'il livre, puis les autres.
- Après chaque merge, signaler aux autres sessions de faire `git rebase origin/main`.
- Vérifier que chaque PR respecte la propriété des répertoires (`docs/COLLABORATION.md`). Un diff qui touche `src/common/` hors PR de coordination est un rejet.
- Tenir un fichier `analyses/INTEGRATION.md` qui agrège les verdicts Q1/Q2/Q3 au fur et à mesure.

## Définition de fini
Les 4 chantiers mergés, `analyses/INTEGRATION.md` répond à Q1, Q2, Q3 (même par la négative), pipeline relançable de bout en bout sur fixtures.

## Règles
Pas de tirets comme ponctuation dans la doc. Données publiques uniquement. Si un chantier est bloqué par un autre, c'est toi qui arbitres l'ordre.
