# Session B4, benchmark germline×MHC-II externe (branche feat/hla-imputation)

## RE-SCOPE 2026-05-27 (lire d'abord)
Projet passé en mode découverte, voir `PLAN.md`. Le PoC HLA initial est mort sur données publiques (canf_human inaccessible). B4 est repositionné en BENCHMARK EXTERNE:
- Sur un système où le biais germline × MHC-II fixé est déjà établi et dont le scTCR est public, caractériser ce biais avec notre pipeline, pour servir de point de comparaison à la signature de type 2 (B2) et calibrer ce qu'un "vrai" biais germline sur HLA fixé donne dans nos métriques.
- Datasets candidats (hors allergie, assumé), `celiac_dq2_sollid` (DQ2.5 biaisé vs DQ2.2 divers, Sollid/Rossjohn) et `ra_drb1_0401` (cit-TNC tétramère, Malmström/Kwok, Karolinska). Vérifier le dépôt des séquences TCR, demander à B1 l'ingestion si accessible.
- Livrable secondaire, recommandation de design chiffrée pour une cohorte familiale planifiée (combien de donneurs partageant un allèle pour voir un signal germline sur HLA fixé).
Si aucun benchmark n'est récupérable, B4 se réduit honnêtement à la reco de design de cohorte familiale. C'est hors du coeur allergie, clairement étiqueté comme tel dans les findings.

Le corps ci-dessous garde la mécanique d'analyse, l'imputation HLA depuis scRNA devient secondaire (les benchmarks sont déjà HLA-typés par design).

## Avant toute action
1. Lis `PLAN.md`, `docs/SCHEMA.md`, `docs/COLLABORATION.md`.
2. `git fetch origin && git switch feat/hla-imputation && git rebase origin/main`.
3. `python tests/fixtures/make_fixtures.py`. La colonne `hla_dr` des fixtures humaines est pré-remplie pour développer la mécanique.

## Ton périmètre (tu édites seulement)
`src/hla/`, `analyses/hla/`. Lecture seule partout ailleurs. Tu n'écris pas dans `data/processed`, si tu produis du HLA imputé, range-le dans `analyses/hla/`.

## Tâche
1. Évaluer la faisabilité d'imputer le HLA depuis le scRNA du dataset humain `canf_human`. Vérifier si les BAM/FASTQ bruts sont accessibles (souvent EGA à accès contrôlé), sinon documenter le blocage et se rabattre sur le HLA reporté dans le papier s'il existe.
2. Si faisable, imputer le HLA classe II (arcasHLA ou OptiType sur les reads), au moins HLA-DRB1/DQB1.
3. Tester le biais d'usage V/J en fonction du HLA-DR/DQ partagé entre donneurs. La restriction germline est-elle détectable sur HLA fixé dans ces données ?
4. Estimer la puissance, combien de donneurs partageant un même allèle faut-il pour voir un signal ? Donner une recommandation chiffrée pour le design d'une cohorte familiale planifiée.
5. Figures dans `analyses/hla/`, verdict de faisabilité sur Q3 dans `analyses/hla/FINDINGS.md`.

## Définition de fini
Mécanique relançable sur fixtures, verdict honnête sur la faisabilité réelle (y compris "bloqué par accès EGA" si c'est le cas), recommandation de design pour une cohorte familiale planifiée, PR ouverte vers main.

## Règles
Aucune tentative de contournement d'accès contrôlé. Imputation HLA depuis scRNA bruitée, le dire. Pas de tirets comme ponctuation dans la doc.
