# Session B2, signature TCR du programme CD4 de type 2 (branche feat/germline-convergence)

## RE-SCOPE 2026-05-27 (lire d'abord)
Projet passé en mode découverte, voir `PLAN.md`. Ta pipeline de convergence (déjà mergée) est réutilisée pour une question de découverte, pas seulement de cadrage. Nouvelle mission, D1 et D2:
- D1, à l'intérieur d'un dataset, existe-t-il une signature TCR (usage V/J, motifs CDR3, propriétés physicochimiques du CDR3) associée à l'état effecteur Th2, séparable de Th1/Treg ? Le label d'état vient de B3 ou des clusters transcriptionnels du dataset, le CDR3 et les propriétés priment sur l'identité du gène V (orthologie fragile).
- D2, cette signature réplique-t-elle entre datasets type 2 indépendants (asthme Rahimi humain, helminthe souris, et le sous-ensemble type 2 de la référence pan-maladie) ?
- Contrôles obligatoires, expansion clonale, restriction HLA, déséquilibre antigénique. Une signature qui disparaît après contrôle n'est pas retenue.
- Situer les segments d'intérêt candidats dans la signature reste un objectif, mais c'est la validation sur données privées (hors repo) qui tranchera.
Critère go/no-go du projet, la signature doit répliquer sur >= 2 datasets type 2 et survivre aux contrôles. Reporter le verdict D1/D2 dans `analyses/germline/FINDINGS.md`.

Le corps ci-dessous (méthodes, périmètre) reste valable.

## Avant toute action
1. Lis `PLAN.md`, `docs/SCHEMA.md`, `docs/COLLABORATION.md`.
2. `git fetch origin && git switch feat/germline-convergence && git rebase origin/main`.
3. `python tests/fixtures/make_fixtures.py`. Développe contre les fixtures via `src.common.io.load_dataset(id, source="fixture")` tant que B1 n'a pas livré. Bascule sur `source="processed"` ensuite.

## Ton périmètre (tu édites seulement)
`src/germline/`, `analyses/germline/`. Lecture seule partout ailleurs.

## Tâche
1. Charger les datasets avec TCR apparié (`has_paired_tcr`).
2. Mapping orthologue souris↔humain des gènes V/J via une table IMGT, à placer dans `src/germline/ortholog_map.py` avec ses sources. Documenter explicitement les gènes sans correspondance 1:1, ne pas forcer.
3. Usage TRAV/TRBV/TRAJ par dataset, par condition (allergique vs non), par spécificité. Tests d'enrichissement avec correction multiple.
4. Convergence CDR3, clustering avec tcrdist3 et/ou GLIPH2, recherche de motifs partagés inter-donneurs et inter-datasets.
5. Positionner les segments d'intérêt candidats (fournis par l'utilisateur via config) dans le paysage observé. Sont-ils des cas isolés ou la trace d'un pattern type 2 ?
6. Figures et table de convergence dans `analyses/germline/`. Verdict argumenté sur Q1 dans `analyses/germline/FINDINGS.md`.

## Définition de fini
Pipeline relançable sur fixtures puis sur données réelles, `FINDINGS.md` conclut sur Q1 avec les limites assumées (mapping orthologue fragile, batch inter-datasets), PR ouverte vers main.

## Règles
Rester hypothèse-generating, ne pas surinterpréter le pont souris↔humain. Pas de tirets comme ponctuation dans la doc.
