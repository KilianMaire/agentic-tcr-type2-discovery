# Conclusion, clôture du dépôt

Statut: clos le 2026-05-27. Ressource plus résultat négatif honnête. Le détail chiffré et les verdicts par question vivent dans `analyses/INTEGRATION.md`, ce fichier en donne la lecture d'ensemble et indique la suite.

## Ce qui a été testé

La thèse de découverte (cf. `PLAN.md`): les réponses CD4 de type 2 portent une empreinte TCR du programme Th2, une signature physicochimique/CDR3 séparable de Th1/Treg (D1) et répliquée entre datasets type 2 indépendants (D2), couplée à l'axe de différenciation (D3), avec une validation finale sur données privées hors de ce repo public (D4).

## Verdict

**Négatif, robuste.** Sur les données publiques disponibles, la signature physicochimique/CDR3 du programme Th2 est au niveau du hasard.

- D1, classifieur physicochimique Th2 vs reste à AUROC ~0.49 (p > 0.6) sur les deux datasets, après collapse clonal, et sous les deux définitions d'état (proxy par marqueurs et cluster Th2 natif gold-standard de Rahimi). Le signal est nul dès D1.
- D2, `replicates=false`, `transfer_null_pvalue=0.985` (label marqueurs) et 0.597 (label natif), 0 motif CDR3 partagé sur >= 2 datasets. D1 étant nul, D2 n'a rien à répliquer.
- D3, non robuste, cohérent avec D1/D2. Sous le label natif, le cluster Th2 réel de Rahimi fait ~190 cellules et tout signal d'axe humain s'effondre.

Le gate go/no-go a fonctionné: `replicates=true` était rendu impossible sur du bruit ou un artefact clonal (flag durci PR #3, audit validateur), et le négatif a été signé par le validateur (PR #8, aucun bloquant). Il n'a pas inventé de réplication absente.

## Pourquoi c'est un négatif utile, pas un échec

1. Le pipeline est sain et vérifié (37 tests verts, contrôles anti-expansion et null de permutation réels). Le négatif est méthodologiquement crédible, pas un artefact.
2. Le constat structurant est la **rareté des données**: il n'existe quasiment pas de données publiques de type 2 avec TCR apparié. Le couple D2 reposait sur une seule paire **cross-espèces** (Rahimi humain × helminthe souris), aucun second axe humain n'est ingérable publiquement (3 candidats évalués et bloqués, PR #6). C'est précisément ce qui motive une validation sur données privées dédiées.

## Nuance importante (ce que le négatif n'exclut pas)

On a testé la version "code physicochimique CDR3 universel, transférable cross-espèces". On n'a **pas** réfuté la version "biais germline V/J intra-espèce", qui montrait 9 enrichissements V/J marginaux intra-Rahimi. Un négatif sur le code physicochimique universel ne ferme pas la porte à un biais germline V/J intra-espèce. Les effets germline-TCR de type 2 paraissent contexte-spécifiques, ce qui motive une validation sur données propres.

## Suite

La méthode pourrait s'étendre à d'autres loci de récepteurs immuns ou à des jeux de données plus riches lorsqu'ils deviendront disponibles.

## Valeur ressource de ce dépôt

- Pipeline d'ingestion et d'harmonisation de scTCR CD4 type 2 (schéma gelé, `src/common/`, `src/ingestion/`), réutilisable.
- Recensement vérifié de la disponibilité publique des données scTCR type 2 (`configs/datasets/datasets.yaml`, `analyses/INTEGRATION.md`), dont les blocages d'accès documentés (EGA, dbGaP, dépôts introuvables).
- Méthode de test d'une signature TCR avec gate go/no-go durci, anti-expansion et null de permutation, transposable.

Ne pas rouvrir sans nouvelles données (notamment un second dataset type 2 humain avec TCR apparié, ou ImmGenT HDM souris une fois déposé).
