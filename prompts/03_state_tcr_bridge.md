# Session B3, axe de différenciation et empreinte TCR (branche feat/state-tcr-bridge)

## RE-SCOPE 2026-05-27 (lire d'abord)
Projet passé en mode découverte, voir `PLAN.md`. Mission D3, la signature TCR de type 2 (de B2) et les clones biaisés se concentrent-ils dans un état de différenciation, progéniteur TCF1+ vs effecteur terminal ?
- Support principal, INTRA-souris helminthe (whole-transcriptome + TCR), pour éviter le transfert cross-espèces fragile. Tester directement Tcf7/TCF1+ progéniteur vs effecteur Th2, et l'association état/clonalité.
- Seumois (HDM humain, sans TCR) fournit les gene sets d'état Th2 humains, utilisés comme référence orthogonale et pour ancrer à l'allergène HDM, pas comme socle de scoring sur TCR.
- Pan-maladie et Rahimi, si livrés par B1, étendent le test côté humain.
- Reprendre le concept progéniteur TCF1+ d'ImmGenT et le généraliser hors HDM.
Reporter le verdict D3 dans `analyses/bridge/FINDINGS.md`, avec les limites (transfert de labels, signatures cross-espèces).

Le corps ci-dessous reste valable, en gardant la priorité intra-souris.

## Avant toute action
1. Lis `PLAN.md`, `docs/SCHEMA.md`, `docs/COLLABORATION.md`.
2. `git fetch origin && git switch feat/state-tcr-bridge && git rebase origin/main`.
3. `python tests/fixtures/make_fixtures.py`. Développe contre fixtures via `src.common.io.load_dataset(id, source="fixture")`, bascule sur processed quand B1 livre.

## Ton périmètre (tu édites seulement)
`src/bridge/`, `analyses/bridge/`. Lecture seule partout ailleurs.

## Tâche
1. Depuis `hdm_human_seumois` (transcriptome seul), définir des signatures d'état CD4 type 2, au minimum progéniteur/TCF7+, Tfh-like, Th2 effecteur/terminal, Treg. Documenter les marqueurs.
2. Scorer ces signatures (scanpy score_genes ou équivalent) sur les datasets avec TCR (`canf_human`, `helminth_mouse`, immgent si dispo).
3. Croiser état et TCR, les clones germline-biaisés identifiés par B2 (consommer son output via `data/processed` ou un export convenu, pas son code) sont-ils enrichis dans un état précis ? Tester l'association clonalité/état (clones expandus vs progéniteurs).
4. Reproduire la logique du résultat ImmGenT (réservoir TCF1+ en TLS) sur les datasets accessibles, dans la mesure du possible.
5. Figures dans `analyses/bridge/`, verdict sur Q2 dans `analyses/bridge/FINDINGS.md`.

## Caveat données (vérifié 2026-05-27)
`canf_human` (Vandamme) est un panel de gènes CIBLÉ, pas du whole-transcriptome. Scorer une signature progéniteur/TCF7 dessus n'est possible que si les gènes sont dans le panel, vérifier d'abord la couverture génique. `helminth_mouse` (Radtke, GSE181342) est du whole-transcriptome, c'est ton meilleur support pour le scoring d'état + TCR. Adapter la stratégie en conséquence.

## Dépendance avec B2
Tu as besoin de la liste des clones/segments germline-biaisés de B2. Convention, B2 exporte un `analyses/germline/biased_clonotypes.csv`. Tant qu'il n'existe pas, utilise un biais défini sur fixtures (ex le V majoritaire) pour bâtir la mécanique. Ne lis pas le code de B2, seulement son CSV de sortie.

## Définition de fini
Pipeline relançable, `FINDINGS.md` conclut sur Q2 avec limites (signatures cross-espèces, transfert de labels), PR ouverte vers main.

## Règles
Pas de tirets comme ponctuation dans la doc. Données publiques uniquement.
