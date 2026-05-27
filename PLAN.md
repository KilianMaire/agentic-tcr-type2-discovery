# Plan de cadrage, découverte d'une empreinte TCR du programme CD4 de type 2

Statut: re-scopé en projet de découverte le 2026-05-27. Remplace la version "de-risking méthodologique" initiale. Auteur du cadrage: session Claude (assistant Kilian Maire).

## Changement de cap

Le projet vise désormais une découverte publiable, pas seulement la validation d'une pipeline. La méthode (B1, B2) est prête et mergée. On la met au service d'une thèse biologique testable.

## Thèse de découverte

Les réponses CD4 de type 2 (allergie) portent une empreinte TCR germline-biaisée et en partie indépendante de l'antigène, couplée à l'axe de différenciation Th2 (progéniteur TCF1+ vers effecteur), conservée entre l'asthme allergique humain et les modèles type 2 souris, et dans laquelle s'inscriraient des segments V/J candidats validables sur données privées (hors de ce repo public).

Pourquoi c'est neuf:
- La littérature TCR-maladie est presque toujours antigène-spécifique. Une signature TCR du programme fonctionnel Th2 découplée de l'antigène (Th2 vs Th1/Treg, partagée entre contextes) n'est pas établie.
- Relier cette signature à la hiérarchie de différenciation (résultat progéniteur TCF1+ d'ImmGenT, généralisé hors HDM) connecte sélection clonale et destin cellulaire en immunité type 2.
- Un cas particulier (allergène donné, segments candidats) devient l'illustration d'un principe général, ce qui élargit la portée tout en gardant l'allergie au centre.

## Questions de découverte

- D1. Existe-t-il une signature TCR (usage V/J, motifs CDR3, propriétés physicochimiques du CDR3) associée à l'état effecteur Th2, séparable de Th1/Treg, à l'intérieur d'un même dataset ?
- D2. Cette signature réplique-t-elle entre datasets type 2 indépendants (asthme allergique humain, helminthe souris, et la référence pan-maladie) ?
- D3. La signature ou les clones biaisés se concentrent-ils dans un état de différenciation (progéniteur TCF1+ vs effecteur terminal) ?
- D4. Des segments V/J candidats s'inscrivent-ils dans cette signature ? (validation sur données privées, hors de ce repo public.)

## Critère go / no-go (à trancher par le coordinateur)

Le papier découverte tient si la signature de type 2 (D1) **réplique sur au moins deux datasets type 2 indépendants** (D2) et **survit aux contrôles de confusion**: expansion clonale, restriction HLA, et déséquilibre antigénique. Sinon, le livrable reste une ressource plus un résultat négatif honnête, pas le papier visé. Ce critère est inscrit dans `analyses/INTEGRATION.md` et évalué à chaque merge.

## Données

Le moteur de découverte est la donnée à grande échelle, sous-exploitée jusqu'ici. Voir `configs/datasets/datasets.yaml`.

- Référence pan-maladie CD4 (huARdb v2, Zenodo 12741480, ~1.14M CD4 avec scTCR αβ apparié). Constat B1 du 2026-05-27, le dépôt n'a aucun compte brut (matrice intégrée log-norm, 3000 HVG), aucune condition asthme/allergie parmi les 68 études (cancer, auto-immun, infection, IBD), aucun label Th2 natif. Rôle reframé, c'est une **référence TCR CD4 à grande échelle** pour la convergence V/J et CDR3, pas un dataset type 2. Les CD4 Th2 ne s'y obtiennent que de novo sur GEX limité, donc caveat lourd. Ne compte pas comme un des datasets type 2 du go/no-go D2. Sert plutôt à tester l'indépendance antigénique de la signature.
- Asthme allergique humain (Rahimi 2025, BAL + brossage, 10x scRNA + TCR apparié). Contraste Th2 vs non-Th2 humain.
- Helminthe souris (Radtke 2022, GSE181342, whole-transcriptome + TCR). Réplication cross-espèces type 2. Déjà livré par B1.
- HDM humain (Seumois 2020, GSE146170, CD154, sans TCR). Ancre la signature d'état Th2 à l'allergène HDM réel. Déjà livré.
- Benchmark externe (cœliaque DQ2 Sollid, ou PR DRB1*04:01 Malmström/Kwok). Hors coeur allergie, sert de référence "voici un biais germline×MHC-II établi". Optionnel.
- En attente: HDM souris ImmGenT (non déposé), canf_human (inaccessible publiquement).

## Chantiers (re-cadrés)

| Chantier | Branche | Mission re-cadrée |
|---|---|---|
| B1 ingestion | `feat/data-ingestion` | ajouter pan-maladie + Rahimi au schéma, résoudre accessions, QC |
| B2 signature TCR type 2 | `feat/germline-convergence` | D1 et D2, signature V/J + CDR3 Th2 vs Th1/Treg, réplication inter-datasets, contrôles |
| B3 axe de différenciation | `feat/state-tcr-bridge` | D3, signature et clones biaisés vs progéniteur TCF1+ / effecteur, principalement intra-souris |
| B4 benchmark externe | `feat/hla-imputation` | repositionné, biais germline×MHC-II sur cœliaque/PR comme point de comparaison, plus reco de design pour une cohorte familiale planifiée |

Coordination sur `main`. Protocole anti-collision dans `docs/COLLABORATION.md`. Contrat de données gelé dans `docs/SCHEMA.md` et `src/common/`.

## Validation hors repo (ce qui rend le tout publiable)

Découverte sur données publiques (D1 à D3) **plus** validation sur des données privées (scTCR existant, puis une cohorte familiale planifiée), qui ne vivent pas dans ce repo public. C'est l'étape qui élève le travail de méta-analyse à découverte validée.

## Risques assumés

- Une signature TCR de type 2 peut ne pas répliquer (batch, expansion, HLA, antigène). D'où le go/no-go explicite.
- La spécificité allergène réelle côté humain reposera surtout sur des données privées, le public étant pauvre en scTCR allergène-spécifique.
- Orthologie V souris↔humain fragile (beaucoup de gènes V de souris sans équivalent humain 1:1), donc la signature inter-espèces s'appuie d'abord sur le CDR3 et les propriétés physicochimiques, pas sur l'identité du gène V.
- ImmGenT est un jeu de données public pertinent pour le germline type 2 souris, non encore déposé à ce jour.

## Environnement

Python 3.12 requis (scirpy/scanpy cassent sur 3.9). Données publiques uniquement, aucune donnée privée dans ce repo.
