# Signature TCR du programme CD4 de type 2, verdict sur D1 et D2

Chantier B2. Branche `feat/germline-convergence`. Statut au 2026-05-27 (re-scope découverte).

Questions traitées ici (PLAN.md):
* D1. À l'intérieur d'un même dataset, existe-t-il une signature TCR (usage V/J,
  motifs CDR3, propriétés physicochimiques du CDR3) associée à l'état effecteur Th2,
  séparable de Th1/Treg ?
* D2. Cette signature réplique-t-elle entre datasets type 2 indépendants (asthme
  humain Rahimi, helminthe souris, sous-ensemble type 2 de la référence pan-maladie) ?

Critère go/no-go du projet, la signature doit répliquer sur au moins deux datasets
type 2 indépendants (D2) et survivre aux contrôles (expansion clonale, restriction
HLA, déséquilibre antigénique). Une signature qui disparaît après contrôle n'est pas
retenue.

## Ce que cette analyse peut et ne peut pas trancher

C'est une machine à hypothèses, pas une preuve. Deux choix de méthode encadrent
toute conclusion, ils sont assumés.

1. Le CDR3 prime sur le gène V. Le pont germline souris vers humain est fragile,
   la majorité des gènes V n'ont pas d'orthologue 1:1 (voir `ortholog_map.py` pour
   des exemples documentés). La signature de type 2
   et sa réplication s'appuient donc d'abord sur les propriétés physicochimiques du
   CDR3 et sur les motifs, qui se calculent à l'identique dans les deux espèces.
   L'usage V/J est rapporté en complément, jamais comme socle de la réplication
   inter-espèces.
2. Pas de pool inter-dataset. Plateformes, chimies et définitions de spécificité
   diffèrent. Chaque test (physicochimie, usage, motifs, classifieur) est calculé
   dataset par dataset, correction BH au sein du dataset. La réplication D2 se
   mesure par concordance entre analyses séparées et par transfert d'un classifieur
   d'un dataset à l'autre, jamais par un test poolé.

Le label d'état Th2 / Th1 / Treg est un proxy transcriptionnel, pas une vérité
terrain. Il est produit par `state.py` (scoring de modules de marqueurs canoniques,
ou export d'état de B3 s'il est déposé dans `data/processed/<id>/state_labels.csv`).
Le transfert de label entre espèces et plateformes est lui aussi fragile, c'est une
limite supplémentaire de D1/D2.

## Construction de la preuve

Le contraste D1 est binaire, Th2 vs reste (Th1 + Treg). Pour chaque dataset:

* Physicochimie du CDR3 (`d1_physchem.csv`), Mann-Whitney Th2 vs reste par feature
  (longueur, charge nette, hydrophobicité, fractions aromatique/petits/basiques/
  acides), effet = AUC, correction BH.
* Usage V/J (`d1_usage_state.csv`), enrichissement Fisher par gène sur le contraste
  d'état (complément, pas socle).
* Motifs CDR3 (`d1_motif_state.csv`), k-mers enrichis côté Th2 (Fisher + BH),
  hypothèse-generating (pas de référence HLA-restreinte, voir `convergence.py`).
* Force intégrative (`d1_classifier.csv`), classifieur logistique Th2 vs reste sur
  les seules features physicochimiques, AUROC en validation croisée groupée par
  donneur (aucun donneur partagé entre train et test, pour ne pas fuiter par les
  clones d'un même individu), p par permutation des labels.

Contrôles, le classifieur est recalculé sous chaque condition:
* Expansion clonale (`d1_classifier_clone_collapsed.csv`), une cellule par
  clonotype. Une signature portée seulement par quelques clones expandus ne survit
  pas à ce collapse.
* Déséquilibre antigénique (`d1_classifier_bystander.csv`), restriction aux cellules
  bystander.
* Restriction HLA (`d1_hla_composition.csv`), composition d'état par allèle HLA-DR
  sur les datasets humains typés, pour vérifier que la séparation n'est pas portée
  par un seul allèle. Non applicable à la souris.

D2 (réplication):
* Concordance de direction d'effet physicochimique entre paires de datasets
  (`d2_effect_concordance.csv`, Spearman et accord de signe).
* Motifs Th2 partagés entre datasets (`d2_shared_state_motifs.csv`).
* Transfert de classifieur (`d2_cross_dataset_transfer.csv`), AUROC train-sur-A /
  test-sur-B sur les features physicochimiques. C'est la preuve de réplication la
  plus forte et elle est sans orthologie.

## Cadre de décision (à appliquer sur données réelles B1)

On conclura que la signature type 2 réplique (go) si, sur au moins deux datasets
type 2 indépendants:
* le transfert de classifieur inter-dataset est significatif contre un null de
  permutation (labels d'état rebattus à l'intérieur de chaque dataset), p < 0.05,
* ET la signature survit aux contrôles sur au moins deux datasets, c'est-à-dire que
  le classifieur intra-dataset reste significatif (p de permutation propre < 0.05)
  après collapse clonal (une cellule par clonotype), et en restriction bystander
  quand celle-ci est testable.

Le champ `D2.replicates` de `run_summary.json` matérialise ce verdict automatiquement
(>= 2 datasets type 2, `transfer_null_pvalue` < 0.05, et `n_surviving_controls` >= 2).
Aucun seuil d'AUROC n'est codé en dur, tout passe par un null empirique. Construit
ainsi, `replicates=true` est impossible sur du bruit (le transfert n'est pas
significatif) comme sur un artefact purement clonal (le collapse fait échouer la
survie). La concordance de direction d'effet, les motifs Th2 partagés et la
composition HLA par allèle sont rapportés en complément mais n'entrent pas dans le
gate (l'accord de signe a été mesuré non discriminant, autour de 0.93 sur du bruit).

Sinon (no-go), le livrable reste une ressource plus un résultat négatif honnête.

Positionnement des segments d'intérêt. `biased_clonotypes.csv` (export consommé
par B3) liste les clonotypes portant un V enrichi côté Th2 ou un segment d'intérêt
fourni par l'utilisateur. La question de savoir si ces clones s'inscrivent dans la
signature de type 2 se lira en croisant cet export avec D1/D2, puis se tranchera
sur des données privées hors repo (D4).

## Run de validation sur fixtures (synthétique, sanity uniquement)

Lancé via `python -m src.germline.pipeline --source fixture`. Les fixtures sont des
AnnData aléatoires, sans marqueur d'état réel ni CDR3 porteur de sens. `state.py`
bascule donc sur un pseudo-clustering déterministe explicitement étiqueté bruit
(`state_source = fixture_pseudocluster_noise`). Aucun chiffre ci-dessous n'a de sens
biologique, ils prouvent seulement que la pipeline tourne de bout en bout et se
comporte comme attendu sur du bruit.

* État, 800 cellules réparties en th2/th1/treg par pseudo-clustering (bruit assumé).
* D1, AUROC autour de 0.5 sur tous les datasets, zéro feature physicochimique,
  zéro gène et zéro motif significatifs (q < 0.1). Comportement correct sur du bruit,
  la pipeline n'invente pas de signal.
* D2, `replicates = false`, transfert moyen autour de 0.5, `transfer_null_pvalue`
  non significatif et zéro dataset survivant aux contrôles. Les deux garde-fous
  rejettent le bruit. Correct.

La logique D1/D2 est validée séparément sur signal planté (tests unitaires), où elle
détecte bien une séparation physicochimique réelle, voit le classifieur monter au
dessus de 0.8, voit le transfert inter-dataset répliquer, et surtout voit une
"séparation" purement portée par un clone expandu disparaître après collapse clonal
(c'est le rôle du contrôle). Voir `src/germline/tests/test_signature.py` et
`test_replication.py`.

## Run D2 réel, asthme humain Rahimi x helminthe souris (2026-05-27)

Premier verdict sur données réelles, `--source processed` sur deux datasets type 2
indépendants et cross-espèces, le cas fragile par construction:
`asthma_airway_rahimi` (humain, GSE297584, 18021 cellules TCR appariées, 6 donneurs)
et `helminth_mouse` (Radtke, souris, 4878 cellules TCR appariées, 2 donneurs).
État dérivé par marqueurs sur le transcriptome entier (source `markers`),
composition équilibrée (th2 7155, th1 8887, treg 6856 sur l'union).

Verdict, **`replicates = false`**. La signature ne réplique pas, et plus en amont,
elle ne sépare déjà pas Th2 du reste à l'intérieur de chaque dataset.

D1 (intra-dataset):
* Classifieur physicochimique Th2 vs reste, AUROC 0.496 (Rahimi, p de permutation
  0.68) et 0.496 (helminthe, p 0.66). Au niveau du hasard, non significatif. Après
  collapse clonal, 0.507 / 0.507. La physicochimie du CDR3 ne distingue pas l'état.
* Signaux marginaux intra-dataset, réels mais faibles, sans portée intégrative:
  deux features physicochimiques tout juste significatives chez Rahimi (frac_acidic
  q 0.015, frac_basic q 0.078) avec des tailles d'effet négligeables (AUC 0.515 et
  0.511), aucune chez l'helminthe; quelques enrichissements d'usage V/J (9 gènes
  q<0.1, basés sur l'identité du V donc hors socle cross-espèces); 25 motifs CDR3
  enrichis côté Th2 chez Rahimi seulement.

D2 (réplication):
* Transfert de classifieur, AUROC 0.490 (train Rahimi, test helminthe) et 0.487
  (sens inverse), `transfer_null_pvalue = 0.985` sur 200 permutations. Aucun transfert.
* Concordance de direction d'effet physicochimique, Spearman 0.036, accord de signe
  0.57 (niveau du hasard sur 7 features).
* Motifs Th2 partagés entre les deux datasets, 0 (les 25 motifs de Rahimi ne se
  retrouvent pas chez l'helminthe).
* Survie aux contrôles, `n_surviving_controls = 0` (le classifieur brut n'étant pas
  significatif, aucun dataset ne survit, indépendamment du collapse).

Conclusion, no-go pour cette paire. Sur l'asthme humain Rahimi et l'helminthe souris,
on ne détecte pas de signature TCR physicochimique de l'état Th2, indépendante de
l'orthologie, qui réplique entre les deux. Le résultat est un négatif honnête, pas
une preuve d'absence universelle (voir caveats).

Caveats spécifiques à ce run, à lire avec le verdict:
* Label d'état, le run principal ci-dessus dérive Th2 par scoring de marqueurs. La
  sensibilité au label natif gold-standard est tranchée juste après, le no-go y est
  robuste.
* `specificity = unknown` sur les deux datasets, le contrôle déséquilibre antigénique
  (bystander) n'est donc testable sur aucun des deux. La survie ne reposait que sur le
  collapse clonal. Ici c'est sans conséquence, le signal brut étant déjà nul.
* `hla_dr` vide sur les deux, contrôle de restriction HLA non applicable (relève de B4).
* Helminthe à 2 donneurs seulement, validation croisée groupée à 2 plis, faible. Mais
  le résultat est si clairement nul (AUROC 0.496) que la structure par donneur n'est
  pas le facteur limitant.
* Comparaison cross-espèces, le cas le plus fragile. Un négatif ici n'exclut pas une
  signature au sein d'une même espèce (ex deux datasets type 2 humains), à tester dès
  qu'un second dataset humain avec TCR sera disponible (pan-maladie, sous-ensemble
  type 2).

## Sensibilité au label d'état, marqueurs vs annotation native (2026-05-27)

Avant de figer le no-go, on a refait D1/D2 avec le label d'état Th2 gold-standard,
l'annotation publiée des auteurs de Rahimi (cluster `6. CD4T : IL13, IL17RB`, mappé
Th2; `1. CD4T : IFNG, CXCR6` Th1; `5. CD4T : FOXP3, IL2RA` Treg), l'helminthe gardant
le scoring de marqueurs faute d'annotation native exploitable. Reproductible via
`python -m src.germline.sensitivity_state --source processed --datasets asthma_airway_rahimi helminth_mouse`.

Contrôles non exercés sur ce couple, les deux datasets sont `specificity = unknown`
(bystander non testable) et `hla_dr` vide (HLA non applicable). Seul le collapse clonal
est actif. Mesures côte à côte (n_perm = 200):

| Métrique | markers | native (Rahimi) |
|---|---|---|
| Th2 Rahimi (n cellules) | scoring, contraste large | 144 (cluster natif IL13/IL17RB) |
| AUROC D1 Rahimi, brut (p) | 0.496 (0.68) | 0.516 (0.30) |
| AUROC D1 Rahimi, collapse (p) | 0.507 (0.19) | 0.520 (0.30) |
| AUROC D1 helminthe, brut (p) | 0.496 (0.66) | 0.496 (0.63) |
| physchem / usage / motifs sig (q<0.1) | 2 / 9 / 88 | 3 / 3 / 47 |
| `transfer_null_pvalue` | 0.985 | 0.597 |
| `n_surviving_controls` | 0 | 0 |
| motifs Th2 partagés (>= 2 datasets) | 0 | 0 |
| **`replicates`** | **false** | **false** |

Lecture, avec le label gold-standard, D1 chez Rahimi monte à peine (AUROC 0.516) et
reste non significatif (p 0.30), aucun dataset ne survit aux contrôles, le transfert
reste nul (p 0.60), aucun motif partagé. **Le no-go est robuste à la définition de
l'état**, ce n'est pas un artefact du proxy par marqueurs. C'est l'issue "signal
toujours nul avec le label gold-standard" prévue par la coordination, le verdict peut
être figé et routé au validateur.

## Verdict provisoire

* D1, tranché sur les deux datasets disponibles, négatif sous les deux définitions
  d'état (marqueurs et annotation native gold-standard de Rahimi), la physicochimie du
  CDR3 ne sépare pas Th2 de Th1/Treg (AUROC 0.50 à 0.52, non significatif). Quelques
  associations marginales d'usage et de motifs existent mais ne forment pas de
  signature séparable.
* D2, tranché sur la paire Rahimi x helminthe, `replicates = false` sous les deux
  définitions. Pas de réplication cross-espèces d'une signature physicochimique
  d'état. À ré-évaluer sur une paire intra-espèce humaine (pan-maladie, sous-ensemble
  type 2) dès qu'un second dataset humain avec TCR sera disponible.

Position de méthode arrêtée et stable, le CDR3 et la physicochimie portent la
réplication inter-espèces, l'usage V reste un complément, et toute signature doit
survivre aux contrôles pour être retenue. Le gate a fonctionné comme prévu, il n'a pas
déclaré de réplication là où il n'y a pas de signal.

## Limites de méthode assumées

* Label d'état = proxy transcriptionnel, transfert de signature cross-espèces et
  cross-plateforme fragile.
* Orthologie V souris vers humain non résolue pour de nombreux segments,
  d'où le primat du CDR3.
* Effets de batch inter-datasets, jamais de test poolé.
* Motifs k-mer = approximation locale de GLIPH, sans répertoire de référence
  HLA-restreint, sur-appellent sur séquences peu contraintes, à traiter comme
  candidats. tcrdist3 utilisé s'il est importable, sinon Levenshtein normalisé
  (l'environnement actuel, Python 3.9, utilise le fallback).
* La restriction HLA n'est qu'esquissée ici (composition par allèle), le pont
  HLA-restreint complet relève du chantier B4.

## Environnement

Les runs sur données réelles (`--source processed`) tournent sous Python 3.12
(exigence PLAN.md, scanpy/scirpy cassent sur 3.9, et les `.h5ad` livrés par B1, écrits
par une anndata récente, demandent anndata >= 0.11 pour la relecture). Le verdict réel
et la sensibilité ci-dessus ont été produits sous Python 3.12 (anndata 0.12, scanpy
1.12, scikit-learn 1.8). Le run principal et le bras `markers` de la sensibilité
donnent des chiffres identiques, la reproduction est confirmée.

## Reproduire

```
python tests/fixtures/make_fixtures.py
python -m src.germline.pipeline --source fixture     # sanity (bruit)
python -m src.germline.pipeline --source processed   # verdict réel (Python 3.12)
python -m src.germline.sensitivity_state --source processed \
    --datasets asthma_airway_rahimi helminth_mouse    # sensibilité au label d'état
python -m pytest src/germline/tests/ -q
```

Sorties dans `analyses/germline/tables/` (CSV) et `analyses/germline/figures/` (PNG),
toutes gitignored (régénérables, synthétiques sur fixtures). On ne commite pas les
tables issues des fixtures comme si elles étaient des résultats réels.
