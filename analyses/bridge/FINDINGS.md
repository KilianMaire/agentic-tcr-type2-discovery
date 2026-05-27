# Axe de différenciation et empreinte TCR, verdict sur D3

Chantier B3. Branche `feat/state-tcr-bridge`. Statut au 2026-05-27.

Question D3 (PLAN.md). La signature TCR de type 2 et les clones biaisés se
concentrent-ils dans un état de différenciation, progéniteur TCF1+ vs effecteur
terminal ?

## Méthode

1. Signatures d'état CD4 le long de l'axe type 2 (`signatures.py`): progéniteur
   TCF1+ (TCF7, LEF1, SELL, CCR7, IL7R, BACH2, SLAMF6), Tfh-like (CXCR5, BCL6,
   PDCD1, TOX2, IL21), effecteur Th2 (GATA3, IL4, IL5, IL13, IL1RL1, CCR8,
   HPGDS), Treg (FOXP3, IL2RA, IKZF2, CTLA4). Le module Th2 humain est raffiné
   par les gènes sur-exprimés dans le cluster TH2 natif de Seumois (ancrage HDM).
   Les symboles sont traduits en souris par capitalisation (pont volontairement
   simple, limite portée plus bas).
2. Scoring `scanpy.score_genes`, standardisation par module, label d'état =
   argmax, et axe de différenciation continu `diff_axis` = score effecteur Th2
   moins score progéniteur (`state_scoring.py`).
3. Deux définitions d'état, rapportées côte à côte:
   * `marker_score`, le scoring ci-dessus, disponible sur tous les datasets.
   * `native_annotation`, le label gold-standard du papier quand il existe. Pour
     Rahimi, `obs["annotation_native"]`, cluster `6. CD4T : IL13, IL17RB` = Th2,
     `2. CD4T : KLF2, SELL` = progéniteur, `5. FOXP3` = Treg, le reste = other.
     helminth_mouse n'a pas de label natif, seul le scoring y est possible.
4. Croisement état x TCR (`crossing.py`), trois tests, tous par permutation:
   * clonalité, axe des cellules de clones expandus (taille >= 2) vs singletons,
   * biais germline, axe des cellules biaisées vs le reste,
   * réservoir, fraction des clonotypes expandus enjambant progéniteur ET
     effecteur, comparée à un null de rebattage des labels d'état (contrôle clé:
     un gros clonotype touche plusieurs états par hasard).

Support primaire INTRA-souris helminth_mouse (whole-transcriptome + TCR), pour
éviter le transfert cross-espèces fragile. Extension humaine Rahimi. Seumois
(sans TCR) sert seulement à dériver la signature Th2 humaine. pandisease est
écarté du coeur D3 (recadré en référence TCR, sans condition ni label type 2,
matrice 3000 HVG).

## Définition du biais (dépendance B2)

`analyses/germline/biased_clonotypes.csv` n'est pas encore livré par B2. Le
croisement biais x état tourne donc sur un FALLBACK (`bias_source =
fallback_majority_v`), le ou les TRBV majoritaires du dataset. Ce n'est PAS le
biais germline-Th2 de B2, il sert uniquement à valider la mécanique. Toute
lecture du test biais x état attend l'export réel de B2. La pipeline le
consommera automatiquement dès qu'il existe (colonnes tolérées: clonotype et/ou
gène V, filtrage optionnel par `dataset`).

## Résultats (source = processed, n_perm = 2000)

Métriques par (définition, dataset). delta_median > 0 = décalage vers le pôle
effecteur. reservoir_p teste le pont progéniteur<->effecteur contre le hasard.

| définition | dataset | clonalité delta | clonalité p | réservoir frac (null) | réservoir p | associé |
|---|---|---|---|---|---|---|
| marker_score | helminth_mouse (souris) | +0.155 | 0.0005 | 0.477 (0.412) | 0.0005 | OUI |
| marker_score | asthma_airway_rahimi (humain) | +0.625 | 0.0005 | 0.321 (0.419) | 1.00 | non |
| native_annotation | asthma_airway_rahimi (humain) | 0.000 | 1.00 | 0.003 (0.025) | 1.00 | non |

Critère d'association: décalage clonalité significatif (p < 0.05) ET réservoir
au dessus du null (p < 0.05). Le réservoir est le test exigeant, un simple
décalage peut n'être que l'expansion attendue d'effecteurs.

## Verdict D3

D3 n'est PAS robuste. Détail honnête:

* Le seul endroit où la signature de réservoir tient (clones expandus enjambant
  progéniteur et effecteur au-delà du hasard) est helminth_mouse, en souris, sous
  scoring de marqueurs. Là, l'association est nette (clonalité p 0.0005, réservoir
  0.477 vs null 0.412, p 0.0005).
* Chez l'humain (Rahimi), le décalage des clones expandus vers le pôle effecteur
  est fort sous marqueurs (delta +0.625, p 0.0005), MAIS le réservoir ne survit
  pas (pont à 0.321 contre un null à 0.419, p 1.00). Le décalage n'est donc que
  de l'expansion d'effecteurs, pas une structure de réservoir.
* Surtout, sous le label Th2 gold-standard de Rahimi, toute association disparaît
  (clonalité p 1.00, réservoir p 1.00). Le cluster Th2 natif ne fait que 193
  cellules sur 26264, et les clones expandus n'y sont ni enrichis ni en pont.
  Le signal humain sous marqueurs était porté par un pôle effecteur défini par le
  scoring (7370 cellules), bien plus large que le Th2 réel.

Conclusion. Il existe en souris une trace de réservoir progéniteur<->effecteur le
long de l'axe type 2, cohérente avec le concept TCF1+ d'ImmGenT généralisé hors
HDM. Mais elle ne réplique pas chez l'humain, et elle dépend de la définition
d'état: elle s'effondre dès qu'on remplace le scoring de marqueurs par le label
Th2 gold-standard. En l'état, D3 est un résultat souris non répliqué, pas une
empreinte d'état conservée. À réévaluer si un second dataset type 2 humain avec
TCR et un label d'état fiable devient disponible (Rahimi seul ne suffit pas, et
canf_human / pan-maladie ne conviennent pas, voir B1).

## Contrôles non exercés (limite de données)

bystander et HLA ne sont PAS exercés sur les deux datasets D3. helminth_mouse et
asthma_airway_rahimi sont tous deux `specificity = unknown` et `hla_dr` vide. On
ne peut donc ni restreindre aux bystander (déséquilibre antigénique) ni vérifier
qu'un allèle HLA-DR ne porte pas la séparation. Ces contrôles restent ouverts,
ils sont matérialisés dans `run_summary.json` (`controls_not_exercised`).

## Source unique d'état (interface vers B2)

Export `analyses/bridge/state_labels/<id>.csv` (versionné), colonnes `state`
(définition de référence), `diff_axis`, `state_marker`, `state_native` si
disponible, `reference_definition`. Politique de référence: label natif
gold-standard d'abord (Rahimi -> native_annotation), scoring de marqueurs en repli
(helminth_mouse -> score_genes, faute de label natif).

Point de coordination à trancher par le coordinateur avant que B2 consomme cet
export comme source unique:

* La divergence marqueurs vs natif est forte et conséquente. Sur Rahimi, le Th2
  natif est 193 cellules contre 7370 en scoring. Si B2 refait sa sensibilité D1
  sur le label natif via cet export, son contraste Th2 humain reposera sur 193
  cellules, ce qui effondrera probablement aussi D1 chez l'humain, cohérent avec
  ce qu'on voit ici.
* Le vocabulaire d'état de B3 est orienté axe de différenciation
  (progenitor / tfh / th2_effector / treg / other), pas le contraste Th2 / Th1 /
  Treg de B2 (le cluster Th1 IFNG de Rahimi tombe en `other` ici). Une source
  d'état réellement unique demande un vocabulaire commun ratifié. À aligner avant
  que B2 s'y branche, sinon on garde deux définitions distinctes assumées.

## Limites de méthode assumées

* Label d'état = proxy, et le résultat est sensible à sa définition (démontré
  ici). Le label natif est gold-standard mais rare (193 Th2 chez Rahimi).
* Signatures cross-espèces par capitalisation, pont fragile, l'axe ne repose
  jamais sur l'identité d'un gène V (cohérent avec le primat CDR3 de B2).
* Biais germline en fallback (V majoritaire), pas l'export réel de B2.
* Réservoir mesuré contre un null de rebattage d'état à tailles de clonotypes
  fixées, ce qui le protège de l'artefact de taille, mais reste tributaire de la
  qualité des labels d'état.
* bystander et HLA non exerçables sur les données disponibles.

## Reproduire

```
python tests/fixtures/make_fixtures.py
python -m src.bridge.pipeline --source fixture      # sanity (bruit, états en mode pseudocluster)
python -m src.bridge.pipeline --source processed    # verdict réel (données B1)
python -m pytest src/bridge/tests/ -q
```

Sorties dans `analyses/bridge/tables/` (CSV par cellule) et
`analyses/bridge/figures/` (PNG), gitignored. `run_summary.json` (gitignored)
porte toutes les métriques. `analyses/bridge/state_labels/` est versionné, c'est
l'interface d'état vers B2.
