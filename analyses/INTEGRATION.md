# Intégration des chantiers, verdicts D1 à D4

Tenu par la session coordinateur (`main`). Agrège les livrables des quatre chantiers au fur et à mesure des merges et inscrit, à chaque merge, l'évaluation du critère go/no-go (cf. `PLAN.md`). Tant qu'un chantier n'est pas mergé, sa ligne reste "en attente".

Statut global au 2026-05-27. Re-scope découverte appliqué, verdicts réalignés Q1/Q2/Q3 vers D1/D2/D3/D4. B1 a livré le périmètre données du re-scope (PR #5 mergée, Rahimi + pan-maladie ingérés). B2 mergé (PR #1 cadre, puis PR #3 D1/D2 sur état Th2). PR #3 mergée après les 3 corrections demandées: scikit-learn déclaré, flag `D2.replicates` durci (transfert significatif contre un null de permutation ET survie aux contrôles sur >= 2 datasets, `sign_agreement` sorti du gate), docstring HLA aligné. Run D2 réel + sensibilité au label natif (PR #8 mergée, 37 tests verts): **NO-GO DÉFINITIF** (`replicates=false` sous les deux définitions d'état, signal nul dès D1). Verdict signé par le validateur le 2026-05-27 (gate ouvert, aucun bloquant): les 4 points gatés sont verts (transfer_null_pvalue et survie aux contrôles réellement calculés sans NaN/skip, bystander+HLA déclarés non exercés, label Th2 = cluster natif `annotation_native`, conclusion cross-espèces fondée sur le CDR3 pas l'usage V), négatif jugé honnête et robuste au choix d'état. B3 mergé (PR #7), D3 non robuste, cohérent. B4 non démarré et désormais optionnel (cf. plus bas). Contrat (`src/common/`, `docs/SCHEMA.md`) gelé, consommé en lecture seule, conformité vérifiée (fixtures et données réelles via `validate_obs`).

**Tournant 2026-05-27: D2 devient testable.** Avec Rahimi (humain) et helminth_mouse (souris), deux datasets type 2 indépendants à TCR apparié existent enfin. Le go/no-go passe de "bloqué par les données" à "testable, en attente du run réel B2 sur `--source processed`". Le flag `D2.replicates` a été durci et vérifié (PR #3 mergée, audit validateur), il ne reste qu'à produire le verdict réel.

## État des chantiers

| Chantier | Branche | Mission re-cadrée | Statut | PR |
|---|---|---|---|---|
| B1 ingestion | `feat/data-ingestion` | ajouter pan-maladie + Rahimi, résoudre accessions, QC | mergé, Rahimi (GSE297584) + pan-maladie (huARdb v2) livrés | #2, #5 |
| B2 signature TCR type 2 | `feat/germline-convergence` | D1 et D2, signature V/J + CDR3 Th2 vs Th1/Treg, réplication, contrôles | mergé #1; PR #3 ouverte, tenue (3 corrections) | #1, #3 |
| B3 axe de différenciation | `feat/state-tcr-bridge` | D3, signature/clones biaisés vs progéniteur TCF1+ / effecteur | mergé (PR #7), D3 non robuste | #7 |
| B4 benchmark externe | `feat/hla-imputation` | biais germline×MHC-II sur cœliaque/PR, reco de design pour une cohorte familiale planifiée | en attente | |

## Critère go / no-go (évalué à chaque merge)

Le papier découverte tient si la signature de type 2 (D1) réplique sur **>= 2 datasets type 2 indépendants** (D2) et **survit aux contrôles**: expansion clonale, restriction HLA, déséquilibre antigénique.

Évaluation au 2026-05-27 (run réel B2 + sensibilité, **signé validateur, définitif**): **NO-GO, `replicates=false`, robuste.** Run `--source processed` sur `asthma_airway_rahimi` (humain, 18021 cellules TCR appariées, 6 donneurs) × `helminth_mouse` (souris, 4878 cellules, 2 donneurs). Chiffres (label marqueurs): `transfer_auroc_obs=0.489`, `transfer_null_pvalue=0.985` (200 perm), `n_surviving_controls=0`, `n_motifs_shared_ge2_datasets=0`. Le signal est nul **dès D1** (AUROC physicochimique Th2 vs reste ~0.49, p>0.6, sur les deux datasets, et après collapse clonal), donc D2 n'a rien à répliquer.

**Sensibilité au label d'état tranchée, no-go robuste.** B2 a refait D1/D2 avec le cluster Th2 natif gold-standard de Rahimi (CD4T IL13/IL17RB, `annotation_native`). Issue identique: D1 Rahimi monte à peine (AUROC 0.496 → 0.516, p=0.30, non significatif), helminthe inchangé (0.496), `transfer_null_pvalue=0.597`, `n_surviving_controls=0`, 0 motif partagé, `replicates=false` sous les deux définitions d'état. Le no-go n'est pas un artefact du proxy par marqueurs. B3 corrobore en aval (cf. D3): sous le label natif, le cluster Th2 réel de Rahimi ne fait que ~190 cellules et tout signal d'axe humain s'effondre, le décalage marqueurs n'était que de l'expansion d'effecteurs.

**Lecture consolidée.** Sur les données publiques disponibles, la thèse d'une empreinte TCR du programme Th2 (signature physicochimique/CDR3 séparable et répliquée) **ne tient pas**. C'est un négatif honnête, robuste au choix du label, pas une preuve d'absence universelle (cf. réserves: cross-espèces, aucune paire humaine, contrôles antigène/HLA non exercés). Conformément à `PLAN.md`, le livrable bascule sur le mode ressource + résultat négatif documenté. La validation finale reste D4 sur données privées, hors de ce repo. Verdict figé après signature du validateur (gate ouvert, aucun bloquant, 2026-05-27).

Réserves à porter au verdict:
1. C'est une réplication **cross-espèces** (humain×souris), le cas fragile. Elle doit s'appuyer sur le CDR3 et les propriétés physicochimiques, pas sur l'identité du gène V (beaucoup de gènes V de souris n'ont pas d'orthologue humain 1:1). Aucun second dataset type 2 humain n'est ingérable sur données publiques (3 candidats bloqués, PR #6), un tel axe renforcerait fortement le verdict mais n'est pas disponible.
2. Le flag machine `D2.replicates` est durci et vérifié (PR #3 mergée): gate = `>= 2 datasets type 2` ET `transfer_null_pvalue < 0.05` (null de permutation) ET survie aux contrôles sur `>= 2` datasets, `sign_agreement` retiré du gate. Confirmé par audit validateur, `replicates=true` impossible sur bruit ou artefact clonal. Ce point n'est plus une réserve.
3. **Contrôles partiellement non exercés.** `specificity=unknown` sur **les deux** datasets (pas seulement Rahimi), donc le contrôle bystander (déséquilibre antigénique) n'est testable sur aucun et `controls_survival` le saute silencieusement. `hla_dr` vide sur les deux, donc le contrôle HLA est non applicable (relève de B4). Sur le couple D2 réel, la survie ne reposait que sur brut + collapse clonal. Sans conséquence sur ce run, le signal brut étant déjà nul, mais à afficher explicitement: dire "survit aux contrôles" surévaluerait, deux des trois contrôles n'ont pas tourné. Signalé par le validateur, confirmé par B2.

`pandisease_tcr_ref` (huARdb v2, 1.14M CD4, 100% TCR apparié) est livré mais **ne compte pas comme dataset type 2** (aucune condition asthme/allergie parmi 68 études, pas de comptes bruts, matrice intégrée log-norm 3000 HVG, pas de label Th2 natif). Rôle, référence TCR CD4 à grande échelle pour la convergence et le test d'indépendance antigénique.

## D1. Signature TCR d'état Th2 séparable de Th1/Treg, intra-dataset ?

Usage V/J, motifs CDR3, propriétés physicochimiques du CDR3 associés à l'état effecteur Th2, séparables de Th1/Treg dans un même dataset.

Source: B2 (signature) appuyé par B3 (labels d'état). Pipeline livré, mergé et vérifié (35 tests verts). Verdict D1 (run réel + sensibilité): **signal nul, robuste.** AUROC physicochimique Th2 vs reste 0.496 (Rahimi, p 0.68) et 0.496 (helminthe, p 0.66), au niveau du hasard, 0.507/0.507 après collapse clonal. Sous le label natif gold-standard de Rahimi, D1 ne monte qu'à 0.516 (p 0.30, non significatif). Quelques associations marginales intra-Rahimi (2 à 3 features physicochimiques à effets négligeables, quelques enrichissements V/J et motifs) mais aucune ne transfère ni ne forme de signature séparable, sous les deux définitions d'état. La physicochimie du CDR3 ne sépare pas l'état Th2.

## D2. Réplication inter-datasets type 2 ?

Asthme allergique humain, helminthe souris, référence pan-maladie.

Source: B2, partie réplication. Verdict D2 (run réel + sensibilité): **`replicates=false`, robuste.** Label marqueurs `transfer_null_pvalue=0.985`, label natif `0.597`, `n_surviving_controls=0` et 0 motif partagé dans les deux cas. La réplication a bien été faite au niveau CDR3 et physicochimie (pas l'identité du V). Comme D1 est nul, D2 n'a rien à répliquer. Réserves: réplication **cross-espèces** (le cas le plus fragile, un négatif ici n'exclut pas une signature intra-espèce, à retester sur paire humaine dès qu'un 2e dataset humain avec TCR existe), contrôles bystander/HLA non exercés (cf. réserve 3). Renfort futur, ImmGenT (HDM souris, non déposé), `canf_human` (inaccessible, PMID 34863852), Werfel AD via DAC (PR #6).

## D3. Concentration dans un état de différenciation (progéniteur TCF1+ vs effecteur terminal) ?

Source: B3 (PR #7 mergée). Verdict D3: **non robuste.** La structure réservoir progéniteur↔effecteur ne tient qu'en souris (helminthe, label marqueurs: Δ clonalité +0.155 p 5e-4, fraction réservoir 0.477 vs null 0.412, p 5e-4). Chez l'humain (Rahimi), le décalage marqueurs n'est que de l'expansion d'effecteurs (réservoir p=1.0), et sous le label Th2 natif gold-standard tout s'effondre (Δ clonalité 0.000, réservoir 0.003, p=1.0): le cluster Th2 réel de Rahimi ne fait que ~190 cellules (vs 7370 en scoring), le signal marqueurs humain était porté par un pôle effecteur trop large, pas le Th2 réel. Contrôles bystander/HLA non exercés (`specificity=unknown`, `hla_dr` vide). Réserve B3: le biais germline×état tourne sur un fallback V majoritaire, l'export réel `biased_clonotypes.csv` de B2 n'étant produit que sur run processed (non versionné), à relire si on réactive cette branche. Conclusion D3 cohérente avec D1/D2, pas de signature d'axe humain réelle.

## Source unique d'état (arbitrage coordinateur, 2026-05-27)

B3 exporte `analyses/bridge/state_labels/<id>.csv` (versionné, politique natif d'abord puis marqueurs en repli, colonnes `state, diff_axis, state_marker, state_native`). C'est la **source d'état de référence** du repo. B2 sait déjà lire un sidecar d'état en priorité.

Arbitrage: **je ne force pas l'unification de vocabulaire** B2 (Th2/Th1/Treg) ↔ B3 (axe progenitor/tfh/th2_effector/treg/other) maintenant. Raison: les deux verdicts sont des négatifs robustes confirmés directement sur le label natif gold-standard (B2 a relu D1/D2 depuis `annotation_native`, B3 idem pour D3), donc une définition d'état commune ne changerait pas la conclusion. L'unification ne vaudrait l'effort que pour consolider un résultat positif, ce que nous n'avons pas. La divergence de vocabulaire est documentée ici et dans les FINDINGS des deux chantiers. Si un signal positif réapparaît (nouvelle donnée humaine, données privées D4), ratifier un vocabulaire d'état commun avant de comparer les chantiers.

## D4. Des segments candidats s'inscrivent-ils dans la signature ?

Validation sur données privées, **hors de ce repo public**. Verdict D4: hors périmètre repo. D1/D2/D3 étant des négatifs sur données publiques, D4 devient le test décisif, les segments candidats doivent être confrontés directement aux données privées, sans s'appuyer sur une signature publique qui ne s'est pas matérialisée.

## Couverture en données réelles (constat structurant)

C'est la disponibilité des données publiques, pas la méthode, qui borne les verdicts.

| Dataset | Espèce | Allergène/contexte | TCR apparié | Statut |
|---|---|---|---|---|
| helminth_mouse (Radtke 2022, GSE181342) | souris | nippostrongylus | 77.2% (6319 cellules) | livré |
| hdm_human_seumois (Seumois 2020, GSE146170) | humain | der_p | 0% (transcriptome seul, 42305 cellules) | livré |
| asthma_airway_rahimi (Rahimi, GSE297584) | humain | asthme allergique | 68.6% (26264 cellules) | livré (PR #5), ancre type 2 humaine |
| pandisease_tcr_ref (huARdb v2, Zenodo 12741480) | humain | pan-maladie, **sans** asthme/allergie | 100% (1.14M CD4) | livré (PR #5), référence TCR (pas type 2), GEX intégré log-norm 3000 HVG, sans comptes bruts |
| canf_human (Vandamme/Kinnunen 2021) | humain | can_f | scTCR apparié | bloqué, aucun dépôt public (PMID 34863852) |
| hdm_mouse_immgent (ImmGenT 2025) | souris | der_p | scTCR apparié | non déposé |
| ad_skin_werfel (Allergy 2022) | humain | dermatite atopique | oui (clonotypes analysés) | bloqué (PR #6), EGA accès contrôlé + contigs TCR non déposés. Seule piste sérieuse d'un 2e axe humain, exige une demande DAC hors automatisation |
| crswnp_sinus_xu (Clin Immunol 2023) | humain | polypose nasale | probable, non confirmé | bloqué (PR #6), aucun dépôt public localisable |
| hif2a_th2_zou (Immunity 2024) | humain | asthme/CRS | non (scRNA seul) | bloqué (PR #6), pas de VDJ, hors périmètre D2 |

Conséquence: le compte D2 (>= 2 datasets type 2) est atteint avec Rahimi (humain) + helminth_mouse (souris), et **aucun second axe type 2 humain n'est ingérable sur données publiques** (3 candidats évalués et bloqués, PR #6). La réplication type 2 repose donc sur le couple **cross-espèces** Rahimi×helminth_mouse, le cas fragile, à appuyer sur le CDR3. Werfel (dermatite atopique, scTCR confirmé) serait le meilleur second axe humain mais demande une démarche Data Access Committee (EGA, accès contrôlé, voir le data availability statement du papier) plus une obtention séparée des contigs TCR, hors automatisation B1. Décision coordinateur si l'on veut une réplication humain-humain.

## Reproductibilité de bout en bout

- Régénérer les données réelles (réseau requis, lourd): `python -m src.ingestion --all`. Produit `data/processed/<id>/cells.h5ad` (gitignorés) et `data/processed/manifest.json` (versionné).
- Sanity sans données réelles: `python tests/fixtures/make_fixtures.py` puis `python -m src.germline.pipeline --source fixture`.
- Tests: `python -m pytest src/germline/tests/` (35 verts au merge de la PR #3).
- Vérifié par le coordinateur sur l'arbre mergé (B1+B2): 35 tests verts et pipeline B2 vert sur fixtures.

Environnement: Python 3.12 requis (scirpy/scanpy cassent sur 3.9). À propager aux sessions B3 et B4.
</content>
</invoke>
