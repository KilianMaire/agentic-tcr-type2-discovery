# Découverte multi-agents, signature TCR du programme CD4 de type 2

> Statut: **clos le 2026-05-27**, ressource plus résultat négatif honnête et reproductible. Lecture d'ensemble dans `CONCLUSION.md`, verdicts chiffrés dans `analyses/INTEGRATION.md`.
> Auteur, Kilian Maire.

Ce dépôt est deux choses à la fois.

1. **Une méthode agentique computationnelle.** Plusieurs sessions d'IA (Claude Code) coordonnées ont mené une analyse de découverte de bout en bout sur des données publiques, avec un contrat de données gelé, un protocole anti-collision de branches, un critère go/no-go durci et une relecture indépendante. L'orchestration elle-même est le livrable principal.
2. **Une question scientifique réelle, tranchée par la négative.** Les réponses CD4 de type 2 portent-elles une empreinte TCR du programme Th2, une signature séparable de Th1/Treg et répliquée entre contextes de type 2 ? Réponse sur données publiques, non, robuste au choix de la définition d'état.

Données publiques uniquement. Aucune donnée privée ne figure dans ce dépôt.

## La méthode agentique

Le travail est découpé en rôles, chacun tenu par une session distincte, isolée par branche git.

| Rôle | Responsabilité | Édite |
|---|---|---|
| Coordinateur (`main`) | tient le contrat de données, intègre les PR, inscrit le verdict go/no-go, arbitre | `src/common/`, `docs/`, `README.md`, intégration |
| B1 ingestion | résout les accessions, harmonise les datasets au schéma gelé, QC | `src/ingestion/`, `configs/datasets/` |
| B2 signature (D1, D2) | signature V/J et CDR3 Th2 vs Th1/Treg, réplication inter-datasets, contrôles | `src/germline/` |
| B3 axe de différenciation (D3) | clones biaisés vs progéniteur/effecteur | `src/bridge/` |
| B4 benchmark externe | biais germline×MHC-II comme point de comparaison (non démarré, optionnel) | `src/hla/` |
| Validateur | relecture indépendante en lecture seule, gatekeeper du verdict | rien, relit les PR |

Principes structurants, qui font que des agents parallèles ne se marchent pas dessus et que le résultat reste crédible.

- **Contrat de données gelé** (`docs/SCHEMA.md`, `src/common/`). Un seul objet harmonisé par dataset, colonnes obligatoires, modifiable seulement par le coordinateur. Les chantiers développent contre des fixtures synthétiques tant que les vraies données ne sont pas livrées.
- **Une branche, une session, un propriétaire** (`docs/COLLABORATION.md`). Personne n'édite le périmètre d'un autre. Le coordinateur merge, les autres rebasent.
- **Critère go/no-go explicite et durci.** Le flag machine de réplication ne peut pas s'allumer sur du bruit ni sur un artefact d'expansion clonale (transfert significatif contre un null de permutation ET survie aux contrôles). Audité indépendamment.
- **Relecture indépendante.** Le validateur ne code rien, il gate le verdict.

## La question scientifique

- D1. Existe-t-il une signature TCR (usage V/J, motifs CDR3, physicochimie du CDR3) associée à l'état effecteur Th2, séparable de Th1/Treg, dans un même dataset ?
- D2. Réplique-t-elle entre datasets type 2 indépendants ?
- D3. Les clones biaisés se concentrent-ils dans un état de différenciation (progéniteur vs effecteur terminal) ?
- D4. Hors de ce dépôt, validation sur données privées.

## Le verdict

**Négatif, robuste.** Sur les données publiques disponibles, la signature physicochimique/CDR3 du programme Th2 est au niveau du hasard (D1, AUROC ~0.49), ne réplique pas (D2, `replicates=false`), et l'axe de différenciation ne tient qu'en souris (D3). Le détail et les réserves sont dans `CONCLUSION.md` et `analyses/INTEGRATION.md`.

Le constat structurant est la **rareté des données**, il n'existe quasiment pas de données publiques de type 2 avec TCR apparié. C'est un négatif méthodologiquement crédible (pipeline vérifié, 47 tests verts, contrôles réels, verdict signé par le validateur), pas un échec.

## Structure

```
README.md               ce fichier
CONCLUSION.md           lecture d'ensemble de la clôture
PLAN.md                 plan de cadrage
docs/SCHEMA.md          contrat de données gelé
docs/COLLABORATION.md   protocole multi-sessions
prompts/                un prompt autoportant par rôle (le coeur de la méthode)
src/common/             schéma et io partagés, lecture seule
src/ingestion/          B1
src/germline/           B2 (signature, réplication, contrôles, go/no-go)
src/bridge/             B3 (axe de différenciation)
analyses/<rôle>/        figures, tables, findings, intégration
configs/datasets/       descripteurs de datasets publics (avec disponibilité vérifiée)
tests/fixtures/         jeux synthétiques conformes au schéma
```

## Démarrage rapide

```
python -m venv .venv && source .venv/bin/activate   # Python 3.12 requis
pip install -r requirements.txt
python tests/fixtures/make_fixtures.py              # données synthétiques conformes
python -m pytest src/germline/tests/ src/bridge/tests/ -q
python -m src.germline.pipeline --source fixture    # pipeline D1/D2 de bout en bout
```

Régénérer les vraies données (réseau, lourd), `python -m src.ingestion --all`. Les objets produits restent locaux (gitignorés), seul le manifest est versionné.

## Valeur ressource

- Pipeline d'ingestion et d'harmonisation de scTCR CD4 type 2, schéma gelé, réutilisable.
- Recensement vérifié de la disponibilité publique des données scTCR type 2, blocages d'accès documentés.
- Méthode de test d'une signature TCR avec gate go/no-go durci (anti-expansion, null de permutation), transposable.
- Un exemple complet d'analyse de découverte menée par des agents coordonnés, du cadrage au verdict signé.
</content>
