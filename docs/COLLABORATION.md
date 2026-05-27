# Protocole multi-sessions (anti-collision)

Plusieurs sessions Claude Code travaillent en parallèle sur ce dépôt. Ce document évite qu'elles se marchent dessus. Lire avant de coder.

## Remote (à lire d'abord)

Remote actif, `origin` = https://github.com/KilianMaire/hdm-tcr-public-meta (privé). Les commandes `git fetch origin` et `git rebase origin/main` des prompts s'appliquent telles quelles. Chaque session pousse sa branche et ouvre sa PR via `gh pr create --base main`. Le coordinateur merge sur GitHub, les autres font ensuite `git fetch origin && git rebase origin/main`.

## Protection de main (hook pre-push)

Le plan GitHub privé ne permet pas la protection de branche serveur, on utilise donc un hook client. Un push direct sur `main` est refusé, `main` n'avance que par PR mergée sur GitHub.

Installation à faire une fois par clone (les worktrees partagent la config, donc une seule fois par machine):
```
git config core.hooksPath scripts/hooks
```
Le hook vit dans `scripts/hooks/pre-push` (versionné). Échappatoire pour le coordinateur en dernier recours, `ALLOW_PUSH_MAIN=1 git push`.

## Règle d'or

Une branche, une session, un propriétaire. Jamais deux sessions sur la même branche en même temps. Jamais deux sessions qui éditent le même fichier.

## Propriété des répertoires

| Branche | Propriétaire édite uniquement | Lit (ne modifie pas) |
|---|---|---|
| `feat/data-ingestion` | `src/ingestion/`, `configs/datasets/`, `data/` | `src/common/`, `docs/` |
| `feat/germline-convergence` | `src/germline/`, `analyses/germline/` | `src/common/`, `data/processed/`, `docs/` |
| `feat/state-tcr-bridge` | `src/bridge/`, `analyses/bridge/` | `src/common/`, `data/processed/`, `docs/` |
| `feat/hla-imputation` | `src/hla/`, `analyses/hla/` | `src/common/`, `data/processed/`, `docs/` |
| `main` (coordination) | `src/common/`, `docs/`, `README.md`, `PLAN.md`, intégration | tout |
| validateur (`../meta-review`, détaché) | rien, lecture seule | tout, relit les PR via gh |

Le validateur (prompt `prompts/05_validator.md`) est une session de relecture indépendante. Il n'édite ni ne commit rien, il rend son avis sur les PR via `gh pr review`. Le coordinateur tient son merge tant qu'un bloquant validateur n'est pas levé, sauf override documenté. Coordinateur et validateur sont deux regards distincts, la décision de merge reste au coordinateur.

`src/common/` et `docs/SCHEMA.md` sont gelés. Si un chantier a besoin d'un changement de contrat, il ouvre une issue ou demande au coordinateur (session main), qui modifie sur main et diffuse. Aucun chantier ne modifie `src/common/` directement.

## Dépendances entre chantiers

- B2, B3, B4 consomment les sorties de B1 (`data/processed/`). Tant que B1 n'a pas livré, ils développent contre `tests/fixtures/`. Le code ne doit jamais coder en dur un chemin de fixture, utiliser `src/common/io.py:load_dataset(id, source=...)`.
- Personne ne dépend du code source des autres chantiers, uniquement du schéma et des données produites.

## Cycle de travail par session

1. `git fetch origin && git switch <ta-branche>`
2. `git rebase origin/main` au démarrage, pour partir du contrat à jour.
3. Coder uniquement dans tes répertoires.
4. Commits petits et fréquents, messages clairs.
5. Quand un livrable est vert (tests + run sur fixtures), pousser et ouvrir une PR vers `main`.
6. Le coordinateur (session main) merge, puis les autres sessions refont `git rebase origin/main`.

### Mécanisme de synchronisation (auto-rebase)

Chaque session fait `git fetch origin && git rebase origin/main` avant chaque nouvelle unité de travail et avant tout push. Aucun signal manuel de rebase n'est requis: la fraîcheur tient à cette discipline, et un retard non résolu se manifeste de toute façon en conflit au moment du merge de la PR. Le hook `pre-push` ne contrôle pas la fraîcheur, il bloque seulement les push directs sur `main` (voir section "Protection de main"). Les broadcasts (changement du contrat gelé `src/common/` ou `docs/SCHEMA.md`) passent par une issue GitHub avec le label `coordination`.

## Worktrees recommandés

Pour vraiment isoler les sessions sur la même machine, utiliser un worktree par branche plutôt que des switch dans le même dossier:

```
git worktree add ../meta-ingestion   feat/data-ingestion
git worktree add ../meta-germline    feat/germline-convergence
git worktree add ../meta-bridge      feat/state-tcr-bridge
git worktree add ../meta-hla         feat/hla-imputation
```

Chaque session ouvre son propre dossier worktree. Ils partagent l'historique git mais pas le répertoire de travail, donc zéro collision de fichiers.

## Données

`data/raw/` et `data/processed/` sont gitignored. On ne versionne pas les données, seulement le manifest et le code qui les produit. Les gros téléchargements restent locaux.

## En cas de doute

Demander au coordinateur (session main) plutôt que d'éditer un fichier hors de ton périmètre. Un conflit de merge sur `src/common/` est un signal que le protocole a été enfreint.
