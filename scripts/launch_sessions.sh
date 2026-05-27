#!/usr/bin/env bash
# Relance les sessions Claude du projet, une fenêtre Terminal par rôle.
# Chaque fenêtre, cd worktree -> sync git -> claude amorcé sur son prompt.
#
# Usage:
#   bash scripts/launch_sessions.sh                 # salve courante: coordinateur + B1 + B2 + validateur
#   SESSIONS="b1 b2" bash scripts/launch_sessions.sh   # sous-ensemble
#   SESSIONS="all" bash scripts/launch_sessions.sh     # ajoute B3 + B4 (crée leurs worktrees)
#   DRY_RUN=1 bash scripts/launch_sessions.sh        # affiche sans rien lancer
#   NO_SYNC=1 bash scripts/launch_sessions.sh        # ne touche pas à git, lance claude tel quel
#   TERMINAL_APP=iterm bash scripts/launch_sessions.sh
#
# Prérequis: gh authentifié, claude dans le PATH, repo cloné avec origin = GitHub.
# Les sync des branches de chantier font reset --hard origin/main (leur 1er livrable
# est déjà mergé en squash). Si un worktree a du travail local non poussé, le script
# s'arrête sur ce worktree au lieu de l'écraser, sauf FORCE_SYNC=1.

# Pas de -e: un rôle qui échoue ne doit pas empêcher l'ouverture des autres.
set -uo pipefail

MAIN_REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PARENT="$(dirname "$MAIN_REPO")"
TERMINAL_APP="${TERMINAL_APP:-terminal}"
SESSIONS="${SESSIONS:-coordinator b1 b2 validator}"
RUNDIR="$(mktemp -d "${TMPDIR:-/tmp}/claude-launch.XXXXXX")"

[ "$SESSIONS" = "all" ] && SESSIONS="coordinator b1 b2 b3 b4 validator"

# role | worktree dir | branch (ou DETACHED) | prompt file
session_spec() {
  case "$1" in
    coordinator) echo "$MAIN_REPO|main|prompts/00_coordinator_main.md" ;;
    b1)          echo "$PARENT/meta-ingestion|feat/data-ingestion|prompts/01_data_ingestion.md" ;;
    b2)          echo "$PARENT/meta-germline|feat/germline-convergence|prompts/02_germline_convergence.md" ;;
    b3)          echo "$PARENT/meta-bridge|feat/state-tcr-bridge|prompts/03_state_tcr_bridge.md" ;;
    b4)          echo "$PARENT/meta-hla|feat/hla-imputation|prompts/04_hla_imputation.md" ;;
    validator)   echo "$PARENT/meta-review|DETACHED|prompts/05_validator.md" ;;
    *) echo "" ;;
  esac
}

ensure_worktree() {
  local dir="$1" branch="$2"
  if [ -e "$dir/.git" ]; then return 0; fi   # worktree déjà présent (.git est un fichier gitlink)
  if [ "$branch" = "DETACHED" ]; then
    git -C "$MAIN_REPO" worktree add --detach "$dir" origin/main
  else
    git -C "$MAIN_REPO" fetch origin -q
    git -C "$MAIN_REPO" worktree add "$dir" "$branch" 2>/dev/null \
      || git -C "$MAIN_REPO" worktree add -b "$branch" "$dir" "origin/$branch"
  fi
}

# Génère le snippet de sync git exécuté dans la fenêtre, avant claude.
sync_snippet() {
  local branch="$1"
  if [ -n "${NO_SYNC:-}" ]; then echo ":"; return; fi
  if [ "$branch" = "main" ]; then
    echo "git fetch origin -q && git pull --ff-only origin main"
  elif [ "$branch" = "DETACHED" ]; then
    echo "git fetch origin -q && git checkout --detach origin/main"
  else
    # branche de chantier, 1er livrable déjà mergé: recaler sur main
    cat <<SYNC
if [ -n "\$(git status --porcelain)" ] && [ -z "\${FORCE_SYNC:-}" ]; then
  echo '>>> ARRET: travail local non commité dans ce worktree. git stash ou commit, puis relance avec FORCE_SYNC=1.' >&2
  exec \$SHELL
fi
git fetch origin -q
git reset --hard origin/main
git push --force-with-lease origin $branch || echo '>>> note: push de recalage refuse, la branche poussera au prochain livrable.'
SYNC
  fi
}

open_window() {
  local runner="$1"
  case "$TERMINAL_APP" in
    iterm)
      osascript -e 'tell application "iTerm"' \
        -e 'create window with default profile' \
        -e "tell current session of current window to write text \"bash $runner\"" \
        -e 'end tell' >/dev/null ;;
    *)
      osascript -e "tell application \"Terminal\" to do script \"bash $runner\"" >/dev/null ;;
  esac
}

echo "Repo principal: $MAIN_REPO"
echo "Sessions: $SESSIONS"
echo "Terminal: $TERMINAL_APP | runners: $RUNDIR"
echo

for role in $SESSIONS; do
  spec="$(session_spec "$role")"
  if [ -z "$spec" ]; then echo "role inconnu, ignore: $role"; continue; fi
  IFS='|' read -r dir branch prompt <<<"$spec"

  if [ -z "${DRY_RUN:-}" ]; then
    if ! ensure_worktree "$dir" "$branch"; then
      echo "!! $role: worktree indisponible ($dir), session ignoree" >&2
      continue
    fi
  fi

  seed="Lis et execute $prompt. Respecte docs/COLLABORATION.md (propriete des repertoires, branche $branch)."
  [ "$branch" = "DETACHED" ] && seed="Lis et execute $prompt. Tu es le validateur, lecture seule, tu ne commits ni ne merges rien."

  runner="$RUNDIR/run_${role}.sh"
  {
    echo "#!/usr/bin/env bash"
    echo "cd '$dir' || { echo 'worktree absent: $dir'; exec \$SHELL; }"
    echo "echo '===== session $role ($branch) ====='"
    sync_snippet "$branch"
    echo "echo '>>> claude demarre'"
    echo "exec claude \"$seed\""
  } > "$runner"
  chmod +x "$runner"

  if [ -n "${DRY_RUN:-}" ]; then
    echo "--- $role -> $dir ($branch)"; sed 's/^/    /' "$runner"; echo
  else
    echo "lance $role -> $dir ($branch)"
    if ! open_window "$runner"; then
      echo "!! $role: ouverture de fenetre echouee (osascript/permissions Terminal). Relance: SESSIONS=\"$role\" bash scripts/launch_sessions.sh" >&2
    fi
    sleep 2
  fi
done

echo
echo "Fait. ${SESSIONS} ouvertes. Ferme les fenetres pour arreter les sessions."
