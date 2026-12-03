#!/usr/bin/env bash
# SCRIMP v1.3.2: remove only proven-merged obsolete branches.
# Dry-run by default; --apply must be explicitly requested on the host.
set -euo pipefail

ROOT="$(git rev-parse --show-toplevel)"
cd "$ROOT"
MODE="${1:---dry-run}"
if [[ "$MODE" != "--dry-run" && "$MODE" != "--apply" ]]; then
    echo "Usage: bash scripts/cleanup-merged-branches.sh [--dry-run|--apply]" >&2
    exit 2
fi
OBSOLETE=(
    release/1.3.2-preparation
    fix/v132-docs-pdf-table
    fix/v132-texlive2026-sphinx-tables
)
echo "SCRIMP cleanup: $MODE (preserving master, gh-pages, research/sloshing-tank)"
if ! git diff --quiet || ! git diff --cached --quiet; then
    echo "STOP: current worktree has tracked modifications; preserve them first." >&2
    exit 3
fi
git fetch origin --prune
git worktree list
for branch in "${OBSOLETE[@]}"; do
    echo "--- $branch"
    local_ref="refs/heads/$branch"
    remote_ref="refs/remotes/origin/$branch"
    # Never detach or remove a worktree: it may hold valuable ignored
    # research outputs even if git status looks clean.
    if git worktree list --porcelain | grep -Fqx "branch $local_ref"; then
        echo "PRESERVE: checked out in a worktree. Switch that worktree to"
        echo "another safe ref (e.g. 'git switch --detach v1.3.2'), then rerun."
        continue
    fi

    if git show-ref --verify --quiet "$local_ref"; then
        local_sha="$(git rev-parse "$local_ref")"
        if ! git merge-base --is-ancestor "$local_sha" refs/remotes/origin/master; then
            echo "PRESERVE: local $branch has commits not merged into origin/master."
            continue
        fi
    fi

    if git show-ref --verify --quiet "$remote_ref"; then
        remote_sha="$(git rev-parse "$remote_ref")"
        if ! git merge-base --is-ancestor "$remote_sha" refs/remotes/origin/master; then
            echo "STOP: remote $branch has commits not merged into origin/master." >&2
            exit 4
        fi
        if [[ "$MODE" == "--apply" ]]; then
            # Race-safe deletion: refuse to delete if remote head advanced.
            git push --force-with-lease="refs/heads/$branch:$remote_sha" \
                origin ":refs/heads/$branch"
            echo "Deleted merged remote $branch"
        else
            echo "Would delete merged remote origin/$branch"
        fi
    else
        echo "Remote branch absent"
    fi

    if git show-ref --verify --quiet "$local_ref"; then
        if [[ "$MODE" == "--apply" ]]; then
            # -D is safe ONLY after the explicit ancestor check above.
            git branch -D "$branch"
        else
            echo "Would delete merged local $branch"
        fi
    fi
done
if [[ "$MODE" == "--apply" ]]; then
    git remote prune origin
fi
echo "--- Remaining branches and active worktrees"
git branch -avv
git worktree list
echo "PASS_SAFE_SCRIMP_BRANCH_CLEANUP_$MODE"
