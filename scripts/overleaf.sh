#!/usr/bin/env bash
# Sync report/ with the Overleaf project through its Git remote (Overleaf premium).
#
#   scripts/overleaf.sh pull    Overleaf -> report/   (then review with `git diff report/` and commit)
#   scripts/overleaf.sh push    report/  -> Overleaf  (refused if Overleaf changed since the last sync)
#   scripts/overleaf.sh status  show what differs between report/ and Overleaf
#
# The Overleaf clone lives outside this repo (OVERLEAF_DIR). The Overleaf commit
# that report/ was last synced with is stored in .overleaf-head, so that a push
# never silently overwrites edits a collaborator made in the web editor.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
LOCAL="$ROOT/report"
CLONE="${OVERLEAF_DIR:-$HOME/Documents/overleaf-git}"
HEAD_FILE="$ROOT/.overleaf-head"
BRANCH=main

# Build outputs that live in report/ but must never go to (or come from) Overleaf.
EXCLUDES=(--exclude=.git --exclude=.DS_Store --exclude='*.aux' --exclude='*.bbl'
          --exclude='*.blg' --exclude='*.log' --exclude='*.out' --exclude='*.toc'
          --exclude='*.lof' --exclude='*.lot' --exclude='*.fls' --exclude='*.fdb_latexmk'
          --exclude='*.synctex.gz' --exclude=main.pdf --exclude=report.zip
          --exclude=.assets.stamp --exclude=output.pdf)

die() { echo "overleaf: $*" >&2; exit 1; }

[ -d "$CLONE/.git" ] || die "no Overleaf clone at $CLONE (set OVERLEAF_DIR)"
[ -z "$(git -C "$CLONE" status --porcelain)" ] \
  || die "the clone $CLONE has uncommitted changes; inspect it by hand"

remote_head() { git -C "$CLONE" rev-parse "origin/$BRANCH"; }

cmd="${1:-status}"
git -C "$CLONE" fetch -q origin

case "$cmd" in
  status)
    git -C "$CLONE" merge -q --ff-only "origin/$BRANCH"
    rsync -rcn --delete --itemize-changes "${EXCLUDES[@]}" "$LOCAL/" "$CLONE/" \
      | grep -v "^\." | sed "s/^/  /" || true
    echo "(lines above = files that 'push' would change on Overleaf)"
    ;;

  pull)
    dirty="$(git -C "$ROOT" status --porcelain -- report | grep -v 'report/main.pdf$' || true)"
    [ -z "$dirty" ] || die "report/ has uncommitted changes; commit or stash them first:
$dirty"
    git -C "$CLONE" merge -q --ff-only "origin/$BRANCH"
    rsync -rc --delete "${EXCLUDES[@]}" "$CLONE/" "$LOCAL/"
    remote_head > "$HEAD_FILE"
    echo "Pulled Overleaf $(cut -c1-7 "$HEAD_FILE"). Review with: git diff --stat report/"
    ;;

  push)
    if [ -f "$HEAD_FILE" ] && [ "$(cat "$HEAD_FILE")" != "$(remote_head)" ]; then
      die "Overleaf changed since the last sync; run 'make overleaf-pull' first"
    fi
    git -C "$CLONE" merge -q --ff-only "origin/$BRANCH"
    rsync -rc --delete "${EXCLUDES[@]}" "$LOCAL/" "$CLONE/"
    git -C "$CLONE" add -A
    if git -C "$CLONE" diff --cached --quiet; then
      echo "Overleaf already up to date."
    else
      git -C "$CLONE" diff --cached --stat
      git -C "$CLONE" commit -q -m "Sync from local repo ($(git -C "$ROOT" rev-parse --short HEAD))"
      git -C "$CLONE" push -q origin "$BRANCH" \
        || die "push rejected (someone edited meanwhile); run 'make overleaf-pull' first"
      echo "Pushed to Overleaf."
    fi
    git -C "$CLONE" rev-parse HEAD > "$HEAD_FILE"
    ;;

  *) die "usage: $0 {pull|push|status}" ;;
esac
