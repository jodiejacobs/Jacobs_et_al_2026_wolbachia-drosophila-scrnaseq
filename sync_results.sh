#!/usr/bin/env bash
# Pull small result files from the cluster to this machine.
#
# Copies tables, figures and logs, and nothing large: h5ad objects, BUS files,
# bams and the tradeSeq count matrices stay on the cluster. Dry run by default,
# so you always see what would move before anything does.
#
#   ./sync_results.sh            # show what would be copied
#   ./sync_results.sh --go       # actually copy
#   MAX_SIZE=50m ./sync_results.sh --go
#   REMOTE=user@host ./sync_results.sh
#
set -euo pipefail

REMOTE="${REMOTE:-jomojaco@emerald.prism}"
REMOTE_ROOT="${REMOTE_ROOT:-/private/groups/russelllab/jodie/scRNAseq/Jacobs_et_al_2026_wolbachia-drosophila-scrnaseq/cell_culture_system}"
LOCAL_ROOT="${LOCAL_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/cell_culture_system}"
MAX_SIZE="${MAX_SIZE:-20m}"

DRY="--dry-run"
for a in "$@"; do
  case "$a" in
    --go) DRY="" ;;
    -h|--help) sed -n '2,12p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown option: $a" >&2; exit 2 ;;
  esac
done

echo "from : $REMOTE:$REMOTE_ROOT"
echo "to   : $LOCAL_ROOT"
echo "cap  : $MAX_SIZE per file"
[ -n "$DRY" ] && echo "mode : DRY RUN, nothing will be written. Add --go to copy."
echo

mkdir -p "$LOCAL_ROOT"

rsync -rtvz --progress $DRY \
  --max-size="$MAX_SIZE" \
  --prune-empty-dirs \
  --exclude='*/tradeseq_inputs/***' \
  --exclude='*/chunks/***' \
  --exclude='.snakemake/***' \
  --include='*/' \
  --include='*.csv' \
  --include='*.tsv' \
  --include='*.pdf' \
  --include='*.png' \
  --include='*.svg' \
  --include='*.txt' \
  --include='*.log' \
  --include='*.json' \
  --include='*.yaml' \
  --exclude='*' \
  "$REMOTE:$REMOTE_ROOT/results/" "$LOCAL_ROOT/results/"

rsync -rtvz $DRY \
  --max-size="$MAX_SIZE" \
  --prune-empty-dirs \
  --include='*/' --include='*.log' --exclude='*' \
  "$REMOTE:$REMOTE_ROOT/logs/" "$LOCAL_ROOT/logs/"

echo
if [ -n "$DRY" ]; then
  echo "Dry run only. Re-run with --go to copy."
else
  echo "Done. Anything over $MAX_SIZE was skipped and is still on the cluster."
  echo "Files skipped for size are listed above as they are considered."
fi
