#!/bin/bash
# Run this ON the Peter Mac cluster to pull the VisHD directory from Pawsey.
# Usage:
#   ./sync_from_pawsey.sh            # sync
#   ./sync_from_pawsey.sh --dry-run  # preview changes only, no files transferred
#   ./sync_from_pawsey.sh --delete   # also remove local files no longer present on Pawsey
#   LOCAL_PATH=/some/dir/VisHD/ ./sync_from_pawsey.sh   # destination other than ~/VisHD
#
# Syncs the working tree INCLUDING .git (41 MB), so the copy is a working repo.
# Not synced (lives outside VisHD/; copy separately if the target lacks it):
#   $MYSCRATCH/spatial_4.5v6.sif (container), ~/R_Library/4.5 (custom R packages).
# Excluded: logs, raw/ (10X outs were purged; only empty Space Ranger dirs left),
#   Claude worktrees, and *.prev_* / *failed_* / prev_* backup copies (~85 GB).

set -euo pipefail

REMOTE_HOST="${REMOTE_HOST:-pawsey_data}"
REMOTE_PATH="/scratch/pawsey1172/sweng/VisHD/"
LOCAL_PATH="${LOCAL_PATH:-${HOME}/VisHD/}"

RSYNC_OPTS=(-avzPru
  --exclude "slurmout/"
  --exclude "/raw/"
  --exclude "/.claude/worktrees/"
  --exclude "*.prev_*"
  --exclude "*failed_*"
  --exclude "prev_*"
  --exclude "*_prev.rds"
  --exclude "/raw_srt.qs"                 # stray root copies of LUT-245-07 objects
  --exclude "/tumour_subclone_srt.qs2")

for arg in "$@"; do
  case "$arg" in
    --dry-run) RSYNC_OPTS+=(--dry-run) ;;
    --delete)  RSYNC_OPTS+=(--delete) ;;
    *) echo "Unknown option: $arg" >&2; exit 1 ;;
  esac
done

mkdir -p "$LOCAL_PATH"
rsync "${RSYNC_OPTS[@]}" "${REMOTE_HOST}:${REMOTE_PATH}" "$LOCAL_PATH"
