#!/usr/bin/env bash
set -euo pipefail

# ---- adjust these ----
REMOTE="euler"
REMOTE_DIR="/cluster/work/stadler/akos/data_thesis/data_exponential_growth_50/remaster_trees/logs"
LOCAL_DIR="./testing/compute_rt/logs_weird_tree"
# ----------------------

mkdir -p "$LOCAL_DIR"
rsync -az --partial --progress --human-readable "$REMOTE:$REMOTE_DIR" "$LOCAL_DIR"
echo "Done."