#!/usr/bin/env bash
set -euo pipefail

# ---- adjust these ----
REMOTE="euler"
REMOTE_DIR="/cluster/work/stadler/akos/data_thesis/data_exponential_growth_50/results"
LOCAL_DIR="./data_cluster_results/data_exponential_growth_50"
# ----------------------

mkdir -p "$LOCAL_DIR"
rsync -az --partial --progress --human-readable "$REMOTE:$REMOTE_DIR" "$LOCAL_DIR"
echo "Done."