#!/usr/bin/env bash
# Create a conda env from envs/<name>.yml serially, sharing the machine-wide conda lock with the first RBA.
# Usage: scripts/conda_create.sh envs/NAME.yml
set -euo pipefail
YML="$1"; NAME=$(grep -m1 '^name:' "$YML" | awk '{print $2}')
export CONDA_PKGS_DIRS=/data/conda/pkgs TMPDIR=/data/rba2/tmp PIP_CACHE_DIR=/data/rba2/cache/pip
mkdir -p /data/rba2/logs/conda
exec 9>/data/rba/locks/conda.lock
flock 9
/data/conda/miniforge3/bin/mamba env create -y -f "$YML" > /data/rba2/logs/conda/$NAME.log 2>&1
/data/conda/envs/$NAME/bin/python -m ipykernel install --user --name "$NAME" >> /data/rba2/logs/conda/$NAME.log 2>&1 || true
/data/conda/miniforge3/bin/conda env export -n "$NAME" --no-builds > "${YML%.yml}.lock.yml"
echo "created $NAME"
