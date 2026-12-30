#!/usr/bin/env bash
set -eu
if [ "$#" -ne 2 ]; then echo 'Usage: bash replay.sh SOURCE_CACHE NEW_RESULT_DIR'; exit 2; fi
dir=$(cd "$(dirname "$0")" && pwd)
mkdir -p -- "$1"
mkdir -- "$2"
for stage in changes sequence adjustment first score_check counts; do
  echo "Checking $stage"
  python3 "$dir/$stage.py" "$1" "$2"
done
diff -qr --exclude=registries.csv "$dir/results" "$2"
echo 'Numerical checks complete. Verifying separately versioned registry pages.'
python3 "$dir/registry.py" "$1" "$2"
diff -q "$dir/results/registries.csv" "$2/registries.csv"
