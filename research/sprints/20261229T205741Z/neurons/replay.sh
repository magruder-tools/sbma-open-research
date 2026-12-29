#!/bin/bash
# bash replay.sh CACHE OUTPUT
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1" "$2"
for script in human fractions chp cel probe_identity pools bulk figure; do
  echo "$script"
  python3 "$here/$script.py" "$1" "$2"
done
python3 "$here/ratios.py" "$2"
python3 "$here/ages.py" "$2"
diff -rq "$here/results" "$2"
