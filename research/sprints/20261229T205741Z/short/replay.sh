#!/bin/bash
# bash replay.sh CACHE OUTPUT
set -eu
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1" "$2"
for step in identity catalogue history tissues length caps; do
  echo "$step"
  python3 "$here/$step.py" "$1" "$2"
done
diff -rq "$here/results" "$2"
