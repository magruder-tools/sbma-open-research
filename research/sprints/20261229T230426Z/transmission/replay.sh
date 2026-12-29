#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 2 ]; then echo "Use: bash replay.sh PDF_CACHE NEW_RESULT_DIRECTORY" >&2; exit 2; fi
dir=$(cd "$(dirname "$0")" && pwd)
mkdir -p -- "$1"
mkdir -- "$2"
python3 "$dir/response_summary.py"
for stage in figures pairing subset amplitude older external signs conditional; do
  printf 'Running %s\n' "$stage"
  python3 "$dir/$stage.py" "$1" "$2"
done
diff -qr "$dir/results" "$2"
