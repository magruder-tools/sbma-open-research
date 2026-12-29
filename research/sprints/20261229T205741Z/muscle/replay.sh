#!/bin/bash
# bash replay.sh CACHE PREVIOUS_CACHE OUTPUT [PATH_TO_20261218T014001Z]
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
old="$here/../../20261218T014001Z"
if [ "$#" -gt 3 ]; then old="$4"; fi
mkdir -p "$1" "$2" "$3"
keys="dn annot mddn ar26 ar5 ar52 GSE305395 dn21 GSE217928 sev136627 sev136627md GSE136627 GSE313229 sev313229 bac GSE296707 polyq GSE329198 gc GSE202787 GSE127929 sev127929 sev127929md GSE272083 sev272083 GSE166655 ar45 GSE185977 bmp GSE221480 salmon vm25"
python3 "$old/muscle/acquire.py" "$2" $keys
for p in loss bridge arrays probes global_diet blocks transfer; do
  echo "$p"
  python3 "$here/$p.py" "$1" "$3"
done
python3 "$here/compare.py" "$3"
python3 "$here/survival.py" "$1" "$3"
for p in rank_test directions; do
  echo "$p"
  python3 "$here/$p.py" "$1" "$2" "$3" "$old"
done
diff -rq "$here/results" "$3"
