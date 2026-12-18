#!/usr/bin/env bash
# Recompute P59d caps with a streaming C++ reader. Run after sn_input.py.
set -euo pipefail
root="$(cd "$(dirname "$0")" && pwd)"
folder="$1"
dest="$2"
c++ -std=c++17 -O2 "$root/count.cpp" -o "$dest/count"
gzip -cd "$folder/GSE305396_08363-CK-all_features.tsv.gz" > "$dest/genes.tsv"
bundle="$folder/GSE305396_RAW.tar"
export LC_ALL=C
tar -tf "$bundle" | grep '_matrix.mtx.gz$' | sort | while IFS= read -r key; do
    tar -xOf "$bundle" "$key" | gzip -cd | "$dest/count" "$dest/genes.tsv"
done > "$dest/stream_counts.txt"
awk -F, 'NR>1 {if($3==0) printf "%d %d %d ",$4,$6,$7; else print $6" "$7}' "$dest/qc_counts.csv" > "$dest/check_counts.txt"
diff -u "$dest/check_counts.txt" "$dest/stream_counts.txt"
cat "$dest/stream_counts.txt"
