#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum --quiet -c SHA256SUMS
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
g++ -O3 -std=c++17 -fopenmp -ftrapv verify.cpp -o "$d/verify"
"$d/verify" 2> "$d/ascending.txt"
"$d/verify" reverse 2> "$d/descending.txt"
for f in ascending.txt descending.txt; do
  diff -u <(sort "$f") <(sort "$d/$f")
done
python3 arithmetic.py > "$d/arithmetic.txt"
diff -u arithmetic.txt "$d/arithmetic.txt"
echo "Replication passed in both orders"
