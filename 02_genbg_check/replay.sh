#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
gen=${GENBG:-genbg}
mkdir -p results
for n in {3..8}; do gcc -O3 -std=gnu11 -DNR=$n gfilter_strict.c -lm -o results/f$n; done
run_case(){
 local n=$1 s=$2 i=$3 d=$4 p="results/$1-$2-$3"
 "$gen" -q -c -A -d1:2 -D"$((n-1)):8" "$s" "$n" "$i/$d" | results/f$n "$p.flags" >"$p.log"
}
pids=()
for i in {0..7}; do run_case 8 8 "$i" 8 & pids+=($!); done
for n in {3..8}; do for ((s=3;s<=n && s<8;s++)); do run_case "$n" "$s" 0 1; done; done
for p in "${pids[@]}"; do wait "$p"; done
python3 verify.py
