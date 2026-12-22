#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 check_saved.py
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
gcc -O3 -std=gnu11 indep.c -lm -o "$d/indep"
for f in flags_*.txt; do
  IFS=_ read -r prefix n s suffix <<< "${f%.txt}"
  case "$suffix" in
    a) p=0; np=2 ;;
    b) p=1; np=2 ;;
    *) p=0; np=1 ;;
  esac
  "$d/indep" "$n" "$s" "$p" "$np" "$d/$f"
  diff -u <(cut -d' ' -f2- "$f" | sort) <(cut -d' ' -f2- "$d/$f" | sort)
done
echo "Labeled enumeration passed"
