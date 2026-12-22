#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
g++ -std=c++17 -O3 -fopenmp bases.cpp -o "$d/check"
"$d/check" 8 > "$d/eight.txt"
diff -u eight.txt "$d/eight.txt"
python3 check.py
python3 constructions.py
if [ "${1:-}" = both ]; then
  sed -e 's/pc(r)\*256+r/(8-pc(r))*256+r/' -e 's/pc(a\[i\])>pc(r)/pc(a[i])<pc(r)/' bases.cpp > "$d/descending.cpp"
  g++ -std=c++17 -O3 -fopenmp "$d/descending.cpp" -o "$d/reverse"
  "$d/reverse" 8 > "$d/reverse.txt"
  diff -u reverse.txt "$d/reverse.txt"
  grep '^s=' eight.txt |cut -dR -f1 > "$d/a"
  grep '^s=' reverse.txt |cut -dR -f1 > "$d/b"
  diff -u "$d/a" "$d/b"
  cp "$d/reverse.txt" "$d/eight.txt"
  (cd "$d"; python3 - < "$OLDPWD/check.py")
fi
echo "Replay passed"
