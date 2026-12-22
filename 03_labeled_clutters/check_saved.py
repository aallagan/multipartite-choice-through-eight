"""Require every archived case and identify each flag with exact data."""
from collections import Counter
from pathlib import Path
from fractions import Fraction
import ident

root = Path(__file__).resolve().parent
files = {f"flags_{n}_{s}{suffix}.txt": (n, s)
         for n in range(3, 9) for s in range(3, min(n, 7)+1)
         if (n,s) not in {(8,3), (8,4)}
         for suffix in (('_a','_b') if s == 7 else ('',))}
if {p.name for p in root.glob('flags_*.txt')} != set(files):
    raise ValueError("Unexpected or missing flag files")
counts = Counter()
for name, (n,s) in files.items():
    for line in (root/name).read_text().splitlines():
        _, rest = line.split(" D=")
        den, rest = rest.split(" X=")
        nums, masks = rest.split(" M=")
        x = [Fraction(int(j),int(den)) for j in nums.strip(',').split(',')]
        rows = [int(j) for j in masks.strip(',').split(',')]
        if len(rows) != n or len(x) != s:
            raise ValueError(name)
        hits = [k for k,v in ident.configs(s).items() if ident.matches(rows,x,v)]
        if len(hits) != 1:
            raise ValueError(line)
        counts[n,s,hits[0]] += 1
expected = Counter({(n,n,'classical'):1 for n in range(3,8)})
expected[7,7,'fano'] = 6
if counts != expected:
    raise ValueError(counts)
print(f"Labeled check passed for {len(files)} files and {sum(counts.values())} records.")
