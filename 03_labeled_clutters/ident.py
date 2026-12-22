"""Exact identification of flagged vertices from indep.c.
Each flagged vertex must be one of the listed configurations (value exactly phi_n,
proved by hand in the companion paper); anything else is reported."""
import sys, itertools, glob
from fractions import Fraction as F

FANO = [(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]
EIGHT = ["abg","abh","cdgh","efgh","acf","ade","bce","bdf"]
PSI = [4,4,3,3,3,3,2,2]

def configs(s):
    """reference configurations on s points: (sorted member masks, x vector)"""
    out = {}
    full = (1 << s) - 1
    out['classical'] = (sorted(full ^ (1 << j) for j in range(s)), [F(1, s - 1)] * s)
    if s == 7:
        out['fano'] = (sorted(full ^ sum(1 << p for p in L) for L in FANO), [F(1, 4)] * 7)
    if s == 8:
        out['eight'] = (sorted(full ^ sum(1 << (ord(c) - 97) for c in B) for B in EIGHT), [F(w, 14) for w in PSI])
    return out

def matches(members, x, ref):
    rm, rx = ref
    s = len(x)
    if len(members) != len(rm) or sorted(x) != sorted(rx):
        return False
    target = set(rm)
    for perm in itertools.permutations(range(s)):
        if any(x[i] != rx[perm[i]] for i in range(s)):
            continue
        img = sorted(sum(1 << perm[j] for j in range(s) if (m >> j) & 1) for m in members)
        if set(img) == target:
            return True
    return False

def main(files):
    tally = {}; bad = []
    for fn in files:
        for line in open(fn):
            val, rest = line.split(' D=')
            D, rest = rest.split(' X=')
            Xs, Ms = rest.split(' M=')
            D = int(D); X = [int(t) for t in Xs.strip(',').split(',')]
            M = [int(t) for t in Ms.strip().strip(',').split(',')]
            x = [F(a, D) for a in X]
            s = len(x)
            name = None
            for k, ref in configs(s).items():
                if matches(M, x, ref):
                    name = k; break
            if name is None:
                bad.append(line.strip())
            else:
                tally[(len(M), s, name)] = tally.get((len(M), s, name), 0) + 1
    print('identified:', tally)
    print('unidentified:', len(bad))
    for b in bad[:20]:
        print('  ', b)

if __name__ == '__main__':
    main(sys.argv[1:])
