"""Exact checks of the finite designs and residues. Run with Python 3."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def types(points, blocks):
    return [frozenset(i + 1 for i, b in enumerate(blocks.split()) if p not in b)
            for p in points]


def sizes(m, cols, weights):
    assert len(cols) == len(weights) and min(weights) >= 0 and all(cols)
    return [sum(w for c, w in zip(cols, weights) if i in c) for i in range(1, m+1)]


def no_pair(m, cols):
    assert all(len(a | b) < m for a in cols for b in cols)


def K(m, r):
    if m == 1:
        return r
    return ((m-1)*(2*r-1)//m + 1
            + int((m == 7 and r % 7 == 5) or (m == 8 and r % 4 == 1)))


def J(r):
    return 9*r//5 + int(r % 10 in {1, 6, 7})


fano = types('abcdefg', 'abc ade afg bdf beg cdg cef')
eight = types('abcdefgh', 'abg abh cdgh efgh acf ade bce bdf')
psi = [4,4,3,3,3,3,2,2]
for m, cols, w, xi, scale in [(7, fano, [1]*7, [1]*7, 4),
                              (8, eight, psi, [2,2,4,4,3,3,3,3], 14)]:
    no_pair(m, cols)
    assert sizes(m, cols, w) == [scale]*m
    assert all(sum(xi[i-1] for i in c) == scale for c in cols)
    triples = [t for t in combinations(range(m), 3)
               if len(set().union(*(cols[i] for i in t))) == m]
    for i, j in combinations(range(m), 2):
        assert any(tuple(sorted((i,a,b))) in triples and tuple(sorted((j,a,b))) in triples
                   for a,b in combinations(set(range(m)) - {i,j}, 2))
    if m == 8:
        pat = [''.join('XXYYYYZZ'[i] for i in t) for t in triples]
        counts = Counter(pat)
        names = 'XXY XYY XYZ YYZ YYY XZZ'.split()
        assert counts == dict(zip(names, [4,8,16,8,4,2]))
        mass = dict(zip(names, [4,3,4,2,2,1]))
        pr = [F(mass[p],16*counts[p]) for p in pat]
    else:
        assert len(triples) == 28
        pr = [F(1,28)]*28
    assert sum(pr)==1
    assert [sum(p for p,t in zip(pr,triples) if i in t) for i in range(m)] == [
        F(3*b,sum(w)) for b in w]
    delta = []
    for mask in range(1,1<<m):
        a = {i+1 for i in range(m) if mask>>i&1}
        d = min(k for k in range(4) if any(len(a.union(*t)) == m
                for t in combinations(cols,k)))
        slack = scale*(3-d) - sum(xi[i-1] for i in a)
        if a in cols:
            assert slack == 0
        else:
            delta.append(slack)
    assert min(delta) > 0
    print('Rows',m,'outside types',len(delta),'minimum scaled slack',min(delta))
    margins = [scale*(3*r-1)-sum(w)*K(m,r) for r in range(m,2*m)]
    assert margins == ([-4,1,-1,-3,-5,-7,-2] if m==7 else [-14,-20,-2,-8,-14,-20,-2,-8])
    print('Table 1',m,margins)


def witness(m, r, c, w):
    no_pair(m,c)
    assert sum(w)==3*r-1
    val = min(sizes(m,c,w))
    assert val == (J(r) if m==9 else K(m,r))-1, (m,r,val)


for ell in range(3):
    witness(7,7*ell+5,fano,[3*ell+2]*7)
    witness(8,8*ell+5,eight,[ell*x+y for x,y in zip(psi,[2]*6+[0,2])])
    if ell:
        witness(8,8*ell+1,eight+[{1,3,5,6},{1,4,5,6}],
                [ell*x+y for x,y in zip(psi,[1,-1,0,0,0,0,1,-1])]+[1,1])
A = types('abcdefg','ab ac bc ade afg bdf beg cdg cef')
B = types('abcdwxyz','wxyz cdz abz cdy bdx acx adw bcw aby')
assert sizes(9,A,[2]*3+[1]*4)==[6]*9
assert sizes(9,B,[3]*4+[2]*4)==[12]*9
base = ['2110001','1221011','2321111','3331112','3332222','4442222',
        '5552222','4553333','5663333']
for j, w in enumerate(base,2):
    witness(9,j,A,list(map(int,w)))
for s in [0,1]:
    witness(9,20*s+11,B,[5+9*s]*4+[3+6*s]*4)
C = [set(range(1,10))-set(map(int,z)) for z in
     '123 149 156 178 3589 3679 2457 2468 2579 3457'.split()]
for s in [1,2]:
    w = [6*s]*4+[9*s]*2+[9*s-1,9*s+1,1,1]
    witness(9,20*s+1,C,w)
    assert sizes(9,C,w) == [36*s+2]+[36*s+1]*8
eleven = types('ab123456cd','a15 a24 a36 b12 b36 b45 c134 c256 d146 d235 abcd')
no_pair(11,eleven)
assert sizes(11,eleven,[4,4]+[3]*6+[1]*2)==[18]*11
for r in range(2,842):
    for m in range(2,9):
        assert K(m,r)-2*(m-1)*r//m == (int(2*r%m==1)+int(
            (m==7 and r%7==5) or (m==8 and r%4==1)))
    for m in range(2,9):
        k = 2*(m-1)*r//m
        n = next((i for i in range(1,9) if k<K(i,r)),9)
        if r>=420:
            assert n == [3,3+(r%3!=2),5,5+(r%5!=3),7,7+(r%7 not in {4,5}),8+(r%4!=1)][m-2]
print('Exceptional witnesses, Table 2, critical slopes and eleven-row design passed.')
