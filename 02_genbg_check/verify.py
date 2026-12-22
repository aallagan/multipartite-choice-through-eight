"""Exact finite checks. Run with Python 3 and SymPy, without -O."""
from itertools import combinations,permutations
from pathlib import Path
from sympy import Matrix,ones,Rational as Q
from collections import defaultdict
import os
os.chdir(Path(__file__).resolve().parent)
if not __debug__: raise RuntimeError("assertions required")
def bits(s): return sum(1<<(ord(i)-97) for i in s)
def vectors(n):
    return [Matrix([(i>>j)&1 for j in range(n)]) for i in range(1<<n)]
def configs(n):
    yield [1<<i for i in range(n)], [1]*n,n-1
    if n==7: yield list(map(bits,'abc ade afg bdf beg cdg cef'.split())),[1]*7,4
    if n==8: yield list(map(bits,'abg abh cdgh efgh acf ade bce bdf'.split())),[4,4,3,3,3,3,2,2],14
def baseline(n,r):return (n-1)*(2*r-1)//n
for n in range(3,9):
    V=vectors(n)
    for b,X,D in configs(n):
        M=Matrix([[1-((r>>i)&1) for i in range(n)] for r in b])
        x=Matrix(X)/D
        assert M.det() and M*x==ones(n,1)
        t=2 if D==n-1 else 3
        covers=[j for j in range(1,1<<n) if all(j&~r for r in b)]
        assert min(j.bit_count() for j in covers)==t
        C=[j for j in covers if j.bit_count()==t]
        if t==2: y={j:Q(1,D*D) for j in C}
        elif n==7:
            assert len(C)==28
            y={j:Q(1,48) for j in C}
        else:
            assert len(C)==42
            y={j:Q(1,196) for j in C}
            for s,z in zip("abc abf adg aeh bcf bgh cde".split(),[4,25,5,5,1,9,21]):
                y[bits(s)]+=Q(z,196)
        assert sum((y[j]*V[j] for j in C),ones(n,1)*0)==x
        assert sum(y.values())==Q(n,2*(n-1))
        if t==2:continue
        for i,s in enumerate(('cd bd be bd be bd' if n==7 else 'cd bd bc bd bc bc bc').split(),1):
            assert (bits(s)|1) in C and (bits(s)|(1<<i)) in C
        inv=M.inv()
        assert ones(1,n)*inv*D==Matrix([[1]*7 if n==7 else [2,2,4,4,3,3,3,3]])
        stats=defaultdict(list)
        for v in V[1:]:
            if any(v==M[:,j] for j in range(n)):continue
            d=min(j.bit_count() for j in range(1<<n) if min(M*V[j]+v)>0)
            h=D*(3-d-sum(inv*v))
            assert h.is_integer and h>0
            stats[d].append(h)
            if n==7 and h==1:
                assert d==2 and sum(v)==3 and any(not z.is_integer for z in x-inv*v)
        data=[(min(stats[d]),len(stats[d])) for d in range(3)]
        assert data==([(5,1),(2,63),(1,56)] if n==7 else [(18,1),(6,123),(2,123)])
        budgets=[]
        for r in range(n,2*n):
            k=baseline(n,r)+1+int(r%7==5 if n==7 else r%4==1)
            budgets.append(D*(3*r-1-k*sum(x)))
        assert budgets==([-4,1,-1,-3,-5,-7,-2] if n==7 else [-14,-20,-2,-8]*2)
        print(n,data,budgets)
        if n==8:
            u=Matrix([1,-1,0,0,0,0,1,-1])
            cols=[V[53],V[57]]
            assert M*u+sum(cols,ones(n,1)*0)==ones(n,1)
            assert sum(u)==0 and min(M*Matrix(X)+M*u)>0
            assert all(min(i+j)==0 for i,j in combinations(cols+[M[:,k] for k in range(n)],2))
            assert list(M*Matrix([2]*6+[0,2]))==[10]+[8]*7
def check_design(weights,blocks):
    assert all(any({i,j}<=set(B) for B in blocks) for i,j in combinations(weights,2))
    sizes={sum(weights[i] for i in B) for B in blocks}
    assert len(sizes)==1
    assert (sum(weights.values()),next(iter(sizes)))=={9:(10,4),10:(16,6),11:(28,10)}[len(blocks)]
    print(len(blocks),3*(1-Q(sizes.pop(),sum(weights.values()))))
check_design(dict(zip('abc1234',[2]*3+[1]*4)), 'ab ac bc a12 a34 b13 b24 c14 c23'.split())
check_design(dict(zip('abcdef1234',[2]*6+[1]*4)), 'ace adf bcf bde ab12 ab34 cd13 cd24 ef14 ef23'.split())
check_design(dict(zip('ab123456cd',[4,4]+[3]*6+[1,1])), 'a15 a24 a36 b12 b36 b45 c134 c256 d146 d235 abcd'.split())
def identify(line,n):
    code,_,_,den,num=line.split()
    assert ord(code[0])-63==2*n
    z=iter(''.join(format(ord(c)-63,'06b') for c in code[1:]))
    rows=[0]*n
    for j in range(2*n):
        for i in range(j):
            if next(z)=='1':
                assert i<n<=j
                rows[j-n]|=1<<i
    a=[Q(int(c),int(den[2:])) for c in num[2:].split(',')]
    for idx,(b,X,D) in enumerate(configs(n)):
        x=[Q(c,D) for c in X]
        if sorted(a)!=sorted(x):continue
        for p in permutations(range(n)):
            if any(a[i]!=x[p[i]] for i in range(n)):continue
            if sorted(sum(1<<p[i] for i in range(n) if not (r>>i)&1) for r in rows)==sorted(b):return idx
    raise ValueError(line)
for n,expected in enumerate([(1,1),(4,3),(41,24),(1577,450),(248774,33071),(156196284,9505819)],3):
    seen=[]; G=A=0
    for s in range(3,n+1):
        for part in range(8 if s==n==8 else 1):
            p=Path(f'results/{n}-{s}-{part}')
            g,a,c=[int(t.split('=')[1]) for t in p.with_suffix('.log').read_text().split()[:3]]
            lines=p.with_suffix('.flags').read_text().splitlines()
            assert len(lines)==a-c
            seen.extend(identify(line,n) for line in lines)
            G+=g; A+=a
    assert (G,A)==expected and sorted(seen)==list(range(len(list(configs(n)))))
    print(n,G,A,len(seen))
print('All checks passed.')
