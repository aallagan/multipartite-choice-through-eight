"""Independent checks for the displayed supports, exchange table, search flags and thresholds."""
from fractions import Fraction as F
from itertools import combinations as comb, permutations
from pathlib import Path
import re
if not __debug__:
    raise RuntimeError("Run python3 without -O")
def det(a):
    a=[list(map(F,r)) for r in a]
    d=1
    for i,row in enumerate(a):
        k=next(j for j in range(i,len(a)) if a[j][i])
        if k!=i:
            d=-d
            a[i],a[k]=a[k],a[i]
        d*=a[i][i]
        for j in range(i+1,len(a)):
            t=a[j][i]/a[i][i]
            a[j]=[r-t*s for r,s in zip(a[j],a[i])]
    return d
def k(m,r):
    return (m-1)*(2*r-1)//m+1+int((m==7 and r%7==5) or (m==8 and r%4==1))
def subsets(x):
    return (set(t) for l in range(len(x)+1) for t in comb(x,l))
def covers(U,types):
    return set.union(set(),*(types[i] for i in U))
def test(m,B,X,D,V):
    name='abcdefgh'[:m]
    R=[set(name)-set(b) for b in B]
    A=[[int(z in row) for z in name] for row in R]
    T={z:{i for i,row in enumerate(R) if z in row} for z in name}
    allrows=set(range(m))
    assert all(sum(a*b for a,b in zip(row,X))==D for row in A)
    assert all(sum(V[i] for i in t)==D for t in T.values())
    assert min(V)>0 and len({tuple(sorted(t)) for t in T.values()})==m
    t=2 if D==m-1 else 3
    assert abs(det(A))==({7:32,8:56}[m] if t==3 else m-1)
    assert F(sum(X),D*t)==F(m,2*(m-1))
    legal=[u for u in subsets(name) if covers(u,T)==allrows]
    assert min(map(len,legal))==t
    triples=[u for u in legal if len(u)==t]
    extra=dict(abc=4,abf=25,adg=5,aeh=5,bcf=1,bgh=9,cde=21)
    den=(m-1)**2 if t==2 else (48 if m==7 else 196)
    weights=[1+(extra.get(''.join(sorted(u)),0) if t==3 and m==8 else 0) for u in triples]
    assert sum(weights)*2*(m-1)==m*den
    for z,x in zip(name,X):
        assert sum(w for w,u in zip(weights,triples) if z in u)*D==den*x
    table='cd bd bc bd bc bc bc ad ac ac ad ac ac ab ab ab ad ad ab ab ac ac ab ac ac ad ad ac'.split()
    for i,(u,v) in enumerate(comb(name,2)):
        pairs=[set(z) for z in comb([a for a in name if a not in (u,v)],t-1)
               if set(z)|{u} in triples and set(z)|{v} in triples]
        assert pairs
        if m==8 and t==3:
            assert set(table[i]) in pairs
    slacks=[]
    for sig in subsets(allrows):
        if not sig:continue
        delta=min(len(z) for z in subsets(name) if sig|covers(z,T)==allrows)
        slack=D*(t-delta)-sum(V[i] for i in sig)
        if sig in T.values():assert slack==0 and t-delta==1
        else:
            assert slack>0
            slacks.append(slack)
            if m==7 and t==3 and slack==1:
                assert any(sum(row[j] for i,row in enumerate(A) if i in sig)%2 for j in range(m))
    print(m,t,'det',int(det(A)),'covers',len(triples),'min slack',F(min(slacks),D))
    if t==3:
        budget=[D*(3*r-1)-k(m,r)*sum(X) for r in range(2*m,3*m)]
        assert budget==([-4,1,-1,-3,-5,-7,-2] if m==7 else [-14,-20,-2,-8]*2)
        for l in range(4):
            if m==7:
                examples=[(7*l+5,[3*l+2]*7,[])]
            else:
                examples=[(8*l+5,[l*x+b for x,b in zip(X,[2]*6+[0,2])],[])]
                if l:examples.append((8*l+1,[l*x+b for x,b in zip(X,[1,-1,0,0,0,0,1,-1])],[{0,2,4,5},{0,3,4,5}]))
            for r,a,extras in examples:
                copies=[T[z] for z,q in zip(name,a) for _ in range(q)]+extras
                assert len(copies)==3*r-1 and min(sum(i in c for c in copies) for i in range(m))==k(m,r)-1
                assert all(u|v!=allrows for u,v in comb(copies,2))
    def matches(Y,den,rows):
        for perm in permutations(range(m)):
            if any(X[i]*den!=Y[p]*D for i,p in enumerate(perm)):continue
            if {sum(1<<p for p,b in zip(perm,row) if b) for row in A}==set(rows):return True
        return False
    return matches
tests={}
for m in range(3,9):
    tests[m]=[test(m,list('abcdefgh'[:m]),[1]*m,m-1,[1]*m)]
    for r in range(2,2000):
        assert k(m,r)-2*(m-1)*r//m==int((2*r)%m==1)+int((m==7 and r%7==5) or (m==8 and r%4==1))
tests[7].append(test(7,'abc ade afg bdf beg cdg cef'.split(),[1]*7,4,[1]*7))
tests[8].append(test(8,'abg abh cdgh efgh acf ade bce bdf'.split(),[4,4,3,3,3,3,2,2],14,[2,2,4,4,3,3,3,3]))
seen=set()
counts={}
for line in Path('eight.txt').read_text().splitlines():
    if line.startswith('s='):
        s,n,t=map(int,re.findall(r'\d+',line)[:3])
        counts[s,n]=t
    else:
        a,b=line.split(' X ')
        y,d=b.split(' / ')
        rows=list(map(int,a.split()[1:]))
        m=len(rows)
        ids=[j for j,f in enumerate(tests[m]) if f(list(map(int,y.split())),int(d),rows)]
        assert len(ids)==1 and (m,ids[0]) not in seen
        seen.add((m,ids[0]))
assert len(seen)==8
assert [counts[i,i] for i in range(3,9)]==[1,3,23,428,31394,9073340]
print('All eight flags accounted for.',sum(counts.values()),'visits.')
