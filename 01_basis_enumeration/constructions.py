"""Finite data for the nine-, ten-, eleven- and twelve-row lower bounds."""
from itertools import combinations, product
from fractions import Fraction as Q
if not __debug__: raise RuntimeError("Assertions must be enabled")
def verify(names,blocks,w,v,j):
    assert sum(w)==v and all(sum(w[names.index(u)] for u in b)==j for b in blocks)
    assert all(any(set(p)<=set(b) for b in blocks) for p in combinations(names,2))
    assert all(any(u not in b for b in blocks) for u in names)
    assert Q(3*(v-j),v)>Q(2*(len(blocks)-1),len(blocks))
    print(len(blocks),'rows, weight',v,'block weight',j,'coefficient',Q(3*(v-j),v))
    return [tuple(i+1 for i,b in enumerate(blocks) if u in b) for u in names]
A=verify("abcdefg","ab ac bc ade afg bdf beg cdg cef".split(),(2,2,2,1,1,1,1),10,4)
B=verify("abcdwxyz","wxyz cdz abz cdy bdx acx adw bcw aby".split(),(3,3,3,3,2,2,2,2),20,8)
T=[tuple(map(int,t)) for t in '123 149 156 178 3589 3679 2457 2468 2579 3457'.split()]
assert all(set(u)&set(v) for u,v in combinations(T,2))
def rows(M,y):return [sum(w for u,w in zip(M,y) if i not in u) for i in range(1,10)]
def J(r):return (9*r)//5+int(r%10 in (1,6,7))
assert all(any(J(i+d)-9*(i+d)//5!=J(i)-9*i//5 for i in range(2,12)) for d in range(1,10))
base=[(2,1,1,0,0,0,1),(1,2,2,1,0,1,1),(2,3,2,1,1,1,1),(3,3,3,1,1,1,2),
      (3,3,3,2,2,2,2),(4,4,4,2,2,2,2),(5,5,5,2,2,2,2),(4,5,5,3,3,3,3),(5,6,6,3,3,3,3)]
for j,y in enumerate(base,2):
    assert len(y)==len(A) and sum(y)==3*j-1 and min(rows(A,y))==J(j)-1
assert rows(A,[6]*3+[3]*4)==[18]*9
assert min(rows(B,[5]*4+[3]*4))==J(11)-1 and rows(B,[9]*4+[6]*4)==[36]*9
slope=[6]*4+[9]*4+[0,0]
offset=[0]*6+[-1,1,1,1]
assert sum(slope)==60 and sum(offset)==2 and min(a+b for a,b in zip(slope,offset))>=1
assert rows(T,slope)==[36]*9 and rows(T,offset)==[2]+[1]*8 and J(21)==38
print('All residue bases and linear increments verified. Ten-type witness checked symbolically.')
pairs=['ab','cd','ef']
match=[('gh','ij'),('gi','hj'),('gj','hi')]
ten=[''.join(x) for x in product(*pairs) if sum(u in 'bdf' for u in x)%2==0]
ten += [p+e for p,L in zip(pairs,match) for e in L]
verify('abcdefghij',ten,[2]*6+[1]*4,16,6)
verify('ab123456cd','a15 a24 a36 b12 b36 b45 c134 c256 d146 d235 abcd'.split(),[4,4]+[3]*6+[1,1],28,10)
points=list(product(range(3),repeat=2))
lines=[[p for p in points if (p[1]-s*p[0])%3==b] for s,b in points]
lines += [[p for p in points if p[0]==b] for b in range(3)]
verify(points,lines,[1]*9,9,3)
print("All construction checks passed.")
