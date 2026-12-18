"""Exact determinant controls for upper28.md, including non-real entries."""
from integer import plus, add, inner, norm, wedge, adjoint, comp, scale, conj
from split import matrix, mm, star, lin
from six import density
from math import comb
from itertools import combinations
from random import Random
rng=Random(455)
def picks(p,r):
    return [sum(1<<i for i in sub) for sub in combinations([i for i in range(28) if p>>i&1],r)]
def rand(d):
    return {sum(1<<i for i in rng.sample(range(28),d)):(rng.randrange(-5,6),rng.randrange(-5,6)) for _ in range(6)}
def cross(A,C,r):
    h=(0,0)
    for u in set(i for p in A for i in picks(p,r)):
        I={u:(1,0)}
        h=add(h,inner(wedge(adjoint(I,A),C),wedge(A,adjoint(I,C))))
    return h
for a,c in [(6,10),(6,12),(10,10),(10,12),(10,14)]:
    A,C=rand(a),rand(c)
    A[(1<<a)-1]=(2,-3)
    C[((1<<c)-1)<<(a-8 if a>=8 else 0)]=(-3,5)
    if a==c:C=A
    T=[inner(density(A,i),density(C,i))[0] for i in range(a+1)]
    for r in (1,2,4,6,8):
        if r>a:continue
        s=cross(A,C,r)
        t=sum((-1)**i*comb(i,r)*T[i] for i in range(r,a+1))
        if r==min(8,a):print("cross",a,c,r,t)
        assert s==(t,0)


from fractions import Fraction as Q
from functools import lru_cache

def choose(a,b):return comb(a,b) if a>=b>=0 else 0

def val(k,r,l):
    return Q(choose(14-k+l,l)*choose(14-r+l,k-r+l),comb(14,k))

@lru_cache(None)
def mix(i,j,r):
    return sum((choose(28,r-2*l)-choose(28,r-2*l-2))*val(i,r,l)*val(j,r,l)
               for l in range(max(0,r-14),1+r//2))

def testpair(i,j,k):
    N=comb(14,i)*comb(14,j)*comb(14,k)
    F=Q((comb(14,i)*comb(14-i,j))**2,N)
    for x,y,z in set(permutations([i,j,k])):
        def S(a,b,r):
            return sum((-1)**l*choose(2*b-l,r)*mix(a,b,l) for l in range(2*min(a,b)+1))
        assert S(x,y,0)==F
        for w in [i,j,k]:
            for r in range(1,min(x,w)+1):
                L=Q(comb(x+y,x-r)**2*comb(14,x+y),comb(14,x-r)*comb(14,y+r))
                assert F*mix(x,w,2*r)<=L*S(y,w,2*(w-r))
        # S(y,w,2*(w-r)) is the trace against the hole reduction of y.
        for r in (1,2,4,6,8):
            if r>2*min(x,z):continue
            assert mix(14-y,x,r)==S(y,x,2*x-r)
            assert mix(14-y,14-y,r)==sum((-1)**l*comb(28-2*y-l,r-l)*S(y,y,2*y-l)
                                          for l in range(min(2*y,r)+1))
        assert mix(14-y,x,2)>0
    print("trial",i,j,k,F)



from itertools import permutations
for k in [(3,5,6),(4,5,5),(2,3,9),(2,4,8),(2,5,7),(2,6,6),(3,3,8),(4,4,6),(3,4,7)]:
    testpair(*k)
