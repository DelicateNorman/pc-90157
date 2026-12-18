"""Exact determinant controls for sharp26.md, including non-real entries."""
from integer import plus, add, inner, norm, wedge, adjoint, comp, scale, conj
from split import matrix, mm, star, lin
from six import density
from math import comb
from itertools import combinations
from random import Random
rng=Random(135)
def picks(p,r):
    return [sum(1<<i for i in sub) for sub in combinations([i for i in range(26) if p>>i&1],r)]
def rand(d):
    return {sum(1<<i for i in rng.sample(range(26),d)):(rng.randrange(-5,6),rng.randrange(-5,6)) for _ in range(6)}
def cross(A,C,r):
    h=(0,0)
    for u in set(i for p in A for i in picks(p,r)):
        I={u:(1,0)}
        h=add(h,inner(wedge(adjoint(I,A),C),wedge(A,adjoint(I,C))))
    return h
for a,c in [(6,8),(6,14),(8,10),(10,10)]:
    A,C=rand(a),rand(c)
    if a==c:C=A
    T=[inner(density(A,i),density(C,i))[0] for i in range(a+1)]
    for r in (1,2,4,6):
        s=cross(A,C,r)
        t=sum((-1)**i*comb(i,r)*T[i] for i in range(r,a+1))
        if r==6:print("cross",a,c,r,t)
        assert s==(t,0)


from fractions import Fraction as Q
from functools import lru_cache

def choose(a,b):return comb(a,b) if a>=b>=0 else 0

def val(k,r,l):
    return Q(choose(13-k+l,l)*choose(13-r+l,k-r+l),comb(13,k))

@lru_cache(None)
def mix(i,j,r):
    return sum((choose(26,r-2*l)-choose(26,r-2*l-2))*val(i,r,l)*val(j,r,l)
               for l in range(max(0,r-13),1+r//2))

def testpair(i,j,k):
    N=comb(13,i)*comb(13,j)*comb(13,k)
    F=Q((comb(13,i)*comb(13-i,j))**2,N)
    for x,y,z in set(permutations([i,j,k])):
        def S(a,b,r):
            return sum((-1)**l*choose(2*b-l,r)*mix(a,b,l) for l in range(2*min(a,b)+1))
        assert S(x,y,0)==F
        for w in [i,j,k]:
            for r in range(1,min(x,w)+1):
                L=Q(comb(x+y,x-r)**2*comb(13,x+y),comb(13,x-r)*comb(13,y+r))
                assert F*mix(x,w,2*r)<=L*S(y,w,2*(w-r))
        # S(y,w,2*(w-r)) is the trace against the hole reduction of y.
        for r in (1,2,4,6):
            if r>2*min(x,z):continue
            assert mix(13-y,x,r)==S(y,x,2*x-r)
            assert mix(13-y,13-y,r)==sum((-1)**l*comb(26-2*y-l,r-l)*S(y,y,2*y-l)
                                          for l in range(min(2*y,r)+1))
        assert mix(13-y,x,2)>0
    print("trial",i,j,k,F)

def high():
    # The self-pair of a sixteen-form starts at j=6.
    A=rand(16)
    A[65535]=(1,1)
    A[65535<<10]=(2,-1)
    m=[]
    for j in range(7):
        s=sum(norm(wedge(A,adjoint({p:(1,0)},A))) for p in set(q for mask in A for q in picks(mask,j)))
        m.append(Q(s-sum(comb(16-i,16-j)*comb(32-j-i,16-j)*m[i] for i in range(j)),comb(32-2*j,16-j)))
    assert m[:6]==[0]*6 and m[-1]>0
    print('16+16: first nonzero mass',6,m[-1])

from itertools import permutations
for ks in [(2,3,8),(2,4,7),(2,5,6),(3,3,7),(3,4,6),(3,5,5),(4,4,5)]:testpair(*ks)
high()
