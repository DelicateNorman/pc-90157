"""Exact determinant controls for sharp24.md, including non-real entries."""
from integer import plus, add, inner, norm, wedge, adjoint, comp, scale, conj
from split import matrix, mm, star, lin
from six import density
from math import comb
from itertools import combinations
from random import Random
rng=Random(345)
def picks(p,r):
    return [sum(1<<i for i in sub) for sub in combinations([i for i in range(24) if p>>i&1],r)]
def rand(d):
    return {sum(1<<i for i in rng.sample(range(24),d)):(rng.randrange(-5,6),rng.randrange(-5,6)) for _ in range(15)}
def cross(A,C,r):
    h=(0,0)
    for u in set(i for p in A for i in picks(p,r)):
        I={u:(1,0)}
        h=add(h,inner(wedge(adjoint(I,A),C),wedge(A,adjoint(I,C))))
    return h
for a,c in [(6,8),(6,10),(8,10)]:
    A,C=rand(a),rand(c)
    T=[inner(density(A,i),density(C,i))[0] for i in range(a+1)]
    for r in (1,2,4):
        s=cross(A,C,r)
        t=sum((-1)**i*comb(i,r)*T[i] for i in range(r,a+1))
        print(a,c,r,s,t)
        assert s==(t,0)

def maps(r):
    # Paired maximum in twelve orbitals, with phases. Leave inputs unnormalized.
    powers=[{0:(1,0)}]
    B={3<<(2*i):((1,0),(0,1),(-1,0),(0,-1))[i%4] for i in range(6)}
    for _ in range(3):powers.append(wedge(B,powers[-1]))
    A,C=powers[2:]
    AC=wedge(A,C)
    assert norm(AC)*norm(B)==sum(x*x for x in wedge(AC,B)[4095])
    def pack(X,Z):
        out={}
        for (I,J),val in matrix(X,r).items():
            for n,v in wedge({sum(1<<j for j in J):val},Z).items():
                H=tuple(j for j in range(12) if (n>>j)&1)
                plus(out,(H,I),v)
        return out
    V=pack(AC,powers[0])
    for X,Y in [(A,C),(C,A)]:
        H=pack(X,Y)
        M=mm(star(V),H)
        assert lin((norm(X),M))==lin((norm(AC),{k:conj(v) for k,v in density(X,r).items()}))
        if r>1:assert lin((norm(X),M))!=lin((norm(AC),density(X,r)))
    Bc=comp(B)
    D=density(Bc,r)
    assert norm(D)==sum((-1)**i*comb(10-i,r-i)*inner(density(B,i),density(Bc,i))[0]
                        for i in range(min(2,r)+1))
    if r==1:assert V==lin((1,pack(A,C)),(1,pack(C,A)))
    print("paired maps in twelve orbitals, r =",r,"entries",len(V))

for r in (1,2,4):maps(r)
