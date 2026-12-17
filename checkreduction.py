"""Independent determinant and spin tests for reduction24.md."""
from itertools import combinations
from math import comb
from fractions import Fraction as Q
from random import Random
from integer import sgn, plus, mult, norm, inner, wedge, adjoint
from six import density
from verifyreduction import moments, F0

def transferred(A,B,l):
    # Expand the two-copy move using all subsets of the second determinant.
    full={}
    for mask,y in B.items():
        for S in combinations([i for i in range(24) if mask>>i&1],l):
            part=sum(1<<i for i in S)
            rest=mask^part
            sign=sgn(part,rest)
            for T,x in A.items():
                if T&part:continue
                z=mult(x,y)
                a=sign*sgn(part,T)
                plus(full,(part|T,rest),(z[0]*a,z[1]*a))
    return norm(full)

def test(A,B):
    p,q=(next(iter(W)).bit_count() for W in (A,B))
    n=norm(A)*norm(B)
    spin=[0]*(p+1)
    for j in range(p+1):
        l=q-j
        s=Q(transferred(A,B,l),n)
        spin[j]=(s-sum(comb(q-i,l)*comb(p-i+l,l)*spin[i] for i in range(j)))/comb(p-j+l,l)
    assert min(spin)>=0 and sum(spin)==1
    if A==B:assert sum(spin[1::2])==0
    else:assert sum(spin[1::2])>0
    terms=[moments(p,q,j) for j in range(p+1)]
    assert sum(w*f for w,(_,_,f) in zip(spin,terms))==Q(norm(wedge(A,B)),n)
    for i in range(6):
        a,b=inner(density(A,i),density(B,i))
        assert b==0 and sum(w*t[i] for w,(t,_,_) in zip(spin,terms))==Q(a,n)
    print("degrees",p,q,"nonzero weights",sum(w>0 for w in spin),"odd mass",sum(spin[1::2]))

def run():
    rng=Random(336)
    def rand(d):
        return {sum(1<<i for i in rng.sample(range(24),d)):
                (rng.randrange(-4,5),rng.randrange(-4,5)) for _ in range(8)}
    A,B=rand(6),rand(12)
    A[63]=(2,-1)
    B[4095]=(3,4)
    B[4095<<12]=(1,-2)
    B[4095<<6]=(1,3)
    assert adjoint(A,B)!=adjoint(A,B,True)
    for X,Y in [(A,A),(A,B),(B,B)]:test(X,Y)
    from balanced24 import paired
    X,Z=paired(3),paired(6)
    n=norm(X)*norm(Z)
    assert Q(norm(wedge(X,Z)),n)==F0
    p=Q(norm(density(X,2)),norm(X)**2)
    t,i=inner(density(X,2),density(Z,2))
    assert not i and p==Q(75,11) and Q(t,n)==Q(255,22)
    print("paired p and mixed overlap",p,Q(t,n))

if __name__=="__main__":
    run()
