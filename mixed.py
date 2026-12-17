"""Consistency checks for mixed.md; these do not replace its exact certificate."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb

from integer import sgn, norm, wedge, adjoint
from six import density, basis
from split import subsets

def paired():
    P = [3 << (2*i) for i in range(9)]
    X,Y,Z = [{sum(S):(1,0) for S in combinations(P,j)} for j in (2,3,4)]
    F = Q(25,6)
    for A,B in [(X,Y),(X,Z),(Y,Z)]:
        assert Q(norm(wedge(A,B)),norm(A)*norm(B)) == F
    for g in [basis(i) for i in subsets(18,2)]+[{p:(1,0) for p in P}]:
        k = wedge(g,X)
        assert Q(norm(wedge(k,Y)),norm(X)*norm(Y)) == F*Q(norm(adjoint(g,Z)),norm(Z))
        assert Q(norm(wedge(k,Z)),norm(X)*norm(Z)) == F*Q(norm(adjoint(g,Y)),norm(Y))

    full = (1<<18)-1
    def doubles(i):
        return sum(i&p==p for p in P)
    top,rows,cols = {},Counter(),Counter()
    for i in subsets(18,6):
        row = {}
        b = doubles(i)
        for p in X:
            if not i&p:
                j = full^(i|p)
                assert doubles(j)==b+1
                row[j] = sgn(p,i)*sgn(p|i,j)
                cols[j] += 1
        assert len(row)==comb(3+b,2)
        rows[len(row)] += 1
        if b==3:
            assert set(row.values())=={1}
            top[i] = set(row)
    assert len(top)==84
    assert all(cols[j]==comb(1+doubles(j),2) for j in subsets(18,8))
    seen = {next(iter(top))}
    while len(seen)<len(top):
        nxt = {j for j in top if any(top[j]&top[i] for i in seen)}
        assert len(nxt)>len(seen)
        seen = nxt
    print("paired transfers passed; row counts",sorted(rows.items()),"columns",comb(18,8),"top connected")

def noncommuting():
    # This test of (8)-(9) uses NumPy numerical linear algebra. Use an actual
    # four-form with unoccupied orbitals, and any positive R <= H; do not
    # assume that R in this isolated matrix test is a physical reduction.
    import numpy as np
    from numpy.linalg import eigh,norm as fro
    rng=np.random.default_rng(234)
    pairs=list(combinations(range(18),2))
    masks=subsets(18,2)
    X={i:(int(rng.integers(-2,3)),int(rng.integers(-2,3))) for i in subsets(10,4)}
    N=norm(X)
    def dense(d):
        return np.array([[complex(*d.get((i,j),(0,0))) for j in pairs] for i in pairs])/N
    U=dense(density(X,2))
    # Construct H as an actual Gram matrix of g -> gX.
    cols=[wedge(basis(i),X) for i in masks]
    supp=sorted(set().union(*cols))
    W=np.array([[complex(*v.get(i,(0,0))) for v in cols] for i in supp])/np.sqrt(N)
    star=lambda A:A.conj().T
    H=star(W)@W
    D=np.eye(len(U))+U-H
    assert fro(U@D-D@U)>1.e-4
    assert fro(D[-1])<1.e-10
    H0,W0=eigh(H)
    assert min(H0)>-1.e-10
    root=(W0*np.sqrt(np.maximum(0,H0)))@star(W0)
    R=(root*rng.random(len(U)))@root
    x,V=eigh(U)
    x=np.maximum(0,x)
    diag=lambda A:np.diag(star(V)@A@V).real
    t,y=diag(D),diag(R)
    exact=np.trace(D@R).real
    discrepancy=abs(t@y-exact)
    assert discrepancy>1.e-6
    ell=.8*np.sqrt(x/(1+x))
    L=(V*ell)@star(V)
    left=np.trace((U-D/5)@R).real
    assert left<=np.sum((x-.4*ell)*y-ell**2/5)+16/125*13.5
    for delta in [1,1/30,1/1000]:
        C=D+delta*np.eye(len(D))
        inv=np.linalg.inv(C)
        assert np.sum(x/(t+delta))<=np.trace(inv@U).real+1.e-9<=13.5+2.e-9
        assert np.trace(L@inv@L@C).real>=ell@ell-1.e-9
        lhs=np.trace((U-C/5)@R).real
        mid=np.trace((U-.4*L+.2*L@inv@L)@R).real
        bound=(x-.4*ell)@y+.2*((.64*np.trace(inv@U)+delta*np.trace(inv@L@L)).real-ell@ell)
        assert lhs<=mid+1.e-9<=bound+2.e-9
    print("noncommuting trace tests passed including zero occupations; diagonal substitution error %.6g"%discrepancy)

if __name__=="__main__":
    paired()
    noncommuting()
