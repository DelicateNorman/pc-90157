"""Exact mixed-moment and equality diagnostics, independent of the box certificates."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from random import Random
from integer import inner, adjoint, wedge, norm, sgn
from six import basis, density
from split import subsets

pairs=[3<<(2*i) for i in range(10)]
def moment(X,Y):
    n=norm(X)*norm(Y)
    T=[]
    for j in range(5):
        r,i=inner(density(X,j),density(Y,j))
        assert not i
        T.append(Q(r,n))
    F=Q(norm(wedge(X,Y)),n)
    S=Q(sum(norm(wedge(X,adjoint(basis(g),Y))) for g in subsets(20,2)),n)
    assert T[4]==Q(norm(adjoint(X,Y)),n)
    assert T[4]>0 and 16*T[4]<=18*T[3]
    assert F==1-T[1]+T[2]-T[3]+T[4]
    assert S==12-7*T[1]+3*F+3*T[2]-2*T[4]
    assert S!=12-7*T[1]+3*F+3*T[2]+2*T[4]
    print("squared product, S and third-order slack",F,S,T[3]-Q(8,9)*T[4])
    return F

def examples():
    rng=Random(235)
    X,Y=[{i:(rng.randint(-3,3),rng.randint(-3,3)) for i in rng.sample(subsets(20,k),157)} for k in (4,6)]
    assert moment(X,Y)<Q(14,3)
    assert adjoint(X,Y)!=adjoint(X,Y,True)
    # Common orbital phases; complementary unions have a constant phase.
    phases=[(1,0),(0,1),(-1,0),(0,-1)]
    X,Y,Z=[{sum(pairs[j] for j in S):phases[sum(S)%4]
            for S in combinations(range(10),i)} for i in (2,3,5)]
    F=moment(X,Y)
    assert F==Q(14,3)
    for A,B in [(X,Y),(X,Z),(Y,Z)]:
        assert norm(wedge(A,B))==F*norm(A)*norm(B)
    for g in [basis(i) for i in subsets(20,2)]+[dict(zip(pairs,phases*3))]:
        k=wedge(g,X)
        for A,B in [(Y,Z),(Z,Y)]:
            assert norm(wedge(k,B))*norm(A)==F*norm(adjoint(g,A))*norm(X)*norm(B)
    print("all three cuts and both transfers on 191 directions passed")

def blocks():
    full=(1<<20)-1
    X=[i|j for i,j in combinations(pairs,2)]
    def doubles(i):
        return sum(i&p==p for p in pairs)
    top,rows,cols = {},Counter(),Counter()
    for i in subsets(20,6):
        row = {}
        b = doubles(i)
        for p in X:
            if not i&p:
                j = full^(i|p)
                assert doubles(j)==b+2
                row[j] = sgn(p,i)*sgn(p|i,j)
                cols[j] += 1
        assert len(row)==comb(4+b,2)
        rows[len(row)] += 1
        if b==3:
            assert set(row.values())=={1}
            top[i] = set(row)
    assert len(top)==120
    assert all(cols[j]==comb(doubles(j),2) for j in subsets(20,10))
    seen = {next(iter(top))}
    while len(seen)<len(top):
        nxt = {j for j in top if any(top[j]&top[i] for i in seen)}
        assert len(nxt)>len(seen)
        seen = nxt
    print("row counts",sorted(rows.items()),"columns",comb(20,10),"top connected")

if __name__=="__main__":
    examples()
    blocks()
