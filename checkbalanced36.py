"""Exact checks on complex determinants and on the complete paired trials."""
from fractions import Fraction as Q
from math import comb as C
from integer import norm, adjoint, wedge, inner, mult
from six import density, basis
from split import subsets
from verifybalanced36 import rows

def metrics(P):
    d = len(P)-1
    F = sum((-1)**i * x for i,x in enumerate(P))
    S = sum((-1)**i * C(d-i,2)*x for i,x in enumerate(P))
    return F,S

def trial(k):
    d,m = 2*k,3*k
    # R_i(I,J) vanishes unless the same singletons occur on the same
    # orbitals of I and J. Each compatible completion has the same sign.
    # r whole pairs on each side, l singletons and j common whole pairs.
    def purity(i):
        q = 0
        for r in range(i//2+1):
            l = i-2*r
            if l+r>k: continue
            for j in range(r+1):
                q += (C(m,l)*2**l*C(m-l,r)*C(r,j)*C(m-l-r,r-j)
                      *C(m-l-2*r+j,k-l-r)**2)
        return Q(q,C(m,k)**2)
    P = [purity(i) for i in range(d+1)]
    assert P==P[::-1] and P[0]==1 and P[1]==Q(d,3)
    F,S = metrics(P)
    assert F==Q(C(d,k)**2,C(m,k))
    # On the m whole pairs, common diagonal D and off-diagonal E;
    # on two singletons the matrix is h times the identity.
    D = Q(C(m-1,k-1),C(m,k))
    E = Q(C(m-2,k-1),C(m,k))
    h = Q(C(m-2,k-2),C(m,k))
    U = D+(m-1)*E
    assert D-E==h and U==Q(d+1,3)
    a = Q(1,3)
    assert P[2]==U**2+(C(2*m,2)-1)*h**2
    assert S==F*(U**2/(U+a)+(C(2*m,2)-1)*h**2/(h+a))
    assert S!=F*(U**2/(U+a)+(C(2*m,2)-2)*h**2/(h+a))
    print(k,"paired F, S", F, S, "spectrum", U,h)

def sparse(k):
    d,N = 2*k,6*k
    # Two partitions of the orbitals into d-subsets, all with phases.
    # No two distinct determinants have only one orbital exchanged.
    masks = [((1<<d)-1)<<(d*j) for j in range(3)]
    blocks = [sum(1<<i for i in range(j,N,3)) for j in range(3)]
    phases = [(1,0),(0,1),(-1,0),(0,-1),(1,0),(0,1)]
    for m in (3,6):
        X = dict(zip((masks+blocks)[:m], phases))
        assert norm(X)==m
        P = [Q(norm(density(X,i)),m*m) for i in range(k+1)]
        assert P[1]==Q(d,3)
        F,S = metrics(P+P[-2::-1])
        assert F==Q(norm(wedge(X,X)),m*m)
        G = subsets(N,2)
        def eval_g(g):
            return norm(wedge(adjoint(g,X),X))
        assert S==Q(sum(eval_g(basis(i)) for i in G),m*m)
        pairs = list(zip(G[::2],G[1::2]))
        total = sum(eval_g({i:(3,0),j:(0,4)})+eval_g({i:(0,4),j:(3,0)})
                    for i,j in pairs)
        if len(G)%2: total += 25*eval_g(basis(G[-1]))
        assert total==25*S*m*m
        if m==3:
            assert F==Q(4,3)
            top = (1<<N)-1
            assert norm(wedge(wedge(X,X),X))==36
            scalar = wedge(wedge(X,X),X)[top]
            g = {masks[0] & 3:(3,0), 3<<d:(0,4)}
            H = wedge(g,adjoint(g,X))
            assert mult(scalar,inner(X,H))==tuple(m*u for u in wedge(wedge(X,X),H)[top])
            assert adjoint(g,X)!=adjoint(g,X,wrong=True)
            assert norm(wedge(g,X))-norm(adjoint(g,X))==25*m//3
        print(k,"sparse",m,"F, S",F,S)
if __name__=="__main__":
    for k in rows:
        trial(k)
        if k>=5: sparse(k)
