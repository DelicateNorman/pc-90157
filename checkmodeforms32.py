"""Exact threshold examples and direct exterior-algebra tests in smaller degree."""
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from integer import plus, add, inner, norm, wedge, adjoint, scale, conj, mult


def boundary(m):
    # Superpose a paired 32-form on m-1 pairs and a determinant with 32 singles.
    C=16-Q(240,m)
    small=16-Q(240,m-1)
    v=Q(240,(m-1)*(m-2))
    d=C-Q(600,m*m)
    cut=d-Q(3,200)
    for i in (-1,0,1):
        p=cut/small+Q(i,10**12)
        assert 0<p<1
        a=p*small
        other=p*v+1-p
        assert 0<other<Q(8,5)<a<d
        assert (a>cut)-(a<cut)==i and C-a<Q(31,1000)
    assert 15-Q(210,m-2)<cut
    return 3


def cases(m,n):
    P=[3<<(2*i) for i in range(m)]
    def pure(J):return all(J&p in (0,p) for p in P)
    def mask(I):return sum(1<<i for i in I)
    c=Q(m,m-n+1)
    rng=Random(7119+n)
    def z():return rng.randrange(-3,4),rng.randrange(-3,4)
    w=[Q(1,4)]*7+[Q(3,4)]
    assert len(w)==m and sum(t*t for t in w)==1
    g={p:(x,0) for p,x in zip(P,w)}
    h={mask(I):z() for I in combinations(range(2*m),2)}
    # Project the pair part off g.
    beta=inner(g,h)
    for i,p in enumerate(P):plus(h,p,scale(beta,-w[i]))
    assert inner(g,h)==(0,0)
    hp={j:a for j,a in h.items() if pure(j)}
    ho={j:a for j,a in h.items() if not pure(j)}
    X={mask(I):z() for I in combinations(range(2*m),2*n)}
    Y={j:a for j,a in X.items() if pure(j)}
    U={j:a for j,a in X.items() if not pure(j)}
    V=adjoint(g,Y)
    L=norm(V)
    Z=0
    err=0
    M=0
    C=Q(n,m)*(m-n+1)
    assert norm(adjoint(g,U))<=Q((n-1)*(m-n),m-2)*norm(U)
    assert norm(adjoint(g,X))==L+norm(adjoint(g,U))
    assert all(pure(t) for t in V)
    direct=adjoint(hp,Y)
    for J in combinations(range(m),n-1):
        t=sum(P[i] for i in J)
        v=V.get(t,(0,0))
        z=sum(w[i]**2 for i in J)
        Z+=z*norm({t:v})
        M+=(z-Q(n-1,m))**2*norm({t:v})
        r={P[i]:add(Y.get(t+P[i],(0,0)),scale(v,-c*w[i]))
           for i in range(m) if i not in J}
        err+=norm(r)
        assert inner(g,r)==scale(v,1-c*(1-z))
        miss=inner(hp,{P[i]:(w[i],0) for i in J})
        assert direct.get(t,(0,0))==add(inner(hp,r),scale(mult(miss,v),-c))
    assert err==n*norm(Y)-2*c*L+c*c*(L-Z)
    assert c*c*M<=err<=(c+c*c*C/(m-n))*(C*norm(Y)-L)
    assert norm(wedge(g,V))==L+norm(adjoint(g,V))-2*Z
    assert norm(adjoint(g,V))<=(m-n+2)*Z
    assert Z*norm(Y)*(m-n)>=L*(L-norm(Y))
    assert all(not pure(t) for t in adjoint(hp,U))
    assert all(not pure(t) for t in adjoint(ho,Y))
    assert norm(adjoint(ho,Y))==sum(norm({j:a})*sum(norm({u:b}) for u,b in Y.items()
                                        if j&u==j) for j,a in ho.items())
    cross={t:b for t,b in adjoint(ho,U).items() if pure(t)}
    assert 0<norm(cross)<=norm(ho)*norm(U)
    assert adjoint(hp,Y,wrong=True)!=direct
    # Two singles can give equality in the cross-block bound.
    t=sum(P[2:n+1])
    assert norm(adjoint({5:(0,1)},{t+5:(1,0)}))==1
    return len(Y),len(U),len(cross)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('boundary and perturbations',sum(boundary(m) for m in range(195,221)))
    for n in (2,3,4):
        print('degree',2*n,'pure, other, crossing outputs',cases(8,n))
