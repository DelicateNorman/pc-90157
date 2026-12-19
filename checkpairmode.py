"""Polynomial identities, direct projections and exact paired eigenmode tests."""
from fractions import Fraction as Q
from math import comb
from itertools import combinations,product
from checkshortpower32 import check
from shortpower32 import expand,KERNEL,certificate
from replayshortpower32 import COEF,expression,positive
from checkunequal32 import reject


def identity():
    n=0
    # Tensor interpolation. Each side has degrees <= (3,6,2).
    for i,j,k in product(range(4),range(7),range(3)):
        t,p,y=Q(i,4),Q(j,6),1+k
        den=y*y*(t+(1-t)*p)-(2*y-1)*p*p
        H=(1+t)*den-8*(y-1)*(p+t*y)*p*(1-p)
        L=9+t-8*p
        U=4*p*p-5*(1+t)*p+4*t
        assert L*H==(p*L+U*y)**2+(1-p)*(p+t)*(4*p+t-3)**2*y*y
        n+=1
    return n


def exact(q,odd):
    # Direct signed determinant contractions on paired powers and on
    # their products with one occupied spectator orbital.
    m=2*q
    pairs=[(2*i,2*i+1) for i in range(m)]
    spectator=(2*m,) if odd else ()
    terms={tuple(i for j in S for i in pairs[j])+spectator for S in combinations(range(m),q+1)}
    assert len(terms)==comb(m,q+1)
    removed={}
    for I in terms:
        for P in pairs:
            if set(P)<=set(I):
                J=tuple(a for a in I if a not in P)
                removed[J]=removed.get(J,0)+(-1)**sum(a>b for a in P for b in J)
    out={}
    for I in terms:
        for P in combinations(I,2):
            J=tuple(a for a in I if a not in P)
            out[P]=out.get(P,0)+removed.get(J,0)*(-1)**sum(a>b for a in P for b in J)
    y=Q(q+1,2)
    assert all(out.get(P,0)==(P in pairs)*len(terms)*y for P in combinations(range(2*m+2*odd),2))
    assert (y-1)/m==Q(q-1,4*q)
    assert (y-1)/m>Q(q-1,4*q)-Q(1,10**9)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for q,odd in product(range(2,6),range(2)):exact(q,odd)
    print('identity nodes, direct saturations',identity(),8)
    n=0
    for m in (38,39):
        p=expand(KERNEL,m)
        assert p==expression(COEF,m)
        cases=[([i,m-i],[1,0]) for i in [1,2,3,m//2]]
        cases+=[([2,8,m-10],[6,-7,1]),([1,6,12,m-19],[14,5,-1,0]),
                ([5,7,9,m-21],[3,-5,11,2]),([2,3,8,9,m-22],[1,6,-11,8,2])]
        stats=[check(m,g,x,p) for g,x in cases]
        print('contrasts',m,len(cases),len(p),*map(sum,zip(*stats)))
        p[()]-=Q(1,50)
        n+=reject(certificate,p)+reject(positive,p)
    print('rejected perturbed polynomials',n)
