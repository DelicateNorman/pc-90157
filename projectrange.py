"""Two one-orbital steps at once, as identities of integer polynomials."""
from fractions import Fraction as R
from math import comb as C, prod


def poly(roots):
    # Product of (2m - c) for c in roots, ascending coefficient order.
    out=[1]
    for c in roots:
        out=[2*x-c*y for x,y in zip([0]+out,out+[0],strict=True)]
    return out


def compare(r):
    k=14-r
    a,b=2*r,2*k
    # g(m)/g(m-1), where g=f/H up to a constant.  Odd and
    # even roots correspond to H and f respectively.
    p=list(range(b,a+b))
    q=list(range(a))
    inc=lambda s:[x+2 for x in s]
    P=p+inc(q)
    Q=q+inc(p)
    U=[a,b,a+1,b+1]
    V=[0,1,a+b,a+b+1]
    assert poly(P+V)==poly(Q+U)
    assert a+b+1<2*316
    h=prod(R(630-i,630-i-b) for i in range(1,a,2))
    assert h<R(47,40)
    for m in (315,316,317,500,1000):
        g=prod(R(2*m-i-b,2*m-i) for i in range(a))
        z=prod(R(2*m-i,2*m-i-b) for i in range(1,a,2))
        assert z>1 and (z==h if m==315 else z<h)
        assert z*g==R(C(m-k,r),C(m,r))
    # An endpoint one unit below the advertised bound is too small.
    assert h>R(46,40)
    print(r,k,'two-step identity, degree',len(P)+len(V),'H(315)',h)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for i in (6,7):compare(i)
