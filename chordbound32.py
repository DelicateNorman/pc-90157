"""Singular-value exclusion on intervals A to F, 32 fermions, 130 <= m <= 195."""
from fractions import Fraction as Q
from math import isqrt
from functools import cache

S=10**9


def up(a):
    assert a>=0
    return Q(isqrt(a*S*S//1)+1,S)


@cache
def profile(m,H):
    assert 130<=m<=195 and H in (800,1150,1500,1800,2000)
    C=16-Q(240,m)
    D=15-Q(210,m-2)
    assert 15>C>D and 16*(m-16)>0
    eps=Q(H,m*m)
    L=C-eps
    c=Q(m,m-15)
    u=Q(15,m)
    C0=16-Q(240,m-1)
    b=1-Q(30,m-1)
    assert 0<b<1 and L>13 and (1+b)*L>C0
    r=1/(4*(L-1))
    assert 0<r<Q(1,2)
    p=(C0-L+(2*L-C0)*r)/(b+(1-b)*r)
    assert 0<p<1
    P=p*(15-Q(210,m-1))
    f=c+c*c*C/(m-16)
    assert 0<eps<C-D
    return C,D,eps,c,u,r,P,f


def box(m,H,x,i):
    assert 0<=i<160
    C,D,eps,c,u,r,P,f=profile(m,H)
    left=i*eps/(160*(C-D))
    right=(i+1)*eps/(160*(C-D))
    t=up(f*(eps-(C-D)*left))
    a=t+up(c*c*u*P+c*t*up(P))
    b=up(right)
    d=up(eps+(15-C)*right)
    e=up(C*right)+t+c*up(r*P)
    pivot=x-a*a-d*d
    determinant=pivot*(x-e*e-b*b)-(a*b+e*d)**2
    assert pivot>0 and determinant>0,(m,H,i)
    return determinant


def prove():
    results=[]
    for H,X in [(800,26),(1150,30),(1500,36),(1800,42),(2000,45)]:
        low,m,i=min((box(m,H,Q(X,10),i),m,i) for m in range(130,196) for i in range(160))
        results.append((H,m,i,int(low*S)))
    for m in range(130,196):
        assert 5+Q(500,m*m)<Q(51,10)
    return 5*66*160,results


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(prove())
