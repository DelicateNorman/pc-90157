"""Projected pair removal: rational bounds on six bands of the leading eigenvalue."""
from functools import cache
from fractions import Fraction as Q
from math import isqrt

S=10**9


def up(v):
    return Q(1+isqrt(v*S*S//1),S)


def ceil(v):
    return Q(-(-v*S//1),S)


@cache
def setup(m,H):
    assert 100<=m<=130 and H in (800,1000,1200,1400,1600,1800)
    C=[k-Q(k*(k-1),m) for k in range(17)]
    c=[Q(m,m-k+1) for k in range(17)]
    f=[c[k]*m/(m-k) for k in range(17)]
    D=15-Q(210,m-2)
    eps=Q(H,m*m)
    z=C[16]-eps
    assert C[16]>D>0 and 0<eps<C[16]-D
    C0=16-Q(240,m-1)
    b=1-Q(30,m-1)
    assert 0<b<1 and z>12 and (1+b)*z>C0
    r=1/(4*(z-1))
    assert 0<r<Q(1,2)
    p=(C0-z+(2*z-C0)*r)/(b+(1-b)*r)
    assert 0<p<1
    P=(15-Q(210,m-1))*p
    return C,c,f,D,eps,z,r,P


def box(m,H,x,i):
    C,c,f,D,eps,z,r,P=setup(m,H)
    assert 0<=i<128
    lo=i*eps/(128*(C[16]-D))
    hi=(i+1)*eps/(128*(C[16]-D))
    leftover=eps-(C[16]-D)*lo
    d=[Q(0)]*17
    d[16]=leftover/(1-lo)
    for k in range(16,1,-1):
        d[k-1]=d[k]*(1+Q(2,m-k))
    t=[up(f[k]*d[k]) for k in range(17)]
    B=Q(0)
    for k in range(2,17):
        assert C[k-1]-d[k-1]>C[k-2]
        assert C[k]-d[k]>0
        w=up(r)*t[k-1]+c[k-1]*up(C[k-1])*r*up(1+B*B)
        B=ceil(t[k]+c[k]*up(C[k])*w)
    A=up(1-lo)*B
    G=up(f[16]*leftover)+c[16]*up(r*P)
    N=up(min(C[16]*hi,5*hi+eps))
    assert z>D*hi
    scale=z/(z-D*hi)
    base=scale*N*(N+G)
    pivot=x-base-A*A
    det=pivot*(x-base-scale*G*(N+G))-A*A*hi
    assert pivot>0 and det>0,(m,H,x,i)
    return det


def prove():
    records=[]
    for H,X in [(800,20),(1000,24),(1200,28),(1400,32),(1600,37),(1800,42)]:
        lo,m,i=min((box(m,H,Q(X,10),i),m,i) for m in range(100,131) for i in range(128))
        records.append((H,m,i,int(lo*S)))
    assert 500*10<100**2
    return 31*6*128,records


if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    print(prove())
