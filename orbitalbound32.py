"""Exact orbital residual and exclusion of a second large eigenvalue."""
from fractions import Fraction as Q
from math import isqrt,ceil

R=10**12

def up(x):
    assert x>=0
    return Q(1+isqrt(int(x*R**2)),R)


def bound(m,H):
    assert 70<=m<=100
    assert H in (700,840,970) or H in ((1110,1300,1600) if m<=82 else (1250,1700,2200))
    def C(i):return Q(i*(m+1-i),m)
    z=C(16)-Q(H,m*m)
    r=1/(4*(z-1))
    A=m*(C(16)-1+(1-Q(21,m))**2)/z
    l={16:z}
    t={}
    c={}
    for j in range(16,0,-1):
        b=l[j]
        assert C(j-1)<b<=C(j)
        if j==1:
            p=Q(0)
        else:
            assert b>1
            x=2*(b-1)/(up(A)+up(A-4*j*(b-1)/(j-1)))
            p=Q(int(R*max((b-1)/(m-j),x*x/(j-1))),R)
            l[j-1]=b-1+2*p
        assert 0<=p<1
        c[j]=1/(1-p)
        t[j]=up(j-c[j]*b)
    B=0
    for j in range(2,17):
        ratio=C(j-2)/l[j-1]
        assert 0<=ratio<1
        v=up(r)*t[j-1]+c[j-1]*up(C(j-1))*r*up(1+ratio*B**2)
        B=Q(ceil(R*(t[j]+c[j]*up(C(j))*v)),R)
    return B**2


def prove():
    from verifyorbital32 import spec,dims
    out=[]
    n=0
    for (r,b),(h,H,e) in spec.items():
        if H:
            x=Q(e,10)
            values=[]
            for m in dims(b):
                z=16-Q(240*m+H,m*m)
                assert Q(240,m*(m-1))<x<z
                u=bound(m,H)
                assert u<x,(b,m,float(u))
                values.append((u,m))
                n+=1
            v,m=max(values)
            out.append((H,m,ceil(v*10**8)))
    return n,out
