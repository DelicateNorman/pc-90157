"""Independent active-set comparison on closed cells."""
from replaysectorsrange66 import Rat as F,LIST
from rangeparams66 import gain
from replayprofile14 import tangent as make_tangent
from math import isqrt
from fractions import Fraction
from functools import cache
tangent=cache(make_tangent)
DEN=2**46
def upper(x):
    assert x>=0
    return F(isqrt(int(x*DEN**2))+1,DEN)
def rational(x):
    return Fraction(int(x.numerator),int(x.denominator))

@cache
def sectors(m,n):
    b=m-n
    out=[]
    for a in range(b):
        r=F(30-n-2*a,2)
        base=max(t*(n+1-u-t)-r*(w-F(32*b,m))
           for w in range(2*b+1) for t in range((32-w)//2+1)
           for u in [32-w-2*t] if u+t<=n)
        out.append((base,F(2*b*n,m)*r**2))
    return out

def steeper(t):
    i=0;v=[];m=len(t)-1
    while i<m:
        a,j=max(((t[h]-t[i])/(h-i),h) for h in range(i+1,m+1))
        v.extend([a]*(j-i));i=j
    assert len(v)==m and min(v)>=0
    return v

def profile(m,z,h):
    d=F(16*(m-15),m)-F(h,m*m)
    gamma=F(z,1000)
    bound=tangent(m,rational(d))
    table={m-b:(p,t)for dim,b,t,p in LIST if dim==m}
    k=min(table)
    U=[F(0)]
    for j in range(1,m+1):
        u=upper(gamma*(m-j)/(2*j*m))
        limits=[]
        if j>k:limits.append(upper(F(gain[m],100)))
        else:
            p=F(16,m)+u
            f=F(bound(rational(p))) if p<=F(13,25) else F(m-16,4*(m-15))/(d-1)
            limits.append(j*upper(d*f))
            if j>=30:
                for i,(base,_) in enumerate(sectors(m,j)):
                    limits.append(upper(base+(j+2*i-30)*j*u))
        if j in table:
            P,t=table[j]
            limits.append(upper((P+t*j*u)/100))
        U.append(min(limits))
    def visit(l,r,depth=0):
        v=steeper([min(y,U[k]+(j-k)*(l if j<k else r))for j,y in enumerate(U)])
        if sum(x*x for x in v)<d:return 1
        assert depth<22
        mid=(l+r)/2
        return visit(l,mid,depth+1)+visit(mid,r,depth+1)
    return visit(F(0),U[k]/k)
