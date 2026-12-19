"""Independent active-set comparison on closed cells."""
from replaysectors86 import Rat as F,LIST
from replayprofile14 import tangent
from math import isqrt
from fractions import Fraction
from functools import cache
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

def setup(d,g,a,b):
    bound=tangent(43,rational(d))
    R=g/2
    m=43
    h=max(0,a,-b)
    U=[F(0)]+[upper(F(19131,50))]*43
    for j in range(1,41):
        # Covariance of the average prefix and the standardized first 39 sum.
        x=F(4,43*39) if j<=39 else F(39*(43-j)**2,43*4*j*j)
        y=F(43-j,43*j)-x
        u=upper(R*x*b*b)
        if b<0:u=F(1,DEN)-u
        occ=min(upper(R*(x+y)),u+upper(R*y*(1-h*h)))
        if j>=38:
            for rem,c,t in LIST:
                if rem==43-j:
                    U[j]=min(U[j],upper((c+t*j*occ)/100))
            continue
        p=F(16,43)+occ
        f=F(bound(rational(p))) if p<=F(13,25) else F(27,112)/(d-1)
        val=j*upper(d*f)
        if j>=32:
            for i,(base,_) in enumerate(sectors(m,j)):
                val=min(val,upper(base+(j+2*i-30)*j*occ))
        U[j]=val
    return U

def inspect(d,g,a,b,threshold=None):
    U=setup(d if threshold is None else d-F(1,25),g,a,b)
    def holds(v):
        z=[s*s for s in v]
        if threshold is None:return sum(z)<d
        if max(z)>F(7,25):return False
        c=sum(z[:39])/39
        t=sum(z[39:])/4
        assert c>=t
        q=upper((c-t)**2*g*F(39*4,86)*a*a)
        if a<0:q=-q
        else:q-=F(1,DEN)
        rem=sum((s-c)**2 for s in z[:39])+sum((s-t)**2 for s in z[39:])
        q-=upper(g*(1-max(0,a,-b)**2)*rem/2)
        return sum(z)+F(59,500)*(d*threshold-q+F(7,25)*F(59,500)*g/2)<d
    cut=U[39]
    def visit(l,r):
        v=steeper([min(y,cut+(j-39)*(l if j<39 else r)) for j,y in enumerate(U)])
        if holds(v):return 1
        assert r-l>F(1,2**26)
        u=(l+r)/2
        return visit(l,u)+visit(u,r)
    return visit(F(0),cut/39)

def profile(z,h,t):
    d=F(16*43*28-h,43**2)
    g=F(z,1000)
    values=[sum(inspect(d,g,F(i-1,50),F(i,50)) for i in range(50,-50,-1))]
    values.append(0 if t==550 else sum(inspect(d,g,F(i-1,50),F(i,50),F(4-t,10000)) for i in range(50,-50,-1)))
    return values
