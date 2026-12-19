"""Independent active-set comparison on closed cells."""
from replaysectors84 import Rat as F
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

def setup(d,g,a,b,n,lo,hi):
    bound=tangent(42,rational(d))
    R=g/2
    m=42
    h=max(0,a,-b)
    U=[F(0)]+[upper(F(18329,50))]*42
    for j in range(1,40):
        # Covariance of the average prefix and the standardized first n sum.
        x=F(42-n,42*n) if j<=n else F(n*(42-j)**2,42*(42-n)*j*j)
        y=F(42-j,42*j)-x
        u=upper(R*x*b*b)
        if b<0:u=F(1,DEN)-u
        occ=min(upper(R*(x+y)),u+upper(R*y*(1-h*h)*(hi if j<=n else 1-lo)))
        if j>=36:
            c,t={36:(31746,200),37:(33262,275),38:(34582,400),39:((35706,360) if n==39 else (35755,90))}[j]
            U[j]=min(U[j],upper((c+t*j*occ)/100))
            if j>36:continue
        p=F(16,42)+occ
        f=F(bound(rational(p))) if p<=F(13,25) else F(26,108)/(d-1)
        val=j*upper(d*f)
        if j>=31:
            for i,(base,_) in enumerate(sectors(m,j)):
                val=min(val,upper(base+(j+2*i-30)*j*occ))
        U[j]=min(U[j],val)
    return U

def inspect(d,g,a,b,n,lo,hi,threshold=None):
    U=setup(d if threshold is None else d-F(1,25),g,a,b,n,lo,hi)
    def holds(v):
        z=[s*s for s in v]
        if threshold is None:return sum(z)<d
        if max(z)>F(7,25):return False
        c=sum(z[:n])/n
        t=sum(z[n:])/(42-n)
        assert c>=t
        q=upper((c-t)**2*g*F(n*(42-n),84)*a*a)
        if a<0:q=-q
        else:q-=F(1,DEN)
        rem=sum((s-c)**2 for s in z[:n])+sum((s-t)**2 for s in z[n:])
        q-=upper(g*(1-max(0,a,-b)**2)*rem/2)
        return sum(z)+F(61,500)*(d*threshold-q+F(7,25)*F(61,500)*g/2)<d
    cut=U[36]
    def visit(l,r):
        v=steeper([min(y,cut+(j-36)*(l if j<36 else r)) for j,y in enumerate(U)])
        if holds(v):return 1
        if r-l<F(1,2**15):raise ArithmeticError
        u=(l+r)/2
        return visit(l,u)+visit(u,r)
    return visit(F(0),cut/36)


def profile(z,h,t):
    d=F(16*42*27-h,42**2)
    g=F(z,1000)
    def box(n,a,b,l,r,tar,depth=0):
        if n==39 and b*b*g*F(39,28)<F(183,350)**2:return 0
        try:return inspect(d,g,a,b,n,l,r,tar)
        except ArithmeticError:
            assert depth<18,(z,h,t,n,float(a),float(l),tar)
            if depth<=1 or depth%2:
                p=(a+b)/2
                return box(n,a,p,l,r,tar,depth+1)+box(n,p,b,l,r,tar,depth+1)
            p=(l+r)/2
            return box(n,a,b,l,p,tar,depth+1)+box(n,a,b,p,r,tar,depth+1)
    def total(tar):
        return sum(box(n,F(i,10),F(i+1,10),F(0),F(1),tar)
                   for n in (36,39) for i in range(-10 if n==36 else 0,10))
    return total(None),0 if t==550 else total(F(4-t,10000))
