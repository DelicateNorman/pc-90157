"""Verify the excess cutoff and the shifted scalar at (8,8,29)."""
from covarbound32 import Q,up,coeff,cache
from outerbound32 import direction
from verifycut32 import spectral
from jointprofile32 import K,gap
def local():
    # 121/500 times the denominator minus (y-1) times the numerator.
    def f(y,p):
        return Q(121,500)*(y*y*(14+p)/15-(2*y-1)*p*p)-(y-1)*(p+Q(14,15)*y)*p*(1-p)
    low=100
    for j in range(64):
        for i in range(8):
            def col(k):
                return coeff(lambda p:coeff(lambda y:f(y,p),3+Q(23*i,24),3+Q(23*i+23,24),2)[k],
                             Q(j,64),Q(j+1,64),3)
            low=min(low,*(min(col(k)) for k in range(3)))
    assert low>0,low
    return low

@cache
def counts(d,x,g):
    assert 3<=x<d<=Q(32,3) and 0<g<2
    cells=0
    for s in range(2,int(496/x)+1):
        e=Q(121,500)*(1/(d-1)+(s-1)/(x-1))
        z0=Q(32*s,45)+up(2*s*g*(e-Q(s,45)))
        t1=d+(s-1)*x
        c=(1+(s-1)*x/d)*Q(2,45)
        h=min(16*e,s-1+Q(484,125)/(t1/s-1))
        b=lambda i:1-Q(2*(i+1),i*(30+i))
        B=[Q(0)]*17
        for i in range(15,0,-1):B[i]=1+b(i)*B[i+1]+Q(31-2*i,i)*e
        def valid(a,r):
            z,t=z0,t1
            for i in range(1,17):
                z=min((32-2*i)*e,B[i]*z/t)
                if i==1:
                    if r is not None:z=min(z,z0-c+h*r*up(1/t1))
                    t+=a*a
                t=Q(int((t-1-z/i)*10**10/b(i)),10**10)
                if t<=0:return False
            return True
        if valid(0,None):
            cells+=1
            continue
        assert valid(3,None),s
        cells+=1
        pending=[(Q(0),Q(3))]
        while pending:
            a,r=pending.pop()
            if valid(a,r):cells+=1
            else:
                assert r-a>Q(1,2**16),(s,x,g,a,r)
                v=(a+r)/2
                pending.extend([(a,v),(v,r)])
    return int(496/x)-1,cells


def shifted(d,x,g,t):
    m=45
    eta=K
    U=16*(m-15)-m*(1+gap-eta**2)
    mu=Q(16,m);p=Q(240,m*(m-1));a=Q(33,50)
    tau=1-Q(2,m-15)
    u=g/(8*(x-1))
    def D(y,z):return y*y*(tau+(1-tau)*z)-(2*y-1)*z*z
    def N(y,z):return (z+tau*y)*z*(1-z)
    def slope(y,z):
        return (z*(1-z)+(z+tau*y)*(1-2*z)-N(y,z)*(y*y*(1-tau)-2*(2*y-1)*z)/D(y,z))/D(y,z)
    f=N(d,mu)/D(d,mu)
    s=slope(d,mu)
    assert s>0 and f==direction(m,d,mu)
    b=(d/U-f)/s
    # y in [d-1/20,d]. Majorizing plane on the whole rectangle.
    y0=d-Q(1,20)
    assert 1<x<y0<d and 0<a<m-15 and 0<p<x
    A=s/Q(3)-1/U
    assert A>0
    def gaplope(y,z):
        return A*D(y,z)**2+tau*z*(1-z)*D(y,z)-N(y,z)*(2*y*(tau+(1-tau)*z)-2*z*z)
    for i in range(5):
        assert min(coeff(lambda z:coeff(lambda y:gaplope(y,z),y0,d,4)[i],Q(0),Q(1),5))>0
    def cost(y,r):return (y-p)**2-2*a*(y-p)*r+a*a*u
    limit=(d-p+a*t)**2
    assert max(cost(x,x/30-mu),cost(y0,y0/30-mu),cost(d,b),cost(y0,b-Q(1,60)))<=limit
    assert t>0 and 1-2*a/3>0 and 1-2*a/30>0

def direct(d,x,t):
    spectral(45,x,d)
    p=Q(4,33)
    a=Q(33,50)
    assert (d-p)**2+2*a*(d-p)*(Q(16,45)-d/30)+a*a*Q(29,45)**2<=(d-p+a*t)**2
