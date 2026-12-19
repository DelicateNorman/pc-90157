"""Eigenmode count bounds for the four dimensions."""
from covarbound32 import Q,up,coeff,cache
from outerbound32 import direction
from verifyunequal32 import spectral
from shortnest import params

@cache
def counts(m,d,x,g):
    assert 3<=x<d<=Q(16*(m-15),m) and 0<g<2
    cells=0
    for s in range(2,int(496/x)+1):
        e=Q(m-16,4*(m-15))*(1/(d-1)+(s-1)/(x-1))
        z0=Q(32*s,m)+up(2*s*g*(e-Q(s,m)))
        t1=d+(s-1)*x
        c=(1+(s-1)*x/d)*Q(2,m)
        h=min(16*e,s-1+Q(4*(m-16),m-15)/(t1/s-1))
        b=lambda i:1-Q(2*(i+1),i*(m-15+i))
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


def shifted(m,d,x,g,t):
    eta,gap=[Q(v,1000) for v in params[m][:2]]
    U=16*(m-15)-m*(1+gap-eta**2)
    mu=Q(16,m);p=Q(240,m*(m-1));a=Q(33,50)
    tau=1-Q(2,m-15)
    u=g/(8*(x-1))
    def D(y,z):return y*y*(tau+(1-tau)*z)-(2*y-1)*z*z
    def N(y,z):return (z+tau*y)*z*(1-z)
    def slope(y,z):
        return (z*(1-z)+(z+tau*y)*(1-2*z)-N(y,z)*(y*y*(1-tau)-2*(2*y-1)*z)/D(y,z))/D(y,z)
    def cost(y,r):return (y-p)**2-2*a*(y-p)*r+a*a*u
    limit=(d-p+a*t)**2
    q=m-15
    y0=d-Q(1,20)
    assert 1<x<y0<d and 0<a<q and 0<p<x and t>0
    assert max(cost(x,x/q-mu),cost(y0,y0/q-mu))<=limit
    # Near d there are two alternatives. Start with centered Cauchy.
    R=up(g*(Q(q-1,4*q)/(y0-1)-Q(1,m))/2)
    if cost(d,-R)<=limit:return 1
    assert m>32
    f=N(d,mu)/D(d,mu)
    s=slope(d,mu)
    assert s>0 and f==direction(m,d,mu)
    b=(d/U-f)/s
    A=s/Q(3)-1/U
    assert A>0
    def gaplope(y,z):
        return A*D(y,z)**2+tau*z*(1-z)*D(y,z)-N(y,z)*(2*y*(tau+(1-tau)*z)-2*z*z)
    for i in range(5):
        assert min(coeff(lambda z:coeff(lambda y:gaplope(y,z),y0,d,4)[i],Q(0),Q(1),5))>0
    assert max(cost(d,b),cost(y0,b-Q(1,60)))<=limit and 1-2*a/3>0
    return 2

def direct(m,d,x,t):
    spectral(m,x,d)
    a=Q(33,50)
    mu=Q(16,m)
    p=Q(240,m*(m-1))
    u=max(mu,1-mu)**2
    assert (d-p)**2+2*a*(d-p)*(mu-d/(m-15))+a*a*u<=(d-p+a*t)**2
