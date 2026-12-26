"""Second check using Bernstein coefficients and the self transfer formula."""
from fractions import Fraction as R
from math import comb as C
from replaydisk56 import Poly,control,certify

from data60 import table,rates,vals

def odd(N):
    shift=R({17:85,19:97,21:85,27:228}[N],6)
    def trace(j,k):
        return sum((-1)**l*C(j,k-l)*C(N-j,l)**2 for l in range(k+1))
    return max(trace(j,3)+shift*(trace(j,1)-R(N*N,60))for j in range(1,N+1,2))

def verify(i,perturb=0):
    p,h,k,V,r,l,q,a,b,c,g,m,u0,v0,alpha,rate,weight,d0,q0=vals(i)
    p=int(p)
    a+=R(perturb,10000)
    s,tol=rates(i);w=R(113,100)
    X=Poly({(1,0):R(1)});Y=Poly({(0,1):R(1)})
    def rect(left,right,linear):
        v=left+X*(right-left)
        u=s+Y*(v-s)
        def D(x):return (x-h)*(x-h)
        def E(x):return (s-2*h)*x+h*h
        def product(f):return f(u)*f(v)
        line=a+b*((k-u)+(k-v))+c*(k-u)*(k-v)
        den=4*(v-R(22,25)) if linear else 1
        return certify(control((line*product(D)-R(l,2*V)*(D(v)*E(u)+D(u)*E(v)))*den-product(D)+product(E)))
    def single():
        v=w+X*(k-w);t=Y
        tau=R(58-p,62-p)
        denom=tau*v*v+t*(1-tau)*v*v-(2*v-1)*t*t
        gap=denom-4*(v-R(22,25))*(t+tau*v)*t*(1-t)
        return certify(control(denom)),certify(control(gap))
    z=odd(p+1)
    z0=z
    assert z*(V+h*p*(p-1)-C(60,2)*h*h)<m*m
    d=(p-1)*(s-2*h)
    assert (59*h*h+d*R(p,60))<(1-tol)*l and d*d<4*tol*(1-tol)*q
    bound=2*(a*V*V+2*b*r*V+c*r*r)
    assert bound<g and 2*a*V>=l
    # Bernstein coefficients in V/Vmax and R/Rmax of the affine slack.
    for t in range(3):
        for z in range(3):
            slack=g-u0*V-v0*r+(u0-2*l)*V*t/2+v0*r*z/2
            slack+=2*V*(l-a*V)*(t==2)-b*V*r*t*z-2*c*r*r*(z==2)
            assert slack>=0
    assert 4*rate*weight>=56-p
    return p,z0,single(),rect(s,w,False),rect(w,k,True),bound

def check():return [verify(i)for i in range(len(table))]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(check())
