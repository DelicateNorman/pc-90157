"""Second check using Bernstein coefficients and the self transfer formula."""
from fractions import Fraction as R
from math import comb as C
from replaydisk56 import Poly,control,certify

from prices38 import table,vals

def odd(N):
    shift=R({15:49,17:85,19:97,21:85,23:144,25:198}[N],6)
    def trace(j,k):
        return sum((-1)**l*C(j,k-l)*C(N-j,l)**2 for l in range(k+1))
    return max(trace(j,3)+shift*(trace(j,1)-R(N*N,60))for j in range(1,N+1,2))

def estimate(i,perturb=0):
    p,h,k,V,r,l,q,a,b,c,g,m,u0,v0,alpha,rate,weight,d0,q0,s,tol,kappa,kappa2,T=vals(i)
    p=int(p)
    a+=R(perturb,10000)
    w=R(113,100)
    X=Poly({(1,0):R(1)});Y=Poly({(0,1):R(1)})
    def rect(left,right,linear,low):
        v=left+X*(right-left)
        u=X*0 if low else s+Y*(v-s)
        def D(x):return (x-h)*(x-h)
        def E(x):return (s-2*h)*x+h*h
        def product(f):return f(u)*f(v)
        line=a+b*((k-u)+(k-v))+c*(k-u)*(k-v)
        den=4*(v-R(22,25)) if linear else 1
        return certify(control((line*product(D)-T/2*(D(v)*E(u)+D(u)*E(v)))*den*(1+kappa*(u+v))-product(D)+product(E)))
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
    assert min(a,b,c,T,u0,v0,kappa,kappa2)>=0 and 2*h<s<w and 0<tol<1
    assert a+2*b*(k-s)+c*(k-s)**2>=T
    for m in range(6):
        for j in range(3):
            v=V*(m+R(j,2))/6
            v2=(V/6)**2*(m*m+m*j+int(j==2))
            for y in [0,r]:
                slack=g+u0*(v-V)+v0*(y-r)-2*(a*v2+2*b*v*y+c*y*y)
                assert slack>=max(0,2*(l*v-T*v2))
    assert 4*weight*(3*rate-2*(d0*kappa+q0*kappa2))>=3*(56-p)
    return p,z0,single(),[(rect(s,w,False,t),rect(w,k,True,t))for t in [False,True]]

def check():return [estimate(i)for i in range(len(table))]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(check())
