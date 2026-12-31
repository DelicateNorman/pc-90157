"""Check the conditional scalar lemma by rational Bernstein coefficients.
No solver or floating-point library. Run with assertions enabled.
"""
from fractions import Fraction as F
from math import comb, isqrt

H, K, x, h = map(F, ('7.276','7.28','1.10','.11'))
tau = F(13,14)
L = 71*h*h+F(35,3)*(F(1,3)-2*h)
def den(t): return F(1,2)-t+F(30,7)*t*t
def G(t): return (F(1,3)+tau*t)/den(t)

def coeffs(f,l,r,n=9):
    # Newton forward interpolation in normalized coordinate on [l,r].
    values=[f(l+(r-l)*F(i,n)) for i in range(n+1)]
    a=[0]*(n+1);term=[F(1)]
    for j in range(n+1):
        for k,w in enumerate(term):a[k]+=values[0]*w
        term=[(n*u-j*v)/(j+1) for u,v in zip([0]+term,term+[0])]
        values=[v-u for u,v in zip(values,values[1:])]
    for z in [F(3,17),F(7,13)]:
        assert f(l+z*(r-l))==sum(w*z**k for k,w in enumerate(a))
    return [sum(a[j]*F(comb(i,j),comb(n,j))for j in range(i+1))for i in range(n+1)]

def cost(A=F(11),c=F('1.86'),cap=82):
    assert (2*L+F(16,9))*cap<=(K-4)*(A+c*cap)
    rho=lambda t:(K-t)*(t-h)**2
    out=[]
    for l,r in [(F(4),F('6.5')),(F('6.5'),H)]:
        def gap(t,other=False):
            gamma=G(t) if l<F('6.5') else F('1.578')/t**2
            w=(t-h)**2
            first=2*(gamma-F(1,36))*w*w
            slope=(4*G(t)*w+2*L+F(4,9)*(K+x-t))/(t-x)
            q=cap if other else rho(t)
            return (A+c*q-first-slope*(q-rho(t)))*t*t*(t-x)*den(t)
        for flag in (False, True):
            u=coeffs(lambda t:gap(t,flag),l,r)
            assert min(u)>0
            out.append(min(u))
    return out
