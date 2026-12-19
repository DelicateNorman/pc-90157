"""Four last-slot estimates, by Bernstein coefficients of unequal-cost tests."""
from fractions import Fraction as Q
from math import comb as C
from functools import cache
from shortsign32 import coeff
from shortpower32 import KERNEL,sine,expand,certificate
from shortnest import params

@cache
def overlap(m,sigma):
    k0,delta,_,offset=params[m]
    k,e=Q(k0,1000),Q(offset,1000)
    T=3*sigma/(2-sigma)
    assert 0<e<k<1<T
    prices=[]
    for i in range(1,10):
        p,q,h=[Q(C(j,i),C(m-j,i)) for j in [7,9,m-16]]
        det=k*k-e*e-p*q
        assert det>0
        prices.append(h*((k+e)*p+(k-e)*q+(-2 if i==1 else 2)*p*q)/det)
    a,b,c,d=[Q(C(16,i),C(m,i)) for i in range(1,5)]
    slope=a-7*b+12*c-6*d
    assert slope<0 and 3*(b-2*c+d)+slope/m<(a-b)**2*Q(43,25)**2
    B,D,*tail=prices
    if m<=29:
        assert B>D>=max(tail) and not delta
        def M(y):return D*(1-y*y)+(B-D)*(y*y+Q(7,5)*y)
    else:
        H=Q(6*(m-2),5*m)-1
        J=Q(6*(2*m-6),5*m)-1
        nu=(B-D)/(1+H)
        assert nu>0 and D+nu*H>=max(tail)+J*nu
        def M(y):return (B-nu)*(1-y*y)+nu*(V(m,y)+y*y/10)
    def f(y):
        x=(T-y)/2
        L=k-y+(1-k+e*e/(1+k))*x*x
        return L*M(y)-2*x*x*(1-y)**2
    top=max(max(coeff(f,k+(1-k)*i/8,k+(1-k)*(i+1)/8,4)) for i in range(8))
    assert top<0
    return top

def L(m):
    return Q({38:3074,39:3079}[m],10000)


def V(m,y):
    return (y+Q(1,5000))**2/L(m)


def slices():
    sine(KERNEL)
    for m in (38,39):
        assert Q(16*(m-16),m)<Q(13,4)**2
        p=expand(KERNEL,m)
        n,b=certificate(p)
        assert b>10**9*L(m) and n==135751
        k=Q(params[m][0],1000)
        x=k-25*V(m,k)/86
        assert 0<x<k
        for a in (0,x,k):
            assert k*k-a*a+Q(5,6)*(1-Q(11,10)*a*a-V(m,k)-min(V(m,k),Q(86,25)*(k-a)))>Q(params[m][1],1000)
        print('marked',m,len(p),n,b)
