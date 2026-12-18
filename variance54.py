"""Spectral estimates for half-degrees (5,11,11)."""
from fractions import Fraction as Q
from math import prod
from functools import cache
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError('enable assertions')

H=Q(241,40)
xi=Q(53,20)
Y={5:(49,39,29,201,113,62),11:(94,84,76,573,420,324)}


def G(x):
    u=x-Q(1,3)
    tau=Q(21,23)
    return (Q(1,3)+tau*u)/(Q(1,3)+Q(3,2)*(u-Q(1,3))**2+3*tau*u*u)


def line(k,s):
    m=27
    e=(s-1)*G(xi)+G(H if s<20 else xi)
    def c(r):return 1-Q(2*r+2,r*(m+1-k+r))
    def upper(p):
        v=[Q(0)]*(p//2+2)
        for i in range(p//2,0,-1):
            v[i]=1+c(i)*v[i+1]+(p-2*i)*e/i
        return v
    a,b=upper(2*k)[4],Q(0)
    Z=upper(2*k-1)
    w=Y[k]
    for i in (3,2,1):
        y=Q((20-s)*w[i-1]+(s-2)*w[i+2],180)
        d=2*y-1-c(i)*a
        assert d>0
        a,b=y*y/d,(prod(Z[1:i+1])/i+c(i)*b)/d
    return a,b

def steps():
    ks=(5,11,11)
    for s in range(2,21):
        L=(s-1)*xi+(H if s<20 else xi)
        a,b=zip(*(line(k,s) for k in ks))
        yield L-(s+sum(a)+2*s*max(b))/3


@cache
def check():
    p=Q(1,12)
    def gap(w):
        b=(1-w)*Q(11,24)-w*Q(11,16)
        v=Q(5,32)*(w+(1-w)*Q(8,63))
        return p*(1-b)*(1-v)-v*(1+b)
    a=gap(0);b=(gap(1)-gap(-1))/2;c=gap(1)-a-b
    assert a>0 and 4*a*c>b*b
    assert 3*p>Q(5,32)*(1-p)
    P=Q(17,25)
    assert 2*p+(p+(1-p)*Q(11,16))**2<P
    R=Q(41,200)
    assert G(H)<R*R
    assert 489-27*(3-P)<75*(H-Q(1,3))
    assert Q(2,3)+Q(50,9)-(Q(5,3)-5*R)**2/2<H
    return min(steps())>0


def run():
    from verifycross import verify
    raw,cert=json.loads(Path(__file__).with_suffix('.json').read_text())
    assert {('mean',),('tail',435),('res',435)}<={tuple(t[:-1]) for t in cert}
    assert check()
    print('linear gaps x1000, floors:',[int(1000*g) for g in steps()])
    B,coeff,values,_=verify((5,11,11),raw,cert)
    print('terms, cubics, weights, floor:',len(cert),len(coeff),len(values),(-B)//10**36)
    print('B =',B)


if __name__=='__main__':
    run()
