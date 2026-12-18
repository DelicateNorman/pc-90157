"""Exact bounds for the mean creation operator in 48 orbitals."""
from fractions import Fraction as Q
from functools import cache
from math import prod

PBOUND={
    (6,7,11): 1060,
    (6,8,10): 820,
    (6,9,9): 740,
    (7,7,10): 740,
    (7,8,9): 580,
}

def boxes(ks,sigma,eta,P):
    r=[Q(i,sum(ks)-i) for i in ks]
    T=Q(3*sigma,2000-sigma)
    def visit(l,u,n):
        if sum(a*a for a in u)<=P:return 1
        for i in range(3):
            a,b,c=l[i],l[i-1],l[i-2]
            L=a*a+min(0,b*b*c*c-r[i-1]*r[i-2]*(1-b*b)*(1-c*c))
            if L>2*prod(u):return 1
            for j in range(3):
                X=(T-l[j])**2-l[j-1]**2-l[j-2]**2
                if L>max(X*u[j],X*l[j]):return 1
        assert n<45
        i=n%3
        v=l.copy();w=u.copy()
        v[i]=w[i]=(l[i]+u[i])/2
        return visit(v,u,n+1)+visit(l,w,n+1)
    assert all(0<Q(x,1000)<min(T,1) for x in eta)
    return visit([Q(0)]*3,[Q(x,1000) for x in eta],0)


Y=[(58,47,38,280,169,104),(66,55,47,346,221,147),
   (73,63,55,411,275,193),(80,70,62,474,329,240),
   (85,76,68,536,383,288),(90,81,74,593,435,335)]

def G(x):
    u=x-Q(1,3)
    tau=Q(17,19)
    return (Q(1,3)+tau*u)/(Q(1,3)+Q(3,2)*(u-Q(1,3))**2+3*tau*u*u)

H=Q(279,50)
xi=Q(5,2)

@cache
def line(k,s):
    e=(s-1)*G(xi)+G(H if s<20 else xi)
    def c(r):return 1-Q(2*r+2,r*(25-k+r))
    def upper(p):
        v=[Q(0)]*(p//2+2)
        for i in range(p//2,0,-1):
            v[i]=1+c(i)*v[i+1]+(p-2*i)*e/i
        return v
    a,b=upper(2*k)[4],Q(0)
    Z=upper(2*k-1)
    w=Y[k-6]
    for i in (3,2,1):
        y=Q((20-s)*w[i-1]+(s-2)*w[i+2],180)
        d=2*y-1-c(i)*a
        assert d>0
        a,b=y*y/d,(prod(Z[1:i+1])/i+c(i)*b)/d
    return a,b

def steps(ks):
    for s in range(2,21):
        L=(s-1)*xi+(H if s<20 else xi)
        a,b=zip(*(line(k,s) for k in ks))
        yield L-(s+sum(a)+2*s*max(b))/3


@cache
def check(ks,sigma,*eta):
    assert len(eta)==3 and ks in PBOUND
    P=Q(PBOUND[ks],1000)
    n=boxes(ks,sigma,eta,P)
    Z=sum(k*(25-k) for k in ks)-24*(3-P)
    assert Q(27,2)*(H-Q(1,3))*(H-Q(2,3))>Z
    gaps=list(steps(ks))
    assert min(gaps)>0
    return n,min(gaps)*1000//1,gaps[-1]*1000//1
