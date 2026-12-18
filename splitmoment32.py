"""Uniform low-purity exclusion on the central split for m=350..800."""
from fractions import Fraction as Q
from math import isqrt
S=10**9


def up(r):
    return Q(-(-S*r//1),S)


def root(r):
    return Q(isqrt(S*S*r//1)+1,S)


def trial(s):
    assert 2<=s<=310
    y=Q(8,5)
    mu=Q(16,350)
    d=16-15*mu-Q(330,350**2)
    c=min((s-1)/y+1/d,31/y)
    t=d+(s-1)*y
    P=32*mu+Q(1,100)
    J=c/100
    q=min(c*P,(root(J)+root(J+8*s*mu))**2/4)

    def cost(l):
        return up(c*(l*mu+root(Q(l,100))))

    def h(i):
        x=1-Q(2*(i+1),i*(800-15+i))
        assert 0<x<1
        return x

    b=[Q(0)]*17
    for i in range(15,0,-1):
        b[i]=up(1+h(i)*b[i+1]+cost(31-2*i)/i)
    for i in range(1,17):
        assert t>0 and q>=0
        q=min(up(b[i]*q/t),cost(32-2*i))
        t=Q((t-1-q/i)*S//h(i),S)
        assert t>0
    return int(t*S)


def certificate():
    values=[trial(s) for s in range(2,311)]
    assert min(values)>0
    return len(values),2+values.index(min(values)),min(values)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(certificate())
