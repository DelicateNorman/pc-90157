"""Dimension comparison by odd factors and by single-orbital steps."""
from fractions import Fraction as R
from math import comb as C, prod
from verifyextend26 import AUX
from replayextend26 import EXTRA

target=R(101,100)


def H(x):
    return prod(R(2*x-i,2*x-14-i) for i in range(1,12,2))


def f(m):
    return R(1716*C(m-7,6),C(m,6))


def direct(a,b):
    # Compare every intervening even step with the factorization.
    p=R(1)
    for n in range(2*a+1,2*b+1):
        p*=R((n-12)*(n-14),n*(n-26))
        if n%2==0:
            m=n//2
            assert p*f(a)*H(m)==H(a)*f(m)
            assert H(m)<H(m-1)
    return p*f(a)/f(b)


def main():
    assert EXTRA==sorted(AUX.items())
    points=[(500,0)]+EXTRA
    steps=0
    limits=[]
    for (a,delta),(b,_) in zip(points,points[1:]):
        assert a<b
        v=R(100000+delta,100000)*H(a)/H(b-1)
        assert v==R(100000+delta,100000)*direct(a,b-1)
        assert v<target
        print(a,b-1,v)
        limits.append(v)
        steps+=2*(b-1-a)
    a,delta=points[-1]
    # Independent endpoint at infinity using the full product limit.
    v=R(100000+delta,100000)*H(a)
    assert v==prod(R(2*a-i,2*a-14-i) for i in range(12))*f(a)/1716*R(100000+delta,100000)
    assert v<target
    print(a,'limit',v)
    limits.append(v)
    print(steps,'individual steps;',len(points),'intervals; maximum',float(max(limits)),'<',target)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
