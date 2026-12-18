"""Two-sided interval checks, with independent tests in orbital counts."""
from fractions import Fraction as R
from math import comb,prod
from verifywalk26 import AUX
from replaywalk26 import EXTRA


def H(m):
    return prod(R(2*m-i,2*m-i-14) for i in range(1,12,2))


def f(m):
    return R(1716*comb(m-7,6),comb(m,6))


def check():
    assert EXTRA==sorted(AUX.items())
    points=[(1500,0)]+EXTRA
    target=R(2001,2000)
    factors=[]
    steps=0
    peak=(R(0),0)
    for (a,d),(b,e) in zip(points,points[1:]):
        assert a<b
        l=R(100000+d,100000)
        u=R(100000+e,100000)
        square=l*u*H(a)/H(b)
        assert square<target**2
        factors.append((square,a,b))
        # Each single-orbital step is checked even at the right endpoint.
        # Split the telescoping product into even and odd indices.
        p=R(1)
        for n in range(2*a+1,2*b+1):
            p*=R((n-12)*(n-14),n*(n-26))
            steps+=1
            if n%2:continue
            m=n//2
            assert p*f(a)*H(m)==H(a)*f(m)
            assert f(m)*H(m)<f(m-1)*H(m-1)
            t=min(l*p*f(a),u*f(b))/f(m)
            assert t*t<=square
            peak=max(peak,(t,m))
    a,d=points[-1]
    tail=R(100000+d,100000)*H(a)
    assert tail<target
    assert tail==prod(R(2*a-i,2*a-14-i) for i in range(12))*f(a)/1716*R(100000+d,100000)
    worst,a,b=max(factors)
    assert R(10004820,10**7)**2<worst<R(10004821,10**7)**2
    assert R(10004361,10**7)<tail<R(10004362,10**7)
    print(len(factors),'bridges;',steps,'orbital steps; largest square at',a,b)
    print('peak of pointwise envelope',peak[1],float(peak[0]),'limit',float(tail))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check()
