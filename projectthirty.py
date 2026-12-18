"""Compare the dimension products on the four cuts and at infinity."""
from fractions import Fraction as R
from math import comb as C, prod
import verifythirty as V
import replaythirty as A
from verifyjointbound28 import DIMENSIONS as AUX28
from verifyextend26 import AUX as AUX26


def check(r):
    a,b=2*r,30-2*r
    def H(x):
        return prod(R(2*x-i,2*x-i-b) for i in range(1,a,2))
    def f(x):
        return R(C(15,r)*C(x-b//2,r),C(x,r))
    points=[120,*V.LARGE]
    limits=[]
    steps=0
    for x,y in zip(points,points[1:]):
        t=1 if x==120 else R(101,100)
        p=R(1)
        for n in range(2*x+1,2*y-1):
            p*=R((n-a)*(n-b),n*(n-30))
            steps+=1
            if n%2==0:
                assert p*f(x)*H(n//2)==f(n//2)*H(x)
                assert H(n//2)<H(n//2-1)
        limits.append((t*p*f(x)/f(y-1),x))
    x=points[-1]
    v=R(101,100)*H(x)
    assert v==R(101,100)*prod(R(2*x-i,2*x-i-b) for i in range(a))*f(x)/C(15,r)
    limits.append((v,x))
    assert all(q<R(103,100) for q,i in limits)
    print(r,steps,'steps;',len(limits),'bounds; max and first dimension',max(limits))
    return max(limits)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    assert list(V.DIMENSIONS)==A.GROUPS
    assert all(x in AUX28 for x in V.LARGE if x>315)
    assert all(AUX26[x]==200 for x in V.LARGE if x>500)
    v,x=max(check(r) for r in range(4,8))
    assert x==155 and R(1029946,10**6)<v<R(1029947,10**6)
    print('overall maximum from 120 onward',float(v))
