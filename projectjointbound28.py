"""Verify the comparison in orbital number and its limiting constants."""
from fractions import Fraction as R
from math import comb as C, prod
import verifyjointbound28 as V
import replayjointbound28 as A
from verifyextend26 import AUX


def check(r):
    a,b=2*r,28-2*r
    def H(x):
        return prod(R(2*x-i,2*x-i-b) for i in range(1,a,2))
    def f(x):
        return R(C(14,r)*C(x-b//2,r),C(x,r))
    points=[315,*A.GROUPS]
    limits=[]
    steps=0
    for x,y in zip(points,points[1:]):
        t=1 if x==315 else R(201,200)
        p=R(1)
        for n in range(2*x+1,2*y-1):
            p*=R((n-a)*(n-b),n*(n-28))
            steps+=1
            if n%2==0:
                assert p*f(x)*H(n//2)==f(n//2)*H(x)
                assert H(n//2)<H(n//2-1)
        limits.append((t*p*f(x)/f(y-1),x))
    x=points[-1]
    v=R(201,200)*H(x)
    assert v==R(201,200)*prod(R(2*x-i,2*x-i-b) for i in range(a))*f(x)/C(14,r)
    limits.append((v,x))
    assert all(q<R(51,50) for q,i in limits)
    print(r,steps,'steps;',len(limits),'bounds; max and first dimension',max(limits))
    return max(limits)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    assert list(V.DIMENSIONS)==A.GROUPS
    assert all(AUX[x]==200 for x in A.GROUPS if x>500)
    v,x=max(check(r) for r in range(4,8))
    assert x==350 and R(1019767,10**6)<v<R(1019769,10**6)
    print('overall maximum',float(v))
