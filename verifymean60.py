"""Exact scalar bounds for the averaged third reductions."""
from fractions import Fraction as Q
from math import comb as C
from verifyproducts36 import purity

def bound(a=Q(41,1000)):
    K=Q(637,100);s=Q(63,100);h=Q(11,100)
    b=Q(44,10000);c=Q(65,10000);D=Q(58,1000)
    L=59*h*h+7*(s-2*h)
    assert L==Q(35839,10000)
    def line(x,y):return a+b*(2*K-x-y)+c*(K-x)*(K-y)
    def r(t):return 1-t*(t-s)/(t-h)**2
    def g(t):return (22+60*t)/(33-66*t+279*t*t)
    # g is decreasing above s. When y <= s the LHS is D.
    assert line(s,s)>=D and 2*h<s
    stack=[(s,K,s,K,0)]
    boxes=depth=0
    while stack:
        u,v,t,z,d=stack.pop()
        if z<u:continue
        v=min(v,z);t=max(t,u)
        boxes+=1;depth=max(depth,d)
        assert d<22
        if line(v,z)>=max(g(t)*(1-i*j)+D*(i+j)/2 for i in (r(u),r(v)) for j in (r(t),r(z))):continue
        for x,y in [(u,(u+v)/2),((u+v)/2,v)]:
            for p,q in [(t,(t+z)/2),((t+z)/2,z)]:
                stack.append((x,y,p,q,d+1))
    for flag in (0,1):
        def gap(v):
            return 625+4*(v-62)-2*(a*v*v+2*b*v*115+c*115**2+flag*v*(L-D*v))
        assert min(gap(0),gap(62))>=0
        if flag*D>a:
            u=(4*b*115+2*flag*L-4)/(4*(flag*D-a))
            if 0<u<62:assert gap(u)>=0
    return boxes,depth
def check():
    for p,h,V,m in [(18,Q('.10'),63,300),(20,Q('.12'),69,370),(22,Q('.15'),75,470)]:
        assert (V+2*h*C(p,2)-1770*h*h)*purity(p+1)<m*m
        L=56-p
        for j in range(4):
            assert (3-j)*(58-p-j)<=L+Q(2,L+1)*C(3-j,2)*C(59-p-j,2)
    print('product boxes, depth',bound())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check()
