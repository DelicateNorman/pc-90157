"""Proposed uniform 24-form cap; assertions required."""
from fractions import Fraction as Q
from math import comb as C, isqrt

def sector(d,abc):
    a,b,c=abc
    assert c>0
    r=36-d
    ref=Q(1,3)+Q(2*r,9)
    for n in range(2*d+1):
        # Mass in the n-particle outside sector. First remove the linear
        # fluctuation of the quadratic around the mean 2d/3.
        curv=Q((3*n-2*d)**2,36*r)
        if n%2:
            assert a+b*n<=curv+Q(1,2)+Q(1,4*r)
        else:
            z=Q(C(r,12-n//2),C(36,12)) if n in (0,2,2*d) else Q(0)
            assert a+b*n<=curv+1
            assert a+b*n<=curv+c*z
    return ref-(a+b*Q(2*d,3)-c/9)

certs=[(Q(316,315),-Q(52,105),Q(3,2)),
       (Q(3589,5355),-Q(1157,7140),Q(3,2)),
       (Q(67,99),-Q(16,99),Q(20825,9108))]
# For d=4 interpolate between outside counts 2 and 4; all higher
# primitive levels have smaller lowering factors.
for n in range(9):
    h=n%2
    j=(24-n-h)//2
    assert Q(j*(32-h-j+1),32)<=Q(121,16)-(n-2)*Q(3,16)
caps=[Q(67,9)]+[sector(i,row) for i,row in enumerate(certs,1)]+[Q(119,16)]
H=Q(7714,1000)
t=Q(23,25)
def T(x):
    return x*(Q(1,3)+t*x)/((Q(3,2)+3*t)*x*x-x+Q(1,2))
def upper(q):
    n=10**8
    x=isqrt(q.numerator*n*n//q.denominator)
    y=Q(x+1,n)
    assert (y-Q(1,n))**2<=q<y*y
    return y
def bound():
    v=[upper(T(H))]*31
    for d in (4,3,2,1,0):
        v.append(upper((36-d)*caps[d])-sum(v))
    assert all(x>=y>=0 for x,y in zip(v,v[1:]))
    return v,sum(x*x for x in v)
if __name__=="__main__":
    print("caps",caps)
    v,q=bound()
    print("last six",v[-6:],"sum of squares",q,float(q))
    assert q<H
