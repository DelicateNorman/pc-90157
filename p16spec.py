"""Weighted pair-removal moment certificate at degree 32."""
from fractions import Fraction as F
from math import isqrt

S=10**8
D=F(639,40)
y=F(27,10)
def up(v):return F(-((-S*v)//1),S)
def root(v):return F(1+isqrt(v.numerator*S**2//v.denominator),S)
def check(p,P,s=0):
    if s:
        c=F(min(s,31),1)/y
        a=F(1)
        t=D+(s-1)*y
    else:
        c=(31*(5-y)+11)/(D*(D-y))
        a=F(21,2)*(F(21,2)-y)/(D*(D-y))
        t=D+300*(p-F(512,10000))/(16*(16-y))
    assert 0<a<=1
    def E(l):
        h=c*min(l,root(l*P))
        if s:h=min(h,s*l/(4*(y-1)))
        return up(h)
    B=[0]*17
    for i in range(15,0,-1):
        u=a+B[i+1]+E(31-2*i)/i
        B[i]=up(min(1+u-a,(u+root(u*u+4*(1-a)*(16-i)))/2))
    v=c*P
    for i in range(1,17):
        assert t>0
        v=min(up(v*B[i]/t),E(32-2*i))
        t=F((S*(t-min(1,a+(1-a)*(17-i)/t)-v/i))//1,S)
    assert t>0,(p,s,float(t))
    return t
def certificate():
    low=[check(0,F(3,5),s) for s in range(2,184)]
    high=[check(F(i,100),F(i+1,100)) for i in range(60,3200)]
    return len(low),min(low),len(high),min(high)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(certificate())
