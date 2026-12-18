"""Weighted pair-removal moment certificate at degree 32."""
try:
    from gmpy2 import mpq as F
except ImportError:
    from fractions import Fraction as F
from math import isqrt

S=10**8
D=16-F(240,3600)-F(330,3600**2)
y=F(27,10)
def up(v):return F(-((-S*v)//1),S)
def root(v):return F(1+isqrt(v.numerator*S**2//v.denominator),S)
def check(p,P,s=0,lo=0,hi=16):
    z=F(1)
    if s:
        c=F(min(s,31),1)/y
        a=F(1)
        t=D+(s-1)*y
    else:
        c=(31*(5-y)+11)/(D*(D-y))
        b=min(F(21,2),21-lo,hi)
        z=min(z,hi*(hi-y)/(D*(D-y)))
        a=b*(b-y)/(D*(D-y))
        t=D+300*(p-F(512,3600))/(16*(16-y))
    assert 0<a<=z<=1
    def E(l):
        h=c*min(l,root(l*P))
        if s:h=min(h,s*l/(4*(y-1)))
        return up(h)
    B=[0]*17
    for i in range(15,0,-1):
        u=a+B[i+1]+E(31-2*i)/i
        B[i]=up(min(z+u-a,(u+root(u*u+4*(z-a)*(16-i)))/2))
    v=c*P
    if not s and lo>5:
        v=min(v,((31*(5-y)+16-lo)*P+2*(hi-5)*hi*(16-lo)/15)/(D*(D-y)))
    for i in range(1,17):
        assert t>0,(p,s,lo,hi,i,float(t))
        v=min(up(v*B[i]/t),E(32-2*i))
        t=F((S*(t-min(z,a+(z-a)*(17-i)/t)-v/i))//1,S)
    assert t>0,(p,s,float(t))
    return t
grid=[F(i,100) for i in [0,1500,1580,1588,1590,1592,1594,1600]]
def certificate():
    low=[check(0,F(68,100),s) for s in range(2,184)]
    high=[]
    assert grid[0]==0 and grid[-1]==16
    for x,y0 in zip(grid,grid[1:]):
        assert x<y0
        vals=[check(F(i,100),F(i+1,100),0,x,y0) for i in range(68,3200)]
        high.extend(vals)
    return len(low),int(S*min(low)),len(high),int(S*min(high))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(certificate())
