"""Uniform bound on the second mode, 32 fermions, m=195..220. Run without -O."""
from fractions import Fraction as Q
from math import isqrt

delta=Q(31,1000)
gap=Q(17,20)
fac=Q(119,100)
r=Q(183,10000)
c=Q(13,12)
p=Q(51,10)
x=Q(8,5)


def constants(m):
    assert 195<=m<=220
    C=16-Q(240,m)
    assert Q(600,m*m)+Q(3,200)<=delta
    assert C<15 and 15-C<Q(24,100)
    assert C-(15-Q(210,m-2))>=gap
    assert 1/(4*(C-delta-1))<r
    b=1-Q(30,m-1)
    q=(delta+C*r)/b
    assert 0<b<1 and q*(15-Q(210,m-1))<p
    assert Q(m,m-15)<=c and Q(15,m)<=Q(1,13)
    assert c+c*c*C/(m-16)<fac


def up(v):
    assert v>=0
    S=10**8
    return Q(1+isqrt(v*S*S//1),S)


def box(i,limit=x):
    assert 0<=i<37
    l=Q(i,1000)
    h=l+Q(1,1000)
    t=up(fac*(delta-gap*l))
    a=t+up(c*c*p/13+c*t*up(p))
    b=up(h)
    f=up(delta+Q(24,100)*h)
    g=up(15*h)+t+c*up(r*p)
    d=limit-a*a-f*f
    det=d*(limit-b*b-g*g)-(a*b+f*g)**2
    assert d>0 and det>0
    return det


def prove():
    for m in range(195,221):constants(m)
    assert Q(37,1000)*gap>delta
    z=[box(i) for i in range(37)]
    return 26,len(z),z.index(min(z)),int(min(z)*10**8)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(prove())
