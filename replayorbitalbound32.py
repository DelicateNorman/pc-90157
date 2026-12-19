"""Alternate exact proof using only rational sign tests for the occupations."""
from fractions import Fraction as F
from math import isqrt,ceil

D=1<<36

def occupation(m,j,v,A):
    if j==1:return F(0)
    assert v>1
    # A bound t valid by either test. In the second test the parabola
    # is increasing up to sqrt((j-1)t).
    def good(t):
        return (m-j)*t<=v-1 or (4*j*j*t<=(j-1)*A and (v-1+j*t)**2>=A*(j-1)*t)
    a,b=0,D
    assert good(F(a,D)) and not good(F(b,D))
    while b>a+1:
        k=(a+b)//2
        if good(F(k,D)):a=k
        else:b=k
    assert good(F(a,D)) and not good(F(b,D))
    return F(a,D)


def upper(q):
    assert q>=0
    u=isqrt((q.numerator*D**2)//q.denominator)
    assert u**2<=q*D**2<(u+1)**2
    return F(u+1,D)


def square(m,H):
    C=[i-F(i*(i-1),m) for i in range(17)]
    v=C[16]-F(H,m*m)
    A=(m*C[16]-42+F(441,m))/v
    R=F(1,4)/(v-1)
    q=[None]*17
    b=[None]*17
    for i in reversed(range(1,17)):
        assert C[i]>=v>C[i-1]
        b[i]=v
        q[i]=1-occupation(m,i,v,A)
        v+=1-2*q[i]
    a=F(0)
    for i in range(2,17):
        c=C[i]/q[i]**2
        d=C[i-1]/q[i-1]**2
        terms=[i-b[i]/q[i],c*R*(i-1-b[i-1]/q[i-1]),
               c*d*R**2*(b[i-1]+C[i-2]*a)/b[i-1]]
        a=sum(map(upper,terms))**2
    return a


def test():
    from replayorbital32 import dimensions,setup
    out=[]
    n=0
    for b in 'ABCDEFHIJ':
        (h,H),x=setup(8,b)
        rows=[]
        for m in dimensions(b):
            a=square(m,H)
            assert 0<a<x<16-F(240*m+H,m*m)
            rows.append((a,m))
            n+=1
        a,m=max(rows)
        out.append((H,m,ceil(a*10**8)))
    return n,out
