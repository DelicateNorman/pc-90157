"""Full validation of mode counts by unrolling odd bounds and trisecting variance."""
from fractions import Fraction as Q
from functools import cache
from math import ceil
from replayjointprofile32 import upper,D,tangent


def boxes():
    # Direct translated power coefficients, scaled by 6 and 2.
    n=288
    def raw(i,j):
        # y=i/n; p=j/n. Multiply the difference by 7500 n^4.
        return 121*n*(i*i*(14*n+j)-15*(2*i-n)*j*j)-500*(i-n)*(15*j+14*i)*j*(n-j)
    def cubic(a,b,c,d):
        return (6*a,-11*a+18*b-9*c+2*d,6*a-15*b+12*c-3*d,-a+3*b-3*c+d)
    def quad(a,b,c):
        return (2*a,4*b-c-3*a,a+c-2*b)
    worst=10**30
    for i in range(3*n,32*n//3,8):
        for j in range(n):
            f=[cubic(*(raw(i+8*k,j+h) for h in range(4))) for k in range(3)]
            a=[v for terms in zip(*f) for v in quad(*terms)]
            worst=min(worst,a[0]+sum(min(t,0) for t in a[1:]))
    assert worst>0,worst
    return worst

@cache
def spectrum(d,x,g):
    d,x,g=map(lambda v:Q(int(v.numerator),int(v.denominator)),(d,x,g))
    assert 3<=x<d<=Q(32,3) and 0<g<=2
    weights={}
    for i in range(1,17):
        a=b=Q(0)
        mult=Q(1)
        for j in range(i,16):
            a+=mult
            b+=mult*Q(31-2*j,j)
            mult*=1-Q(2*j+2,j*(30+j))
        weights[i]=(a,b)
    count=pieces=0
    s=496//x
    while s>1:
        e=121*((x-1)+(d-1)*(s-1))/(500*(d-1)*(x-1))
        start=Q(32*s,45)+upper(g*(2*s*e-Q(2*s*s,45)))
        base=d+x*(s-1)
        W=min(32*e,2*s-2+Q(968*s,125)/(base-s))
        least=(d+(s-1)*x)*2/(45*d)
        def check(low,high=None):
            bound=start
            ratio=base
            for i in range(1,17):
                a,b=weights[i]
                y=min(bound*(a+b*e)/(ratio*i),Q(32-2*i,i)*e)
                if i==1 and high is not None:
                    y=min(y,start-least+upper(W*W*high/(4*base)))
                bound=Q(ceil(y*D),D)*i
                k=i*(30+i)
                value=((ratio-1+(low if i==1 else 0))*i-bound)*(30+i)/(k-2*i-2)
                ratio=Q((D*value.numerator)//value.denominator,D)
                if ratio<=0:return False
            return True
        if check(0):pieces+=1
        else:
            assert check(16)
            pieces+=1
            def split(a,b):
                if check(a,b):return 1
                assert b-a>Q(1,10**8)
                h=(b-a)/3
                return sum(split(a+k*h,a+(k+1)*h) for k in (2,1,0))
            pieces+=split(Q(0),Q(16))
        count+=1
        s-=1
    return count,pieces

def shift(d,x,g,t):
    mu=Q(16,45)
    p=Q(4,33)
    a=Q(33,50)
    if g:
        f=tangent(45,d)
        m=Q(14,15)
        numer=mu*(1-mu)*(mu+m*d)
        den=d*d*(14+mu)/15-(2*d-1)*mu**2
        sn=(1-2*mu)*(mu+m*d)+mu-mu**2
        sd=d*d/15-(4*d-2)*mu
        s=(den*sn-numer*sd)/den**2
        assert s>0 and f(mu)==numer/den
        V=435+45*(Q(89,400)**2-Q(5537,10000))
        b=(d/V-f(mu))/s
        y=d-Q(1,20)
        assert 3<=x<y
        # The denominator is increasing in the spectral variable
        # and is concave in the occupation.
        L=min(m*y*y,(y-1)**2)
        assert Q(1,V)+(2*d*(1+m*d)-m*L)/(4*L**2)<s/3
        assert 2*(d-p)*(t+b)>=a*g/(8*(x-1))
        u=g/(8*(x-1))
        assert y-p+a*(Q(1,60)-b)>0
        assert (y-p)**2+2*a*(y-p)*(Q(1,60)-b)+a*a*u<=(d-p+a*t)**2
    else:
        y=d
        u=Q(29,45)**2
    for r in (x,y):
        assert (r-p)**2+2*a*(r-p)*(mu-r/30)+a*a*u<=(d-p+a*t)**2
