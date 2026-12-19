"""Recompute moment recurrences in variance, with centered costs."""
from fractions import Fraction as Q
from functools import cache
from math import ceil
from replayprofile14 import K,loss,upper,D,tangent

@cache
def spectrum(m,d,x,g):
    d,x,g=map(lambda v:Q(int(v.numerator),int(v.denominator)),(d,x,g))
    assert 3<=x<d<=Q(16*(m-15),m) and 0<g<=2
    weights={}
    for i in range(1,17):
        a=b=Q(0)
        mult=Q(1)
        for j in range(i,16):
            a+=mult
            b+=mult*Q(31-2*j,j)
            mult*=1-Q(2*j+2,j*(m-15+j))
        weights[i]=(a,b)
    count=pieces=0
    s=496//x
    while s>1:
        e=(m-16)*((x-1)+(d-1)*(s-1))/(4*(m-15)*(d-1)*(x-1))
        start=Q(32*s,m)+upper(g*(2*s*e-Q(2*s*s,m)))
        base=d+x*(s-1)
        W=min(32*e,2*s-2+Q(8*(m-16)*s,m-15)/(base-s))
        least=(d+(s-1)*x)*2/(m*d)
        def check(low,high=None):
            bound=start
            ratio=base
            for i in range(1,17):
                a,b=weights[i]
                y=min(bound*(a+b*e)/(ratio*i),Q(32-2*i,i)*e)
                if i==1 and high is not None:
                    y=min(y,start-least+upper(W*W*high/(4*base)))
                bound=Q(ceil(y*D),D)*i
                k=i*(m-15+i)
                value=((ratio-1+(low if i==1 else 0))*i-bound)*(m-15+i)/(k-2*i-2)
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

def shift(n,d,x,g,t):
    mu=Q(16,n)
    q=n-15
    p=Q(240,n*(n-1))
    a=Q(33,50)
    tag=0
    if g:
        y=d-Q(1,20)
        assert 3<=x<y and t>0
        u=g/(8*(x-1))
        rhs=(t-a*u/(2*(d-p)))
        if rhs>=0 and 8*q*n*(y-1)*rhs**2>=g*((q-1)*n-4*q*(y-1)):
            tag=1
        else:
            assert n>32
            tag=2
            f=tangent(n,d)
            m=Q(q-2,q)
            numer=mu*(1-mu)*(mu+m*d)
            den=d*d*(q-2+2*mu)/q-(2*d-1)*mu**2
            sn=(1-2*mu)*(mu+m*d)+mu-mu**2
            sd=2*d*d/q-(4*d-2)*mu
            s=(den*sn-numer*sd)/den**2
            assert s>0 and f(mu)==numer/den
            V=15*(n-16)+n*(Q(K[n],1000)**2-Q(loss[n],1000))
            b=(d/V-f(mu))/s
            def den0(z):return y*y*(m+(1-m)*z)-(2*y-1)*z*z
            for i in range(64):
                l,r=Q(i,64),Q(i+1,64)
                L=min(den0(l),den0(r))
                val=(r+m*d)*(2*d*(m+(1-m)*r)-2*l*l)-m*L
                assert 1/V+r*(1-l)*max(0,val)/L**2<s/3
            assert 2*(d-p)*(t+b)>=a*g/(8*(x-1))
            assert (y-p)**2+2*a*(y-p)*(Q(1,60)-b)+a*a*u<=(d-p+a*t)**2
    else:
        y=d
        u=Q(max(16,n-16),n)**2
    for r in (x,y):
        assert (r-p)**2+2*a*(r-p)*(mu-r/q)+a*a*u<=(d-p+a*t)**2
    return int(tag==2)
