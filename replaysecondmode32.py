"""Direct constants by dimension. Use row Gram and upper eigenvalue formula."""
from fractions import Fraction as R
from math import isqrt

S=1<<40


def root(t):
    a=isqrt(t.numerator*S*S//t.denominator)
    assert t>=0 and R(a,S)**2<=t<R(a+1,S)**2
    return R(a+1,S)


def check(m):
    n=16
    cap=R(n*(m+1-n),m)
    single=R((n-1)*(m-n),m-2)
    assert cap>single and 15>cap
    eps=R(31,1000)
    assert cap-eps<=cap-R(600,m*m)-R(15,1000)
    r=1/(4*(cap-eps-1))
    b=R(m-31,m-1)
    p=R(15*(m-15),m-1)*(r*cap+eps)/b
    u=R(15,m)
    k=1/(1-u)
    best=R(0)
    for j in range(64):
        mass=(j+1)*eps/(64*(cap-single))
        t=root((1+cap/(m-n-u*(m-n)))*k*eps*(64-j)/64)
        a=t+k*root(u*p+t*root(p)/k)
        e=root(mass)
        f=root(eps+(15-cap)*mass)
        g=root(cap*mass)+t+k*root(r*p)
        x=a*a+e*e
        y=f*f+g*g
        z=a*f+e*g
        top=(x+y+root((x-y)**2+4*z*z))/2
        assert top<R(8,5)
        best=max(best,top)
    return best


def test():
    scores=[check(m) for m in range(195,221)]
    return len(scores)*64,scores.index(max(scores))+195,-(-max(scores)*10**8//1)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(test())
