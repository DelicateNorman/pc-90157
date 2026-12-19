"""Recompute a slightly looser two-mode bound using the row Gram and a dyadic grid."""
try:
    from gmpy2 import mpq as R
except ImportError:
    from fractions import Fraction as R
from math import isqrt

S=1<<46


def hi(t):
    j=isqrt(int(t.numerator*S*S//t.denominator))
    assert j*j<=S*S*t<(j+1)**2
    return R(j+1,S)


def case(m,loss,limit):
    n=16
    C=R(n*(m+1-n),m)
    single=R((n-1)*(m-n),m-2)
    eps=R(loss,m**2)
    k=R(m,m-n+1)
    w=eps/(C-single)
    assert 0<w<1 and single<C<n-1
    L=C-eps
    r=R(1)/(4*L-4)
    D=R(n*(m-n),m-1)
    b=R(m-2*n+1,m-1)
    assert 0<2*r<1 and 2*L>D
    # Drop the positive (1-b)*r in the denominator of the occupation bound.
    p=(D*(1-r)-L*(1-2*r))/b
    assert 0<p<1
    P=p*R((n-1)*(m-n+1),m-1)
    u=R(n-1,m)
    B=eps*k*(1+C*k/(m-n))
    best=0
    for j in range(256):
        s=w*(j+1)/256
        t=hi(B*(256-j)/256)
        a=t+k*hi(u*P+t*hi(P)/k)
        e=hi(s)
        f=hi(eps+(n-1-C)*s)
        g=hi(C*s)+t+k*hi(r*P)
        x=a*a+e*e
        y=f*f+g*g
        z=a*f+e*g
        top=(x+y+hi((x-y)**2+4*z*z))/2
        assert top<limit,(m,loss,j)
        best=max(best,top)
    return best


def test():
    records=[]
    for h,x in zip([800,1150,1500,1800,2000],[R(13,5),3,R(18,5),R(21,5),R(9,2)],strict=True):
        a,m=max((case(m,h,x),m) for m in range(195,129,-1))
        records.append((h,m,int(-(-a*10**8//1))))
    assert (2500-2000)*10<130**2
    return 66*5*256,records


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(test())
