"""Algebraic and phase inequalities for the paired-overlap bounds."""
from fractions import Fraction as Q
from math import comb


def negative(f,left):
    # Four evaluations -> Bernstein coefficients on [left,1].
    a,b,c,d=[f(left+(1-left)*Q(j,3)) for j in range(4)]
    u=27*b-8*a-d
    v=27*c-a-8*d
    assert max(a,d,2*u-v,2*v-u)<0


def verify():
    s=Q(8,39)
    p=Q(28,741)
    q=Q(465,120)
    X=Q(31,47)
    assert 1-2*s>=s and 1-2*s-p>=2*p*q and X>Q(1,2)
    k=Q(6,25)
    b=Q(25,14)
    c=Q(29,20)
    assert k>s and b>c and (k+s)*b>=1-s and (k-p)*c>=2*p*q
    def M(y):
        return c*(1-y*y)+(b-c)*(y*y+Q(7,5)*y)
    negative(lambda y:(k+(1-k)*X**2-y)*M(y)-2*X**2*(1-y)**2,k)

    k7=Q(3,10)
    b7=Q(163,100)
    for i,sign in [(1,-1),(2,1)]:
        P=Q(comb(7,i),comb(40,i))
        R=Q(comb(9,i),comb(38,i))
        S=Q(comb(31,i),comb(16,i))
        assert k7**2>P*R
        assert b7*(k7**2-P*R)>S*(k7*(P+R)+2*sign*P*R)
    xx=Q(9,16)
    negative(lambda y:(k7+(1-k7)*xx-y)*b7*(1+y)-2*xx*(1-y),Q(1,2))

    for n in [16,31]:
        a,b,c,d=[Q(comb(n,j),comb(47,j)) for j in range(1,5)]
        slope=a-7*b+12*c-6*d
        assert slope<0
        assert 3*(b-2*c+d)+slope/47<Q(147,50)*(a-b)**2
    assert Q(147,50)-1<Q(7,5)**2
    # Test the sine bound at squared first-level mass .82.
    t=Q(3,4)
    r=Q(82,100)
    assert Q(16,25)**2<r/2
    assert Q(33,25)**2>Q(147,50)*(1-r/2)
    assert t*Q(16,25)-Q(8,25)*t*t*Q(33,25)>k
    assert Q(45,47)*(1-k*k-r)>Q(117,1000)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    verify()
    print('two negative cubics, two fourth moments and three level comparisons')
