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
    s=Q(8,38)
    p=Q(28,703)
    q=Q(435,120)
    X=Q(30,46)
    assert 1-2*s>=s and 1-2*s-p>=2*p*q and X>Q(1,2)
    k=Q(231,1000)
    b=Q(15000,8389)
    c=Q(29000,19199)
    assert k>s and b>c and (k+s)*b>=1-s and (k-p)*c>=2*p*q
    def M(y):
        return c*(1-y*y)+(b-c)*(y*y+Q(7,5)*y)
    negative(lambda y:(k+(1-k)*X**2-y)*M(y)-2*X**2*(1-y)**2,k)

    k7=Q(3,10)
    b7=Q(8,5)
    for i,sign in [(1,-1),(2,1)]:
        P=Q(comb(7,i),comb(39,i))
        R=Q(comb(9,i),comb(37,i))
        S=Q(comb(30,i),comb(16,i))
        assert k7**2>P*R
        assert b7*(k7**2-P*R)>S*(k7*(P+R)+2*sign*P*R)
    xx=Q(157,200)**2
    negative(lambda y:(k7+(1-k7)*xx-y)*b7*(1+y)-2*xx*(1-y),Q(43,100))

    for n in [16,30]:
        a,b,c,d=[Q(comb(n,j),comb(46,j)) for j in range(1,5)]
        slope=a-7*b+12*c-6*d
        assert slope<0
        assert 3*(b-2*c+d)+slope/46<Q(147,50)*(a-b)**2
    assert Q(147,50)-1<Q(7,5)**2
