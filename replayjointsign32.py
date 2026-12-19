"""Independent all-frame signs for (8,8,29)."""
from fractions import Fraction as Q
from math import comb as C
from replayshortpower32 import COEF,expression,approximate,positive

def check():
    approximate(COEF)
    assert Q(16*29,45)<Q(13,4)**2
    p=expression(COEF,45)
    p[()]-=Q(15,2000)
    assert positive(p)==135751
    def contrast(l):
        def E(i):
            return Q(sum(C(l,j)*C(45-l,16-j)*(45*j-16*l)**i for j in range(min(l,16)+1)),C(45,16))
        return Q(l*(45-l)**4+(45-l)*l**4,(45*l*(45-l))**2),E(4)/E(2)**2
    x,u=contrast(1)
    y,v=contrast(22)
    assert u<v and u+(v-u)*(Q(1,45)-x)/(y-x)<Q(43,25)**2
    K=Q(89,400)
    a=b=Q(1)
    P=[]
    for i in range(8):
        a*=Q(8-i,37-i)
        b*=Q(29-i,16-i)
        assert a<K
        assert a*(1+2*b if i else 1)<=Q(21,37)
        P.append(2*b*a*(K+(-a if i==0 else a))/(K*K-a*a))
    lam=Q(75,86)*(P[0]-P[1])
    r=P[0]-lam
    assert lam>0 and r==P[1]+Q(11,75)*lam and min(r-q-Q(31,25)*lam for q in P[2:])>0
    def value(y):return (5000*y+1)**2/7650000
    for i in range(8192):
        l=K+(1-K)*i/8192
        h=l+(1-K)/8192
        cost=r*(1-l*l)+lam*(value(h)+h*h/10)
        assert (K-l+Q(29,45)**2*(1-K))*cost<2*Q(29,45)**2*(1-h)**2
    # Use distance to K as the variable in the last two concave quadratics.
    for t in (Q(0),value(K)*25/86,K):
        assert 1-Q(11,10)*(K-t)**2-value(K)-min(value(K),Q(86,25)*t)>Q(6,5)*(Q(5537,10000)+(K-t)**2-K*K)
    print('Newton',len(p),135751,'overlap intervals',8192)
