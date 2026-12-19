"""Second check using subset counts and closed interval upper bounds."""
from fractions import Fraction as R
from math import comb as C


def contrast(n,L):
    # L entries of 46-L and 46-L entries of -L.
    def moment(j):
        return R(sum(C(L,h)*C(46-L,n-h)*(46*h-n*L)**j
                     for h in range(0,min(n,L)+1)),C(46,n))
    t=R(L*(46-L)**4+(46-L)*L**4,(46*L*(46-L))**2)
    return t,moment(4)/moment(2)**2


def small():
    for n in (16,30):
        x,v=contrast(n,1)
        y,w=contrast(n,23)
        slope=(w-v)/(y-x)
        assert slope<0 and v+slope*(R(1,46)-x)<R(147,50)<1+R(7,5)**2
    a=R(231,1000)
    for n,K,B,D,X in [(7,R(3,10),R(8,5),R(8,5),R(157,200)),
                      (8,a,R(15000,8389),R(29000,19199),R(15,23))]:
        for level in range(1,n+1):
            p,q=[R(C(j,level),C(46-j,level)) for j in (n,16-n)]
            h=R(C(30,level),C(16,level))
            sign=-1 if level==1 else 1
            charge=B if level==1 else D
            assert K*K>p*q
            assert charge*(K*K-p*q)>=h*(K*(p+q)+sign*2*p*q)
            if n==8 and level>=2:assert 1-R(16,38)-p>=2*p*h
        for j in range(3000):
            lo=(R(43,100) if n==7 else a)
            u=lo+(1-lo)*j/3000
            v=u+(1-lo)/3000
            M=D*(1-u*u)+(B-D)*(v*v+R(7,5)*v)
            assert max(0,K-u+(1-K)*X*X)*M<2*X*X*(1-v)**2 or K-u+(1-K)*X*X<0
    return True
