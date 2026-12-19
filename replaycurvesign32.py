"""Second check using subset counts and closed interval upper bounds."""
from fractions import Fraction as R
from math import comb as C


def contrast(n,L):
    # L entries of 47-L and 47-L entries of -L.
    def moment(j):
        return R(sum(C(L,h)*C(47-L,n-h)*(47*h-n*L)**j
                     for h in range(0,min(n,L)+1)),C(47,n))
    t=R(L*(47-L)**4+(47-L)*L**4,(47*L*(47-L))**2)
    return t,moment(4)/moment(2)**2


def small():
    for n in (16,31):
        x,v=contrast(n,1)
        y,w=contrast(n,23)
        slope=(w-v)/(y-x)
        assert slope<0 and v+slope*(R(1,47)-x)<R(147,50)<1+R(7,5)**2
    # Square twice after verifying the sign of the difference.
    r=R(41,50)
    z=R(3,4)**2*r/2
    e=R(8,25)**2*R(3,4)**4*R(147,50)*(1-r/2)
    a=R(6,25)
    assert z>e+a*a and (z-e-a*a)**2>4*e*a*a
    assert 512*a*a+465*r+420*(1-r-a*a)<465+47*a*a-R(5499,1000)
    for n,K,B,D,X in [(7,R(3,10),R(163,100),R(163,100),R(3,4)),
                      (8,a,R(25,14),R(29,20),R(31,47))]:
        for level in range(1,n+1):
            p,q=[R(C(j,level),C(47-j,level)) for j in (n,16-n)]
            h=R(C(31,level),C(16,level))
            sign=-1 if level==1 else 1
            charge=B if level==1 else D
            assert K*K>p*q
            assert charge*(K*K-p*q)>=h*(K*(p+q)+sign*2*p*q)
            if n==8 and level>=2:assert 1-R(16,39)-p>=2*p*h
        for j in range(1000):
            lo=(R(1,2) if n==7 else a)
            u=lo+(1-lo)*j/1000
            v=u+(1-lo)/1000
            M=D*(1-u*u)+(B-D)*(v*v+R(7,5)*v)
            assert max(0,K-u+(1-K)*X*X)*M<2*X*X*(1-v)**2 or K-u+(1-K)*X*X<0
    return True
