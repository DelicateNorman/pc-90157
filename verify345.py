"""Exact checks of stability, projection and the revised (3,3,6) upper bound."""
from fractions import Fraction as Q
from math import comb
from itertools import pairwise
from scalar import coef

F0=Q(20*comb(9,3),comb(12,3))
H=Q(169,20)
U345=Q(980441,93150)
L=U345/H
c2=Q(16,20)
C=(2+Q(100,231)-c2*Q(25,22))/(2-c2)
p0=(H+1+Q(400,2024)-c2*Q(225,276))/(2-c2)

def stability():
    T=Q(980,99)
    b=Q(39,40)
    F=b*b*T
    assert F==Q(8281,880)
    # On [1/2,24/25] the second derivative is positive:
    # the first term is >= -3/2 divided by at least 56/4.
    assert Q(3,4)-Q(3,2)/14>0
    for p,root in [(Q(1,2),None),(Q(24,25),Q(1,5))]:
        if root is None:
            assert (Q(9,14)+Q(5,14)*p+1-p)**2*p<b*b
        else:
            assert (Q(9,14)+Q(5,14)*p)**2*p<(b-root**3)**2
    assert Q(6,7)-Q(1,5)-Q(5,28*25)==Q(13,20)
    for p in [Q(1,8),Q(1,2)]:
        assert (p+Q(3,14)*(1-p))**2<b*b*p
        assert max(0,(1-3*p)/2)**2<b*b*p
    U=Q(64,25)
    assert U*(U-Q(1,3))-Q(17,3)==Q(21,625)
    h=Q(1,14)
    bracket=F/((1+3*h)**2*(U+Q(1,3)))-Q(11,5)
    assert bracket==Q(11369,1970980)>0
    # Sum the affine tangent by its slope and intercept.
    def margin(z):
        slope=z*(1-(1+3*h)**-2)-22*h/5
        origin=h*h*(Q(11,5)-3*z/(1+3*h)**2)
        M=6*z-8-Q(56**2,2024)+Q(9*28**2,5*276)
        return 28*slope+276*origin-M
    assert margin(T)>margin(F)==Q(634917,6230840)>0
    assert margin(F-1)<0
    print("balanced cutoff",F,"bracket",bracket,"margin",margin(F))

    r=Q(14,15)
    assert (r+2)**2/9<Q(24,25)
    assert (Q(9,10)-4*r/7)**2>1-r*r
    assert Q(1,20)>1-b*b==Q(79,1600)
    K=Q(245,33)
    assert 4*K/3==T
    # Mean squared overlap in odd dimension and the two projection factors.
    budget=Q(23,15*9)
    odd=K*Q(17*15,23*9)*(1-(1-b*b)*(1-budget))
    assert odd*Q(18*16,24*10)==U345==Q(980441,93150)
    assert U345<Q(8330,759)
    R=Q(37,5)/Q(147,22)
    assert R*(21*R-1)/(8*R+12)>U345/Q(98,11)
    print("odd bound",odd,"F345 bound",U345,"F255 below 37/5")

def verify(j,row):
    b,c,h,k,r,e=[Q(x,10**6) for x in row]
    assert (e<0)==(j==1)
    threshold=Q(4,3)
    u0=h/k
    low,high=Q(20104,10000),Q(20106,10000)
    assert 0<u0<Q(1,2)<threshold<low<high<Q(5,2)
    tests=[]
    def check(G,degree,l,z):
        assert l<z
        v=coef(G,degree,Q(l),Q(z))
        assert min(v)>0
        tests.extend(v)
    def AB(u,mode,above=False):
        w=k*u-h
        A=Q(1,25)-c
        B=(Q(2,5)+b)*u+r*u*u+e*above
        if mode==1:
            return A+w/(2-L), B+w*(1+2*u)*L/(2*(2-L))
        assert mode==2 and above
        return A+w, B+w*(Q(1,2)+Q(21,4)/u)
    # Cancel a common factor u^2 in the first discriminant.
    assert Q(1,25)-c-h/2>0
    check(lambda u:4*(Q(1,25)-c+(k*u-h)/2)-(Q(2,5)+b+r*u)**2,2,0,u0)
    def G(u):
        A,B=AB(u,1)
        return 4*u*u*A-B*B
    for l,z in pairwise([u0,Q(7,50),Q(3,20),Q(31,200),Q(4,25),Q(17,100),
                         Q(9,50),Q(1,5),Q(3,10),Q(1,2)]):
        check(G,4,l,z)
    for l,z,mode in [(Q(1,2),threshold,1),(threshold,high,1),(low,Q(5,2),2)]:
        def end(u):
            A,B=AB(u,mode,l>=threshold)
            D=1+5*L*u/(7-L) if mode==1 else 1+Q(35,8)/u
            scale=1 if mode==1 else u*u
            return scale*(u*u-A*D*D),scale*(u*u+A*D*D-B*D)
        for i in (0,1):check(lambda u:end(u)[i],mode+2,l,z)
    gap=15*b+66*c+j*e+r*p0-(3+p0)/H+Q(9,25)
    slope=C*(r-1/H)+4/H-5*k
    assert min(gap,slope,r-1/H)>0
    print("case",j,"positive coefficients",len(tests),"gap",gap,"slope",slope)

if __name__=='__main__':
    stability()
    assert F0==Q(84,11) and U345==Q(980441,93150)
    assert C==Q(80,63) and p0==Q(1979,264)
    assert p0-(H-F0)/(2-c2)==Q(5,2)**2+275*Q(1,22)**2
    print(F0,U345,L,C,p0)
    verify(1,[-98575,11690,11160,122700,240220,-199400])
    verify(2,[-65160,8130,7650,80660,145930,120600])
