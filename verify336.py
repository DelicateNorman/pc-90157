"""Exact scalar check of the (3,3,6) estimate using rational arithmetic."""
from fractions import Fraction as Q
from math import comb
from itertools import pairwise
from scalar import coef

F0=Q(20*comb(9,3),comb(12,3))
H=Q(103,12)
U345=Q(245,33)*Q(comb(18,2)*comb(16,2),comb(24,2)*comb(10,2))
L=U345/H
c2=Q(16,20)
C=(2+Q(100,231)-c2*Q(25,22))/(2-c2)
p0=(H+1+Q(400,2024)-c2*Q(225,276))/(2-c2)

def verify(j,row):
    b,c,h,k,r,e=[Q(x,10**6) for x in row]
    assert (e<0)==(j==1)
    threshold=Q(4,3)
    u0=h/k
    low,high=Q(19772,10000),Q(19773,10000)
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
            T=(8+Q(42,17)/u)/17
            D=2*T-1+L*(1+u-T) if mode==1 else T+Q(21,4)/u
            scale=u*u
            return scale*(u*u-A*D*D),scale*(u*u+A*D*D-B*D)
        for i in (0,1):check(lambda u:end(u)[i],6-mode,l,z)
    gap=15*b+66*c+j*e+r*p0-(3+p0)/H+Q(9,25)
    slope=C*(r-1/H)+4/H-5*k
    assert min(gap,slope,r-1/H)>0
    print("case",j,"positive coefficients",len(tests),"gap",gap,"slope",slope)

if __name__=='__main__':
    assert F0==Q(84,11) and U345==Q(8330,759)
    # The conditional avoidance comparison at n=4/17.
    n=Q(4,17)
    assert H*(1-2*n)-Q(224,33)*Q(17**2,23*11)*(1-n)**2==Q(5633,567732)
    assert 2*n==Q(8,17) and (6-24*n)*(3-11*n)==Q(42,289)
    assert C==Q(80,63) and p0==Q(6025,792)
    assert p0-(H-F0)/(2-c2)==Q(5,2)**2+275*Q(1,22)**2
    print(F0,U345,L,C,p0)
    verify(1,[-102958,12413,11053,113710,237158,-195530])
    verify(2,[-64567,8205,7329,71551,135988,134601])
