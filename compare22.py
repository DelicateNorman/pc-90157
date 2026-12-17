"""Rational checks for the 22-orbital estimates, using only the standard library."""
from fractions import Fraction as Q
from itertools import pairwise
from math import comb
from scalar import coef

TRIAL=Q(224,33)
PARAMETERS=[
    (TRIAL,Q(35,32),Q(1),Q(20734,10000),Q(20735,10000),
     [(640,-99600,9470,15090,160700,316000,-399000),
      (420,-57330,5250,11490,127000,183700,90200)]),
    (Q(157,20),Q(325,33)/Q(157,20),Q(7,5),Q(19736,10000),Q(19737,10000),
     [(540,-86100,8640,13400,122300,223000,-152000),
      (360,-58500,6270,9000,80200,140900,120600)])]

def run(mode,j):
    F,L,threshold,lower,upper,rows=PARAMETERS[mode]
    a,b,c,h,k,r,e=[Q(v,10**6) for v in rows[j-1]]
    p=Q(369,55)+Q(9,10)*(F-TRIAL)
    C=Q(121,95)
    gap=231*a+15*b+66*c+r*p+j*e-(9-Q(72,11)+p)/F+Q(9,25)
    slope=r*C-5*k+(4-C)/F
    assert min(gap,slope,r-1/F,h/22-a)>0
    assert (j==1)==(e<0)
    w=lambda x:k*x-h
    def A(i,x):
        return Q(1,25)-c+w(x)*[Q(1,2),1/(2-L),Q(2,3)][i]
    def B(i,x,high):
        g=Q(1,22)
        if i==1:g=Q(6,11)+(L*x+L-1)/(2-L)
        if i==2:g=Q(6,11)-2*x/3+Q(45,8)/x
        return a+(b+Q(2,5))*x+r*x*x+high*e+w(x)*g
    assert A(0,Q(0))>0
    polys=[]
    def cover(G,n,cuts):
        for l,z in pairwise(cuts):
            assert l<z
            vals=coef(G,n,Q(l),Q(z))
            assert min(vals)>0
            polys.extend(vals)
    t=h/k
    first=Q(j if mode==0 else 3-j,10000)
    cover(lambda x:-B(0,x,0),2,[0,first])
    cover(lambda x:4*x*x*A(0,x)-B(0,x,0)**2,4,
          [first,Q(1,100),Q(1,50),Q(1,40),Q(1,20),t])
    cover(lambda x:4*x*x*A(1,x)-B(1,x,0)**2,4,
          [t,Q(7,50),Q(3,20),Q(4,25),Q(1,5),Q(3,10),Q(1,2)])
    assert threshold<lower<upper
    for l,z,i,high in [(Q(1,2),threshold,1,0),(threshold,upper,1,1),
                       (lower,Q(27,11),2,1)]:
        D=lambda x:1+5*L*x/(7-L) if i==1 else (18-10*x+Q(675,8)/x)/13
        U=lambda x:1 if i==1 else x*x
        n=3 if i==1 else 5
        cover(lambda x: U(x)*(x*x-A(i,x)*D(x)**2),n,[l,z])
        cover(lambda x: U(x)*(x*x+A(i,x)*D(x)**2-B(i,x,high)*D(x)),n,[l,z])
    print("mode",mode,"row",j,"gap",gap,"slope",slope,len(polys),"positive coefficients")

def dim_bound(a,b,c,M):
    n=2*(a+b+c)
    # Count ordered removals and check the unconditioned binomial expression.
    left=(2*c)*(2*c-1)
    right=(n-2*a)*(n-2*b)*(n-2*a-1)*(n-2*b-1)
    value=M*Q(right,n*(n-1)*left)
    assert value==M*Q(comb(n-2*a,2)*comb(n-2*b,2),comb(n,2)*comb(2*c,2))
    return value

if __name__=="__main__":
    cases=[(3,3,5,Q(35,6)),(3,4,4,Q(35,6)),(2,4,5,Q(5)),(2,3,6,Q(14,3))]
    caps=[dim_bound(*x) for x in cases]
    assert caps==[Q(800,99),Q(325,33),Q(221,33),Q(680,121)]
    print("dimension bounds:",*caps)
    for mode in range(2):
        for j in (1,2):
            run(mode,j)
