"""Exact arithmetic for phases.md. Run without -O."""
from fractions import Fraction as Q
from math import comb
from itertools import pairwise
from scalar import coef

F0=Q(20*comb(9,3),comb(12,3))
H=Q(83,10)
U345=Q(31028417,3036000)
L=U345/H
c2=Q(16,20)
C=(2+Q(100,231)-c2*Q(25,22))/(2-c2)
p0=(H+1+Q(400,2024)-c2*Q(225,276))/(2-c2)

def phase():
    tau=Q(3,4)
    # E(S^3), E(S^4) from falling factorial moments.
    p=[Q(comb(12-i,4-i),495) for i in range(5)]
    v=p[1]-p[2]
    assert v==Q(8,33)
    assert (p[1]-3*p[2]+2*p[3])**2==Q(33,50)*v**3
    assert Q(33,50)<Q(13,16)**2
    for b in (Q(0),Q(1)):
        raw=p[1]*b+p[2]*(3-7*b)+6*p[3]*(2*b-1)+p[4]*(3-6*b)
        assert raw==v*v*(7-4*b)*33/80
    # Taylor bounds for |x|<=5/2: alternating tails starting at x^3.
    a=Q(5,2)
    assert tau*tau*11<a*a
    assert Q(1,6)-a*a/40>0
    assert a/6-a**3/120+a**5/5040<Q(1,3)
    assert Q(7,100)<Q(6,5)*Q(17,50)**2-Q(3,50)<Q(2,25)
    # For x=1/20 use 11/50 as a lower bound on sqrt(x).
    for x,t in [(Q(1,20),Q(11,50)),(Q(17,50)**2,Q(17,50))]:
        assert t*t<=x
        low=Q(1,2)-3*x/2+Q(193,200)*t-Q(5,7)*(6*x/5-Q(3,50))
        assert low>Q(77,100)**2
    def gap(v):
        k=Q(11,4)-Q(33,20)*v*v
        w=tau-tau**3*k/6
        mean=tau**3*Q(13,16)*v/6+tau**5*k/36
        R=tau**4*k/9-(tau-w)**2
        return Q(77,100)*w-Q(17,50)*(1+mean)-R/2-Q(2,25)/2
    vals=coef(gap,4,Q(0),Q(1))
    assert min(vals)>0
    print("phase test positive coefficients",vals)

def balance():
    scale=Q(980,99)
    c=Q(193,200)
    F=scale*c*c
    x=Q(17,50)**2
    for P in (x,Q(1,2)):
        assert (P+3*(1-P)/14)**2<c*c*P
        assert max(0,(1-3*P)/2)**2<c*c*P
    U=Q(2511,1000)
    assert U*(U-Q(1,3))>Q(2,9)*Q(123,5)
    h=Q(711,10000)
    assert F/((1+3*h)**2*(U+Q(1,3)))>Q(11,5)
    def gap(F):
        f=F*h*h/(h+Q(1,3))-11*h*h/5
        df=F*h*(h+Q(2,3))/(h+Q(1,3))**2-22*h/5
        return 276*f+(28-276*h)*df-6*F+8+Q(56**2,2024)-Q(9*28**2,5*276)
    assert gap(scale)>gap(F)>0
    print("cubic lower threshold",F,"tangent margin",gap(F))
    def endpoint(p,s):
        # sqrt(p) a + sqrt(1-p) b < s
        A=p*((9+5*p)/14)**2
        D=(1-p)**3
        assert s*s>A+D and (s*s-A-D)**2>4*A*D
    endpoint(Q(1,2),c)
    assert Q(23,135)<Q(5,12)**2
    for l,r,p,v,s in [(965,975,940,908,939),(975,985,960,939,881),(985,1000,976,960,830)]:
        l,r,p,v,s=[Q(t,1000) for t in (l,r,p,v,s)]
        endpoint(p,l)
        assert 9*p>(v+2)**2 and s>4*v/7 and (s-4*v/7)**2>1-v*v
        assert s<l and (17*r+7*s)/24<c
    assert Q(245,33)*Q(17*15,23*9)*c*c*Q(18*16,24*10)==U345
    print("three spectral intervals passed; upper bound",U345)

def mixed():
    trial=Q(147,22)
    R=Q(727,100)/trial
    gaps=[Q(98,11)*R*(21*R-1)/(8*R+12)-U345]
    for a,F,m,rhs in [(Q(227,40),Q(60,11),38,H),(Q(6817,1000),Q(70,11),41,H+U345)]:
        gaps.append(a*(m*a-2*F)/(6*a+9*F)-(a if m==38 else 0)-rhs)
    assert min(gaps)>0
    print("ten-form and mixed comparison gaps",gaps)

def verify(j,row):
    b,c,h,k,r,e=[Q(x,10**6) for x in row]
    assert (e<0)==(j==1)
    threshold=Q(127,100)
    u0=h/k
    low,high=Q(202465,100000),Q(202467,100000)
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

if __name__=="__main__":
    phase()
    balance()
    assert C==Q(80,63) and p0==Q(973,132) and F0==Q(84,11)
    verify(1,[-99960,11730,11498,129300,251220,-234190])
    verify(2,[-64990,8035,7785,83950,150170,114945])
    mixed()
