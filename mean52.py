"""Mean creation estimates for the 50-, 52- and 54-orbital tests; all constants rational."""
from fractions import Fraction as Q
from functools import cache
from math import prod
from mean48 import boxes

PARAM={
    (6,7,12): (800,5710),
    (6,8,11): (750,5760),
    (6,9,10): (700,5780),
    (7,7,11): (650,5755),
    (7,8,10): (650,5800),
    (7,9,9): (600,5810),
    (8,8,9): (550,5810),
    (6,7,13): (900,5901),
    (6,8,12): (800,5952),
    (6,9,11): (750,5984),
    (6,10,10): (750,5997),
    (7,7,12): (750,5957),
    (7,8,11): (700,6002),
    (7,9,10): (650,6020),
    (8,8,10): (600,6025),
    (6,7,14): (940,6077),
    (6,8,13): (860,6142),
    (6,9,12): (780,6180),
    (6,10,11): (780,6206),
    (7,7,13): (820,6148),
    (7,8,12): (740,6199),
    (7,9,11): (660,6224),
    (7,10,10): (660,6237),
    (8,8,11): (620,6230),
    (8,9,10): (580,6249),
}
Y={25:[
    (58,47,38,274,166,102),
    (66,56,47,339,217,145),
    (74,63,55,403,271,190),
    (81,70,62,467,324,237),
    (86,76,69,528,378,284),
    (91,82,75,587,430,332),
    (95,86,80,642,480,378),
],26:[
    (58,48,38,268,163,101),
    (67,56,47,332,214,142),
    (74,64,55,396,266,187),
    (81,71,63,459,320,234),
    (87,77,69,521,373,281),
    (92,83,75,580,425,328),
    (97,87,81,636,475,374),
    (100,91,85,688,523,420),
],27:[
    (58,48,38,263,160,99),
    (67,56,47,326,210,140),
    (75,64,55,389,262,184),
    (82,71,63,452,315,230),
    (88,78,70,513,367,277),
    (93,84,76,573,420,324),
    (98,89,82,629,470,371),
    (102,93,87,683,519,416),
    (105,96,91,731,565,460),
]}
XI={25:Q(51,20),26:Q(13,5),27:Q(53,20)}


def repeated():
    # Squared overlap of a repeated position with P_7.
    def gap(w):
        b=(1-w)*Q(7,51)-w*Q(7,18)
        v=Q(11,36)*(w+(1-w)*Q(60,221))
        return (1-b)*(1-v)/5-v*(1+b)
    c=gap(0)
    a=(gap(-1)+gap(1))/2-c
    b=gap(1)-c-a
    assert c>0 and 4*a*c>b*b


def G(x,m):
    u=x-Q(1,3)
    tau=1-Q(2,m-5)
    return (Q(1,3)+tau*u)/(Q(1,3)+Q(3,2)*(u-Q(1,3))**2+3*tau*u*u)


@cache
def line(k,s,H,m):
    xi=XI[m]
    e=(s-1)*G(xi,m)+G(H if s<20 else xi,m)
    def c(r):return 1-Q(2*r+2,r*(m+1-k+r))
    def upper(p):
        v=[Q(0)]*(p//2+2)
        for i in range(p//2,0,-1):
            v[i]=1+c(i)*v[i+1]+(p-2*i)*e/i
        return v
    a,b=upper(2*k)[4],Q(0)
    Z=upper(2*k-1)
    w=Y[m][k-6]
    for i in (3,2,1):
        y=Q((20-s)*w[i-1]+(s-2)*w[i+2],180)
        d=2*y-1-c(i)*a
        assert d>0
        a,b=y*y/d,(prod(Z[1:i+1])/i+c(i)*b)/d
    return a,b

def steps(ks,H):
    m=sum(ks)
    xi=XI[m]
    for s in range(2,21):
        L=(s-1)*xi+(H if s<20 else xi)
        a,b=zip(*(line(k,s,H,m) for k in ks))
        yield L-(s+sum(a)+2*s*max(b))/3


@cache
def check(ks,sigma,*eta):
    assert len(eta)==3 and ks in PARAM
    P,H=[Q(v,1000) for v in PARAM[ks]]
    if ks==(7,7,11):
        repeated()
        assert Q(2,5)+Q(eta[-1],1000)**2<=P
        n=0
    else:
        n=boxes(ks,sigma,eta,P)
    m=sum(ks)
    Z=sum(k*(m+1-k) for k in ks)-m*(3-P)
    assert Q(27,2)*(H-Q(1,3))*(H-Q(2,3))>Z
    gaps=list(steps(ks,H))
    assert min(gaps)>0
    return n,min(gaps)*1000//1,gaps[-1]*1000//1
