"""Rational phase comparisons on the 16-subsets of 35 positions."""
from fractions import Fraction as Q
from math import comb,factorial
from shortpower32 import square,moments,mix,mul,certificate
from outerbound32 import up
M,N=35,16
VAR=Q(152,595)
K=Q(2963,10000)
A,C=Q(1,25),Q(1077,1000)
L=Q(32178,100000)
EPS=Q(151,100000)
V=Q(2757,10000)
P,F,H,F2,H2,F3,H3,F4,H4=[[Q(a,10**13) for a in g] for g in [[0,17143937983831,0,-8371997637205,0,1203504772910,0,-75550935191,0,1949004531],[0,7599998701312,0,-731619446821,0,21122937551,0,-288559678,0,2070111],[9999981488726,0,-2887897076349,0,138917190246,0,-2647535515,0,23864404,0],[0,5999999900487,0,-359999446916,0,6479507283,0,-55388818,0,257940],[9999998192845,0,-1799989955240,0,53991047921,0,-645198765,0,3805401,0],[0,6999999467726,0,-571663707886,0,14003195356,0,-162575198,0,1005559],[9999991743432,0,-2449954098813,0,100000719150,0,-1621173530,0,12638216,0],[0,4999999986392,0,-208333257713,0,2604099345,0,-15479977,0,51134],[9999999702594,0,-1249998347173,0,26040194827,0,-216554150,0,909911,0]]]

def polys(p=P,f=F,h=H):
    def mean(z):return {k:x for (k,i,j),x in moments(z,0,M).items()}
    def sq(z,i):return square(moments(z,i,M),i,M)
    def first(z):return mix((1/VAR,sq(z,1)),(-N*N/(M*VAR),sq(z,0)))
    a=sq(p,0)
    e1=first(p)
    k=Q(comb(M-4,N-2),comb(M,N))
    e2=mix((1/k,sq(p,2)),(-Q(comb(N,2)**2,comb(M,2))/k,a),(-(N-1)**2*VAR/(M-2)/k,e1))
    v=1/(C*(M-2)/M-1)
    w=1/(C*(2*M-6)/M-1)
    sine=mix((1/VAR,sq([0]+p,0)),(w-1/A,a),(w,e1),(w-v,e2),(-w,mean(mul(p,p))))
    tilt=mix((1,sq(h,0)),(1/VAR,sq([0]+f,0)),(-44,first(h)),(-1,mean(mul(h,h))),(-1,mean(mul(f,f))))
    return sine,mean(h),mean([0]+f),tilt

def approx(f,t,eps,d,sin):
    z=[(-1)**(k//2)*t**k/factorial(k) if k%2==sin else Q(0) for k in range(29)]
    for i,x in enumerate(f):z[i]-=x
    error=(d*t)**29/factorial(29)
    b=d/64
    worst=0
    for j in range(64):
        y=j*b
        w=[sum(z[k]*comb(k,i)*y**(k-i) for k in range(i,29))*b**i/comb(28,i) for i in range(29)]
        for l in range(29):
            worst=max(worst,abs(sum(comb(l,i)*w[i] for i in range(l+1)))+error)
    assert worst<eps
    return int(worst*10**10)+1

def certify(p):
    g=p.copy()
    g[()]=g.get((),Q(0))+1
    n,b=certificate(g)
    assert n==135751
    return b-10**9

from covarbound32 import coeff
def overlap(m,sigma):
    k0,offset=2963,262
    k,e=Q(k0,10000),Q(offset,10000)
    T=3*sigma/(2-sigma)
    assert 0<e<k<1<T
    prices=[]
    for i in range(1,10):
        p,q,h=[Q(comb(j,i),comb(m-j,i)) for j in [7,9,m-16]]
        det=k*k-e*e-p*q
        assert det>0
        prices.append(h*((k+e)*p+(k-e)*q+(-2 if i==1 else 2)*p*q)/det)
    a,b,c,d=[Q(comb(16,i),comb(m,i)) for i in range(1,5)]
    slope=a-7*b+12*c-6*d
    assert slope<0 and 3*(b-2*c+d)+slope/m<(a-b)**2*Q(43,25)**2
    B,D,*tail=prices
    H=Q(1077*(m-2),1000*m)-1
    J=Q(1077*(2*m-6),1000*m)-1
    nu=min((B-D)/(1+H),(B-max(tail))/(1+J))
    assert nu>0 and B-nu>=max(D+nu*H,max(tail)+J*nu)
    def M(y):return (B-nu)*(1-y*y)+nu*((y+EPS)**2/L+y*y/25)
    def f(y):
        x=(T-y)/2
        L=k-y+(1-k+e*e/(1+k))*x*x
        return L*M(y)-2*x*x*(1-y)**2
    top=max(max(coeff(f,k+(1-k)*i/8,k+(1-k)*(i+1)/8,4)) for i in range(8))
    assert top<0
    return top


def audit():
    print('Schur',float(overlap(35,Q(14217637,20000000))))
    assert (K+EPS)**2<V*L and Q(304,35)<Q(2948,1000)**2
    print('error',approx(P,Q(1715,1000),EPS,Q(2948,1000),1))
    for t,f,h,g,j,r in [(76,F,H,92700,35678,970),(60,F2,H2,95430,28960,391),(70,F3,H3,93800,33231,709),(50,F4,H4,96820,24470,192)]:
        print('phase',t,approx(f,Q(t,100),Q(1,100000),Q(3),1),approx(h,Q(t,100),Q(1,100000),Q(3),0))
        a,b,c,d=map(certify,polys(P,f,h))
        assert a>10**9*L and b>g*10**4 and d>-r*10**4 and c>0 and c*c>VAR*(j*10**4)**2
        print('lower',a,b,c,d)

def cell(l,h):
    M=min(Q(27050,100)+68*l*l,Q(27285,100),Q(27596,100)-90*h*h,max(Q(27132,100),Q(27707,100)-120*h*h))
    g=h*h+(285-M)/35
    r=1-(1+A)*h*h-V-C*g
    if r>V or r>Q(86,25)*(K-l):return True
    if r<=0:return False
    w=(1-l*l-r+44*Q(35,33)*g)/45
    assert w>0
    for a,b,d in [(92700,35678,970),(95430,28960,391),(93800,33231,709),(96820,24470,192)]:
        if a*l+b*(up(r)-Q(1,10**10))>100000*K+2+100000*up(w*Q(d,100000)):return True
    return False
def visit(l,h):
    if cell(l,h):return 1
    assert h-l>Q(1,10**8), (l,h)
    mid=(l+h)/2
    return visit(l,mid)+visit(mid,h)
def phases():
    audit()
    print('amplitude cells',visit(Q(0),K))
