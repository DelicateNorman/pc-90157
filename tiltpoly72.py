"""Rational phase comparisons on the 16-subsets of 36 positions."""
from fractions import Fraction as Q
from math import comb,factorial
from shortpower32 import square,moments,mix,mul,certificate
from outerbound32 import up
M,N=36,16
VAR=Q(16,63)
K=Q(2858,10000)
A,C=Q(1,25),Q(217,200)
L=Q(3214,10000)
EPS=Q(151,100000)
DELTA=Q(462,1000)
P,F,H=[[Q(a,10**13) for a in g] for g in [[0,16894055756798,0,-8011315552800,0,1118391755823,0,-68188435561,0,1708842010],[0,7599998701312,0,-731619446821,0,21122937551,0,-288559678,0,2070111],[9999981488726,0,-2887897076349,0,138917190246,0,-2647535515,0,23864404,0]]]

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
    tilt=mix((1,sq(h,0)),(1/VAR,sq([0]+f,0)),(-29,first(h)),(-1,mean(mul(h,h))),(-1,mean(mul(f,f))))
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

def audit():
    assert Q(320,36)<Q(299,100)**2
    print('errors',approx(P,Q(169,100),EPS,Q(299,100),1),
        approx(F,Q(19,25),Q(1,100000),Q(3),1),approx(H,Q(19,25),Q(1,100000),Q(3),0))
    vals=polys()
    print('terms',*map(len,vals))
    limits=list(map(certify,vals))
    assert all(y>x for x,y in zip((321400000,927400000,179360000,-9600000),limits))
    print('lower',*limits)
    print('branches',*tilt(),'outer',outside())

def tilt():
    assert Q(17936,100000)**2>VAR*Q(35585,100000)**2
    V=(K+EPS)**2/L
    count=[0,0,0]
    for i in range(2858):
        a,b=Q(i,10000),Q(i+1,10000)
        g=DELTA-K*K+b*b
        r=1-(1+A)*b*b-V-C*g
        if r>V:count[0]+=1
        elif r>Q(86,25)*(K-a):count[1]+=1
        else:
            assert r>0
            w=(1-a*a-r+29*g*Q(36,34))/30
            y=up(r)-Q(1,10**10)
            val=Q(9274,10000)*a+Q(35585,100000)*y-K-Q(2,100000)
            assert val>0 and val*val>Q(96,10000)*w,(i,float(val),float(w))
            count[2]+=1
    return count

def outside():
    assert 16*Q(9,25)+6+Q(380,21)*Q(4,25)<16
    top=Q(0)
    for i in range(90):
        a=Q(i,150)
        for j in range(150-i):
            z=Q(j,150)
            u=min((1-a)**2*(1+a*a),(1-z)**2)
            v=min(1-u,(1-a)**2,1-z)
            top=max(top,16*Q(i+1,150)**2+15*u+Q(38,3)*v+Q(38,7)*Q(j+1,150)**2)
    assert top<16
    return top

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    audit()
