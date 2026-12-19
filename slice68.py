"""Paired orbit bounds on the adjacent slices; marked moments."""
from fractions import Fraction as Q
from math import comb
from shortpower32 import square,moments,mix,mul
from harmonicphase70 import F,H,F2,H2,F3,H3,F4,H4,approx,certify
from outerbound32 import up
N=16
A=Q(1,50)
radius=Q(31,50)
raw={33:[0,17095371816076,0,-8305533824219,0,1190632293448,0,-75018213642,0,1965035795],
   34:[0,17094759921654,0,-8302657050552,0,1188591416268,0,-74566250637,0,1934331726]}
P={m:[Q(q,10**13) for q in a] for m,a in raw.items()}
F5=[Q(q,10**13) for q in [0,8499995644300,0,-1023517447606,0,36953817865,0,-629271017,0,5500779]]
H5=[Q(q,10**13) for q in [9999944703896,0,-3612192486227,0,217227795735,0,-5151679769,0,56306660,0]]
tests=[(50,F4,H4),(60,F2,H2),(70,F3,H3),(76,F,H),(85,F5,H5)]
table={33:[(96795,24570,199),(95394,29069,404),(93746,33349,732),(92640,35801,1002),(90819,39299,1530)],
     34:[(96806,24530,195),(95411,29023,397),(93769,33300,720),(92667,35749,985),(90853,39245,1504)]}

def settings(m):
    assert m in (33,34)
    k,c,l,e,v,z=(3200,1067,3203,113,3221,2872) if m==33 else (3077,1070,3215,129,2970,2911)
    return Q(k,10000),Q(c,1000),Q(l,10000),Q(e,100000),Q(v,10000),Q(z,1000)

def polys(M,f,h):
    C=settings(M)[1]
    p=P[M]
    VAR=Q(16*(M-16),M*(M-1))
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
    tilt=mix((1,sq(h,0)),(1/VAR,sq([0]+f,0)),(-64,first(h)),(-1,mean(mul(h,h))),(-1,mean(mul(f,f))))
    return sine,mean(h),mean([0]+f),tilt

from covarbound32 import coeff
def overlap(m,sigma):
    k0,offset=(3200,273) if m==33 else (3077,268)
    _,C,L,EPS,_,_=settings(m)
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
    H=C*(m-2)/m-1
    J=C*(2*m-6)/m-1
    nu=min((B-D)/(1+H),(B-max(tail))/(1+J))
    assert nu>0 and B-nu>=max(D+nu*H,max(tail)+J*nu)
    def M(y):return (B-nu)*(1-y*y)+nu*((y+EPS)**2/L+y*y/50)
    def f(y):
        x=(T-y)/2
        L=k-y+(1-k+e*e/(1+k))*x*x
        return L*M(y)-2*x*x*(1-y)**2
    top=max(max(coeff(f,k+(1-k)*i/8,k+(1-k)*(i+1)/8,4)) for i in range(8))
    assert top<0
    return top


def phases(m):
    k,C,L,e,V,D=settings(m)
    var=Q(16*(m-16),m*(m-1))
    assert (k+e)**2<L*V and D**2>var*(m-1) and C*(m-2)>m
    assert 4*var*radius**2>=L*(2-Q(32,m))**2
    print('sine error',m,approx(P[m],Q(171,100),e,D,1))
    for (t,f,h),(g,j,r) in zip(tests,table[m],strict=True):
        x=approx(f,Q(t,100),Q(1,100000),Q(3),1)
        y=approx(h,Q(t,100),Q(1,100000),Q(3),0)
        s,u,w,z=polys(m,f,h)
        if t==50:
            a=certify({p:q*radius**(sum(p)-2*len(p)) for p,q in s.items()})
            assert a>L*10**9
        b,c,d=map(certify,(u,w,z))
        print('marked',m,t,x,y,a,b,c,d)
        assert b>g*10**4 and d>-r*10**4 and c>0 and c*c>var*(j*10**4)**2
    def visit(l,h):
        top,hi,lo,j,b=(24621,24876,24401,75,65) if m==33 else (25941,26234,25711,85,67)
        M=min(Q(top,100),Q(hi,100)-j*h*h,Q(lo,100)+b*l*l)
        g=h*h+(15*(m-16)-M)/m
        r=1-(1+A)*h*h-V-C*g
        if r>V or r>Q(86,25)*(k-l):return 1
        if r>0:
            w=(1-l*l-r+64*Q(m,m-2)*g)/65
            assert w>=0
            for a,b,d in table[m]:
                if a*l+b*(up(r)-Q(1,10**10))>100000*k+2+100000*up(w*Q(d,100000)):return 1
        assert h-l>Q(1,10**9),(float(l),float(h),float(M))
        t=(l+h)/2
        return visit(l,t)+visit(t,h)
    print('phase cells',m,visit(Q(0),k))

if __name__=='__main__':
    for m in [33,34]:phases(m)
