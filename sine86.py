"""All-frame and maximizing-frame inequalities for 43 pairs."""
from fractions import Fraction as Q
from math import comb
from shortpower32 import square,moments,mix,mul
from harmonicphase70 import approx,certify
from shortsign32 import coeff
P=[Q(x,10**13) for x in [0,15794875986267,0,-6548266738761,0,799796374416,0,-42749268408,0,942513436]]
A=Q(11,100)
C=Q(23,20)
K=Q(2286,10000)
D=Q(3170,1000)
L=Q(3060,10000)
EPS=Q(138,100000)
radius=Q(73,100)
VAR=Q(16*27,43*42)
M,N=43,16

def poly(p=P):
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
    return sine

def phases():
    assert VAR*42<D*D and 4*VAR*radius**2>=L*(2-Q(32,43))**2
    error=approx(P,Q(158,100),EPS,D,1)
    s=poly()
    low=certify({t:x*radius**(sum(t)-2*len(t)) for t,x in s.items()})
    print('marked',len(s),low,error)
    assert low>306980000 and error<13680000
    compare();refine();gain()

from fractions import Fraction as F
def compare():
    from shortsign32 import coeff
    short=F(27,43)
    H=C*41/43-1;J=C*80/43-1
    assert 1>short>F(1,2)
    for case,D,bound in [(0,K,0),(1,K,F(12,25)),(2,F(451,2000),F(119,250))]:
        ylimit=D
        if case:D=F(1,2)
        B=[]
        for l in range(1,9):
            p=F(comb(8,l),comb(35,l))
            h=F(comb(27,l),comb(16,l))
            assert 1-F(16,35)>=p*(1 if l==1 else 1+2*h)
            assert D>p
            B.append(p*h/(D+(p if l==1 else -p)))
        R=min((B[0]-B[1])/(1+H),(B[0]-max(B[2:]))/(1+J))
        assert 0<R<B[0]
        def M(y):
            k=ylimit if case else y
            return (B[0]-R)*(1-y*y)+R*((k+EPS)**2/L+A*y*y)
        def f(y):return (x*x+D*(1-x*x)-y)*M(y)-x*x*(1-y)**2
        a,b=(-ylimit,ylimit) if case else (K,F(1))
        def Vcap(y):return (y+EPS)**2/L+A*y*y
        if case:assert ylimit*B[0]<2*bound**2 and Vcap(ylimit)<1-ylimit**2
        for x in ([bound,short] if case else [short]):
            test=max(max(coeff(f,a+(b-a)*i/16,a+(b-a)*(i+1)/16,3)) for i in range(16))
            print(case,x,float(test))
            assert test<0


def refine():
 from shortsign32 import coeff
 d=F(218,1000)
 k=F(2255,10000);kap=F(43,25)
 assert kap==F(8*8*43*42,16*15*8*35)
 B=[]
 for l in range(1,9):
    p=F(comb(8,l),comb(35,l))
    h=F(comb(27,l),comb(16,l))
    B.append(p*h/(d+(p if l==1 else -p)))
 th=min((B[0]-B[1])/(C*41/43),(B[0]-max(B[2:]))/(C*80/43))
 assert th>0 and d>F(4,85)
 def M(y):return (B[0]-th)*(1-y*y)+th*((y+EPS)**2/L+A*y*y)
 for x in (0,F(12,25)**2):
    def f(y):return ((1+y)*(d+(1-d)*x-y)+(F(8,35)-d)*(1+kap*y)*((1+y)/2-x))*M(y)-x*(1-y)**2*(1+y)
    top=max(coeff(f,k,K,4))
    assert top<0
    print('sharpen',x,float(top))

from fractions import Fraction as R

def gain():
    K=R(451,2000)
    V=(K+R(1368,10**6))**2/R(30698,10**5)
    a,b,c,d=[R(comb(16,i),comb(43,i)) for i in range(1,5)]
    slope=a-7*b+12*c-6*d
    g=R(2941,1000)
    assert slope<0 and 3*(b-2*c+d)+slope/43<g*(a-b)**2
    t=R(13,50)
    C=1-t*t/2
    S=t-g*t**3/6
    W=t**4*(g/4-(R(1,2)-t*t*g/24)**2)
    def check(l,h):
     r=1-R(111,100)*h*h-V-R(23,20)*(h*h+R(2238,4300))
     if r>V:return True
     assert r>0
     A=K-l*C
     p=S*S*r;q=W*(1-l*l-r)
     return p>A*A+q and (p-A*A-q)**2>4*A*A*q

    assert all(check(K*i/2255,K*(i+1)/2255) for i in range(2255))
    print('gain cells',2255)

if __name__=='__main__':phases()
