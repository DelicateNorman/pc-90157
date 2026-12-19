"""All-frame and maximizing-frame inequalities for 44 pairs."""
from fractions import Fraction as Q
from math import comb
from shortpower32 import square,moments,mix,mul
from harmonicphase70 import approx,certify
from shortsign32 import coeff
P=[Q(x,10**13) for x in [0,15694896546371,0,-6424672004084,0,774778028142,0,-40886043485,0,889894457]]
A=Q(11,100)
C=Q(29,25)
K=Q(2223,10000)
D=Q(3191,1000)
L=Q(3024,10000)
EPS=Q(138,100000)
radius=Q(77,100)
VAR=Q(16*28,44*43)
M,N=44,16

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
    assert VAR*43<D*D and 4*VAR*radius**2>=L*(2-Q(32,44))**2
    error=approx(P,Q(157,100),EPS,D,1)
    s=poly()
    low=certify({t:x*radius**(sum(t)-2*len(t)) for t,x in s.items()})
    print('marked',len(s),low,error)
    assert low>10**9*L
    a,b,c,d=[Q(comb(16,i),comb(44,i)) for i in range(1,5)]
    slope=a-7*b+12*c-6*d
    assert slope<0 and 3*(b-2*c+d)+slope/44<(a-b)**2*Q(43,25)**2
    B=[]
    for i in range(1,9):
        p=Q(comb(8,i),comb(36,i))
        h=Q(comb(28,i),comb(16,i))
        assert p<K and 1-Q(16,36)>=(p if i==1 else p*(1+2*h))
        B.append(2*p*h/(K+(p if i==1 else -p)))
    H=C*42/44-1
    J=C*82/44-1
    X=Q(7,11)
    theta=min((B[0]-B[1])/(1+H),(B[0]-max(B[2:]))/(1+J))
    assert theta>0 and J>H>0
    def V(y):return (y+EPS)**2/L
    def f(y):
        R=(B[0]-theta)*(1-y*y)+theta*(V(y)+A*y*y)
        return (K-y+(1-K)*X*X)*R-2*X*X*(1-y)**2
    top=max(max(coeff(f,K+(1-K)*j/8,K+(1-K)*(j+1)/8,3)) for j in range(8))
    assert top<0
    turn=K-25*V(K)/86
    assert 0<turn<K
    for y in (0,turn,K):
        U=420+44*(y*y-(1-(1+A)*y*y-V(K)-min(V(K),Q(86,25)*(K-y)))/C)
        assert U<Q(39724,100) and U+240*y*y<Q(40453,100) and U-87*y*y<Q(39463,100)
    assert 44*(1+(1+A)/C)<87
    print('Schur upper',float(top))

if __name__=='__main__':phases()
