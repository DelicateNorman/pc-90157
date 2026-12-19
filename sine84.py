"""Rational checks for the 42-pair primitive tangent bound."""
from fractions import Fraction as Q
from math import comb as B,isqrt
from shortsign32 import coeff
P=[0,16199727604052,0,-7083899717128,0,927458180028,0,-57068508655,0,1909555095,0,-30335355]
A=Q(13,100);C=Q(114,100)
H=C*40/42-1;J=C*78/42-1
K=Q(216,1000);L=Q(31086,100000);eps=Q(76,10**6)
p=[Q(B(8,i),B(34,i)) for i in range(9)]
cs=[x*Q(B(26,i),B(16,i)) for i,x in enumerate(p)]
def up(x):
 t=10**8
 return Q(1+isqrt(int(x*t*t)),t)
def pd(M):
 while M:
    a=M[0][0]
    assert a>0,a
    M=[[x-r[0]*y/a for x,y in zip(r[1:],M[0][1:])] for r in M[1:]]
def dot(T,d):
 return [[sum(r[i]*r[j]*x for r,x in zip(T,d)) for j in range(len(T[0]))] for i in range(len(T[0]))]
def tests():
 f=Q(B(16,8)*B(34,8),B(42,8))
 V=[[0]*9 for _ in range(10)]
 for j in range(1,9):
    M=42-2*j;t=Q(B(15-j,7)**2,B(40,7)*B(M,8-j))/f
    V[j+1][j]=up(t*B(M-2,15-j)*(j+1)*(42-j)/42)
    V[j][j]=up(t*B(M,16-j)*(16-j)**2/M**2*4*j*(42-j)/42)
    V[j-1][j]=up(t*B(M+2,17-j)*Q((17-j)*(16-j),(M+2)*(M+1))**2*j*(43-j)/42)
 for i,k,x in ((2,1,569),(1,2,203),(2,2,538),(3,2,437),(2,3,145)):
    assert 1000*V[i][k]<x
 F=dot([v[3:] for v in V[3:]],[1]*7)
 pd([[Q(56,100)**2*(i==j)-x for j,x in enumerate(r)] for i,r in enumerate(F)])
 assert max(cs[3:])==cs[3] and 42*41*1000<1689*30*34
def band(l,h):
 d=[1/(l+i) for i in (1,p[1],-p[2],p[2],-p[3])]
 c,e,f=map(up,cs[1:4])
 a,b,r,g=[j*t*t/(1-h) for j,t in zip(d[1:],(c,e,e,f))]
 rho=(a-b)/(1+H)
 assert rho>0
 M=(1-l*l)*(b+rho*H)+rho*((h+eps)**2/L+A*h*h)
 D=[b-r+rho*H,b-g-rho*(J-H)]
 assert M<1 and min(D)>0,(float(l),float(M))
 T=[[c,0,0,0],[0,0,569,0],[0,0,538,437],[203,538,0,437],[0,145,145,560]]
 T[1:]=[[Q(x,1000) for x in v] for v in T[1:]]
 S=[[x*t*w for x in v] for v,t,w in zip(T[1:],(c,e,e,f),d[1:])]
 R=[[S[i][j]+(S[j][i] if j<2 else 0) for j in range(4)] for i in (2,3)]
 B0=dot(T,d)
 B1=dot(R,[1/(x*(1-h)) for x in D])
 t=(p[1]-l)*(1-l*l)/(1-Q(1689,1000)*h)**2
 pd([[int(i==j)-t*(x+B1[i][j]) for j,x in enumerate(r)] for i,r in enumerate(B0)])
 return M
def compare():
 X=Q(26,42)
 assert X==(1-p[1])/(1+p[1]) and 1-2*p[1]>=max(p[1],*(p[i]+2*cs[i] for i in range(2,9)))
 for case,D,lo,hi,xs in [(0,p[1],p[1],Q(1),[X]),(1,Q(1,2),-K,K,[Q(466,1000),X])]:
    B=[cs[i]/(D+(p[i] if i==1 else -p[i])) for i in range(1,9)]
    R=min((B[0]-B[1])/(1+H),(B[0]-max(B[2:]))/(1+J))
    assert 0<R<B[0]
    if case:assert K*B[0]<2*xs[0]**2 and (K+eps)**2/L+A*K*K<1-K*K
    def f(y):
        k=K if case else y
        val=(B[0]-R)*(1-y*y)+R*((k+eps)**2/L+A*y*y)
        return (D+(1-D)*x*x-y)*val-x*x*(1-y)**2
    for x in xs:
        top=max(max(coeff(f,lo+(hi-lo)*i/64,lo+(hi-lo)*(i+1)/64,3)) for i in range(64))
        print('comparison',case,float(x),float(top))
        assert top<0
def refine(n=512):
 tests()
 compare()
 d=(p[1]-K)/n
 worst=max(band(K+d*i,K+d*(i+1)) for i in range(n))
 print('cells',n,float(worst))
def gain(n=4096):
 a,b,c,d=[Q(B(16,i),B(42,i)) for i in range(1,5)]
 slope=a-7*b+12*c-6*d
 t=Q(24,100);g=Q(2942,1000)
 assert slope<0 and 3*(b-2*c+d)+slope/42<g*(a-b)**2
 v=(K+eps)**2/L
 C0=1-t*t/2;S=t-g*t**3/6
 R=t**4*(g/4-(Q(1,2)-g*t*t/24)**2)
 for i in range(n):
    l,h=K*i/n,K*(i+1)/n
    z=1-(1+A)*h*h-v-C*(h*h+Q(2342,4200))
    if z>v:continue
    assert z>0
    T=(K-l*C0)**2
    P=S*S*z
    U=R*(1-l*l-z)
    assert P-T-U>0 and (P-T-U)**2>4*T*U
 print('gain',n,'366.58')
def phase():
 from shortpower32 import expand
 import shortpower32 as sp
 from harmonicphase70 import approx,certify
 assert 16*26*10000<42*315**2 and 4*Q(16*26,42*41)*Q(71,100)**2>L*Q(52,42)**2
 V=[Q(x,10**13) for x in P]
 err=approx(V,Q(162,100),eps,Q(315,100),1)
 aa,cc=sp.A,sp.C
 try:
    sp.A,sp.C=A,C
    S=expand(V,42)
 finally:sp.A,sp.C=aa,cc
 T=certify({k:v*Q(71,100)**(sum(k)-2*len(k)) for k,v in S.items()})
 assert T>10**9*L
 print('sine',len(S),T,err)
def phases():
    phase();gain()
    refine()
if __name__=='__main__':phases()
