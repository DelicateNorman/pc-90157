"""First component, paired tests and tangent comparison on 41 pairs."""
from fractions import Fraction as R
from math import comb as C, isqrt
P=[0,16399711615097,0,-7349441735522,0,986066432847,0,-62162799863,0,2129350400,0,-34574851]
m=41
p=[R(C(8,j),C(33,j)) for j in range(9)]
A=R(13,100);cost=R(114,100)
H=cost*39/41-1;J=cost*76/41-1
L=R(3202,10000);eps=R(9,100000)
K=R(216,1000)
def ceil(x):return R(isqrt(int(x*10**24))+1,10**12)
def sine():
 from harmonicphase70 import approx,certify
 import shortpower32 as sp
 F=[R(x,10**13) for x in P]
 sp.C=cost;sp.A=A
 assert R(16*25,41)<R(3124,1000)**2
 assert 4*R(16*25,41*40)*R(7,10)**2>L*R(50,41)**2
 w=sp.expand(F,41)
 print(approx(F,R(164,100),eps,R(3124,1000),1),len(w))
 z=certify({k:v*R(7,10)**(sum(k)-2*len(k)) for k,v in w.items()})
 print(z)
 assert z>L*10**9
def pos(M):
 while M:
    a=M[0][0]
    if a<=0:return False
    M=[[x-y*b[0]/a for x,y in zip(b[1:],M[0][1:])] for b in M[1:]]
 return True
def scan(l,h):
 k=R(1657,1000)
 y=p[1]
 cs=[ceil(p[i]*C(25,i)/C(16,i)) for i in (1,2,3)]
 c,a,b=cs
 E=[[0,0,0,0],[c,0,0,0],[0,a,0,0],[0,0,a,0],[0,0,0,b]]
 F=[[c,0,0,0],[0,0,R(564,1000),0],[0,0,R(542,1000),R(431,1000)],[R(209,1000),R(542,1000),0,R(431,1000)],[0,R(148,1000),R(148,1000),R(555,1000)]]
 lam=ceil((y-l)*(1-l))/(1-k*l)
 assert 2*k*(1-l)*(y-l)<(1-k*h)*(1+y-2*h)
 D=[(1+l)/(l+x) for x in [1,y,-p[2],p[2],-p[3]]]
 v=(((h+eps)**2/L+A*h*h)/(1-h*h))
 price=[1-v,-H-v,-v,-J-v]
 def mat(t,u):
    X=[[i*(1-t)+lam*j*t for i,j in zip(ee,ff)] for ee,ff in zip(E,F)]
    Y=[[i*(1-u)+lam*j*u for i,j in zip(ee,ff)] for ee,ff in zip(E,F)]
    f=(1-t)*(1-u)+t*u
    return f,[[sum(d*(r[i]*s[j]+s[i]*r[j])/2 for d,r,s in zip(D,X,Y)) for j in range(4)] for i in range(4)]
 def piece(t,u):
    mats=[mat(t,t),mat(t,u),mat(u,u)]
    for pp in (0,8,12,16,20,24,4,28,32):
        diag=[1+x*R(pp,1000) for x in price]
        if all(pos([[int(i==j)*d*f-r[j] for j in range(4)] for i,(d,r) in enumerate(zip(diag,T))]) for f,T in mats):return 1
    assert u-t>R(1,4096),(float(l),float(t))
    s=(t+u)/2
    return piece(t,s)+piece(s,u)
 return piece(R(0),R(1))

from shortsign32 import coeff
Q=R
from math import comb as B
cs=[r*Q(B(25,i),B(16,i)) for i,r in enumerate(p)]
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
 f=Q(B(16,8)*B(33,8),B(41,8))
 V=[[0]*9 for _ in range(10)]
 for j in range(1,9):
    M=41-2*j;t=Q(B(15-j,7)**2,B(39,7)*B(M,8-j))/f
    V[j+1][j]=up(t*B(M-2,15-j)*(j+1)*(41-j)/41)
    V[j][j]=up(t*B(M,16-j)*(16-j)**2/M**2*4*j*(41-j)/41)
    V[j-1][j]=up(t*B(M+2,17-j)*Q((17-j)*(16-j),(M+2)*(M+1))**2*j*(42-j)/41)
 for i,k,x in ((2,1,564),(1,2,209),(2,2,542),(3,2,431),(2,3,148)):
    assert 1000*V[i][k]<x
 F=dot([v[3:] for v in V[3:]],[1]*7)
 pd([[Q(555,1000)**2*(i==j)-x for j,x in enumerate(r)] for i,r in enumerate(F)])
 assert max(cs[3:])==cs[3] and 41*40*1000<1657*30*33
def compare():
 X=Q(25,41)
 assert X==(1-p[1])/(1+p[1]) and 1-2*p[1]>=max(p[1],*(p[i]+2*cs[i] for i in range(2,9)))
 for case,D,lo,hi,xs in [(0,p[1],p[1],Q(1),[X]),(1,Q(51,100),-K,K,[Q(46,100),X])]:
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
def fourth():
 a,b,c,d=[Q(B(16,i),B(41,i)) for i in range(1,5)]
 slope=a-7*b+12*c-6*d
 assert slope<0 and 3*(b-2*c+d)+slope/41<Q(2945,1000)*(a-b)**2

def phases():
    sine()
    assert sum(scan(K+i*Q(1,500),min(p[1],K+(i+1)*Q(1,500))) for i in range(14))==43
    tests();compare();fourth()
if __name__=='__main__':phases()
