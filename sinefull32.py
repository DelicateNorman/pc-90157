from fractions import Fraction as Q
from math import comb as C,isqrt
import itertools as it
def setup(m0,ik):
 global m,p,c,k,a
 m=m0
 k=Q(ik,10000)
 p=[Q(C(8,j),C(m-8,j)) for j in range(9)]
 c=[q*C(m-16,j)/C(16,j) for j,q in enumerate(p)]
 a=Q(m*(m-1),30*(m-8))
def up(x):
 b=10**10
 return Q(isqrt(int(x*b*b))+1,b)
def pd(G):
 while G:
    u=G[0][0]
    assert u>0
    G=[[x-y*r[0]/u for x,y in zip(r[1:],G[0][1:])]for r in G[1:]]
def transitions():
 f=Q(C(16,8)*C(m-8,8),C(m,8))
 V=[[0]*9 for _ in range(10)]
 for j in range(1,9):
    M=m-2*j;q=Q(C(15-j,7)**2,C(m-2,7)*C(M,8-j))/f
    V[j+1][j]=up(q*C(M-2,15-j)*(j+1)*(m-j)/m)
    V[j][j]=up(q*C(M,16-j)*(16-j)**2/M**2*4*j*(m-j)/m)
    V[j-1][j]=up(q*C(M+2,17-j)*Q((17-j)*(16-j),(M+2)*(M+1))**2*j*(m+1-j)/m)
 tail={32:505,31:495,30:483,29:470,28:454}[m]
 pd([[Q(tail,1000)**2*(i==j)-sum(r[i]*r[j] for r in V[3:])for j in range(3,9)]for i in range(3,9)])
 return V,Q(tail,1000)
def gram():
 y=k
 assert k<p[1] and min(1+p[1]-2*a*p[1]+(a*(1+p[1])-2)*t for t in (0,p[1]))>0
 D=[(1+y)/(y+i) for i in (1,p[1],-p[2],p[2],-p[3])]
 h=up((1-y)*(p[1]-y)/(1-a*y)**2)
 U=[up(r) for r in c]
 M,g=transitions()
 F=[[U[1],0,0,0],[0,0,M[2][1],0],[0,0,M[2][2],M[3][2]],[M[1][2],M[2][2],0,M[3][2]],[0,M[2][3],M[2][3],g]]
 W=[1,2,2,3]
 A=[1-D[i+1]*c[j]for i,j in enumerate(W)]
 assert A[1]>0 and min(A[0],*A[2:])>0
 B=[[int(i==j)-h*h*sum(u*v[i]*v[j]for u,v in zip(D,F))for j in range(4)]for i in range(4)]
 L=[[h*D[i+1]*U[w]*F[i+1][j]for j in range(4)]for i,w in enumerate(W)]
 T=[[L[i][j]+L[j][i] for j in range(4)]for i in range(4)]
 T[1][2]=T[2][1]=L[1][2]-L[2][1]
 assert T[1][2]>0
 return A,T,B
def mul(x,y):
 z=[0]*(len(x)+len(y)-1)
 for i,u in enumerate(x):
    for j,v in enumerate(y):z[i+j]+=u*v
 return z
def check():
 A,T,B=gram()
 for n in range(1,5):
    p=[0]*(2*n+1)
    for r in it.permutations(range(n)):
        t=[(-1)**sum(a>b for i,a in enumerate(r)for b in r[i+1:])]
        for i,j in enumerate(r):t=mul(t,[A[i] if i==j else 0,-T[i][j],B[i][j]])
        p=[u+v for u,v in zip(p,t)]
    assert len(p)==2*n+1
    def visit(p,d=0):
        if all(x>=0 for x in p) and p[-1]>0:return 1
        assert d<15,d
        q=[v/C(2*n,i) for i,v in enumerate(p)]
        a=[];b=[]
        while q:
            a.append(q[0]);b.append(q[-1])
            q=[(x+y)/2 for x,y in zip(q,q[1:])]
        return sum(visit([u*C(2*n,i) for i,u in enumerate(v)],d+1)for v in [a,b[::-1]])
    assert visit(p)<=16


from full32params import data,gain,initial
from harmonicphase70 import approx,certify
import shortpower32 as sp
from shortsign32 import coeff
def scalar():
    K,X,cost,t,d,eps,L,D=[Q(v,s)for v,s in zip(data[m],(10000,)*5+(10**6,10**5,10000))]
    assert K==k and max(p[3:])==p[3] and max(c[3:])==c[3]
    X0=Q(1)
    assert 0<X<X0
    P=[Q(v,10**13)for v in initial[m]]
    assert Q(16*(m-16),m)<d*d
    err=approx(P,t,eps,d,1)
    sp.C=cost;sp.A=Q(13,100)
    Z=sp.expand(P,m)
    score=certify({q:v*Q(7,10)**(sum(q)-2*len(q))for q,v in Z.items()})
    V=Q(16*(m-16),m*(m-1))
    assert score>10**9*L and 4*V*Q(49,100)>L*(Q(32,m))**2
    H=cost*(m-2)/m-1;J=cost*(2*m-6)/m-1
    assert H>0 and J>H and D>p[1]
    B=[c[i]/(D+(p[i] if i==1 else -p[i])) for i in range(1,9)]
    th=min((B[0]-B[1])/(1+H),(B[0]-max(B[2:]))/(1+J))
    v=(K+eps)**2/L
    assert 0<th<B[0] and K*B[0]<2*X*X and v+Q(113,100)*K*K<1
    for x in [X,X0]:
        def func(y):
            return (D+(1-D)*x*x-y)*((B[0]-th)*(1-y*y)+th*(v+sp.A*y*y))-x*x*(1-y)**2
        top=max(max(coeff(func,-K+i*K/32,-K+(i+1)*K/32,3))for i in range(64))
        assert top<0,(m,x,float(top))
    base=15*(m-16)
    U=Q(gain[m],100)
    assert base+m*(K*K-(1-Q(113,100)*K*K-2*v)/cost)<U
    print('initial',m,len(Z),score,err)

def phases():
    for m0 in range(32,27,-1):
        setup(m0,data[m0][0])
        check()
        scalar()
if __name__=='__main__':phases()
