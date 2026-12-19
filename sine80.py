from fractions import Fraction as Q
from math import comb as C,isqrt
import itertools as it
m=40
p=[Q(C(8,j),C(m-8,j)) for j in range(9)]
c=[q*C(m-16,j)/C(16,j) for j,q in enumerate(p)]
k=(c[2]+p[2])/(1-c[2])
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
 for i,j,u in [(2,1,558),(1,2,215),(2,2,545),(3,2,425),(2,3,152)]:assert 1000*V[i][j]<u
 pd([[Q(552,1000)**2*(i==j)-sum(r[i]*r[j] for r in V[3:])for j in range(3,9)]for i in range(3,9)])
def gram():
 y=k
 assert k<p[1] and 2*a*p[1]<1
 D=[(1+y)/(y+i) for i in (1,p[1],-p[2],p[2],-p[3])]
 h=up((1-y)*(p[1]-y)/(1-a*y)**2)
 U=[up(r) for r in c]
 F=[[U[1],0,0,0]]+[[Q(z,1000)for z in r]for r in [[0,0,558,0],[0,0,545,425],[215,545,0,425],[0,152,152,552]]]
 W=[1,2,2,3]
 A=[1-D[i+1]*c[j]for i,j in enumerate(W)]
 assert A[1]==0 and min(A[0],*A[2:])>0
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
    print('minor',n,'cells',visit(p))

def short():
 from shortsign32 import coeff
 K=Q(2141,10000);D=Q(53,100)
 assert k<K and (1-p[1])/(1+p[1])==Q(3,5)
 assert 1-2*p[1]>=max([p[1]]+[p[j]+2*c[j]for j in range(2,9)])
 h=Q(8,125);j=Q(134,125)
 V=(K+Q(75,10**6))**2/Q(3159,10000);A=Q(13,100)
 X=Q(452,1000)
 B=[c[i]/(D+(p[i] if i==1 else -p[i]))for i in range(1,9)]
 t=min((B[0]-B[1])/(1+h),(B[0]-max(B[2:]))/(1+j))
 assert 0<t<B[0] and K*B[0]<2*X*X and V+A*K*K<1-K*K
 for x in [X,Q(3,5)]:
    def func(y):
        M=(B[0]-t)*(1-y*y)+t*(V+A*y*y)
        return (D+(1-D)*x*x-y)*M-x*x*(1-y)**2
    top=max(max(coeff(func,-K+i*K/32,-K+(i+1)*K/32,3))for i in range(64))
    print('test',x,float(top))
    assert top<0
def verify():
 transitions();check();short()
if __name__=='__main__':verify()
