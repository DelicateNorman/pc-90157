"""Polynomial identity for four and six-forms. T0 is the constant column."""
from math import comb
from itertools import combinations_with_replacement as keys
from functools import cache
import sympy as sp
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError('run with assertions enabled')
m=sp.Symbol("m")
B=(4,6,10)
p=[(a,b,i) for a,b in keys(B,2) for i in range(1,(a if a<b else (2 if a==10 else a//2))+1)]
t=[tuple(s) for s in keys((1,2,3),3)]
coords=['constant']+p+t
X=sp.symbols('x:'+str(len(coords)))
var=dict(zip(coords,X))
e=X[0]
def C(n,r):
    return sp.prod(n-i for i in range(r))/sp.factorial(r)
def T(a,b,r):
    if r==0:return e
    if a>b:a,b=b,a
    if a==b:
        r=min(r,a-r)
        if r==0:return e
    return var[a,b,r]
def S(a,b,r):
    return sum((-1)**i*comb(b-i,r)*T(a,b,i) for i in range(min(a,b)+1))
@cache
def M(a,b,r):
    return T(a,b,r)-sum(comb(a-j,r-j)*comb(b-j,r-j)*M(a,b,j)/C(2*m-2*j,r-j) for j in range(r))
@cache
def R(a,b,i):
    return T(a,b,i)-sum(comb(j,i)**2*R(a,b,j)/C(2*m-a-b+2*j,j-i) for j in range(i+1,a+1))
def weights(a,b):
    mat=sp.Matrix(a+1,a+1,lambda i,j:sum((-1)**l*comb(a-j,l)*comb(b-j,l)*comb(j,i-l) for l in range(i+1)))
    return mat.inv()*sp.Matrix([T(a,b,i) for i in range(a+1)])

@cache
def gram(i,j,k):
    i,j,k=sorted((i,j,k))
    if i:return var[i,j,k]
    if j:return T(B[j-1],B[k-1],2)
    if k:return comb(B[k-1],2)*e
    return m*(2*m-1)*e
def build():
    A=sp.Matrix;I=sp.eye
    F=S(4,6,0);f=10*(m-3)*(m-4)/(m*(m-1))
    eq=[T(a,4,1)+T(a,6,1)-T(a,10,1) for a in B]+[T(a,10,a)-F for a in B[:2]]
    iq={'F':F-f*e}
    for a,b in ((4,6),(4,10),(6,10)):
        w=weights(a,b)
        for i in range(1,a,2):
            iq['w',a,b,i]=w[i]
            if a==4:iq['r',a,b,i]=R(a,b,i)
    ps={}
    for r in (1,3,5):
        ids=[i for i in (4,6) if i>=r]
        ps['M',r]=A([[M(i,j,r) for j in ids] for i in ids])
    h=[k*(m-k)/(m-1) for k in (2,3,5)]
    small=[k*(k-1)/(m*(m-1)) for k in (2,3,5)]
    big=[k*(m+1-k)/m for k in (2,3,5)]
    J=A([[-h[1]/h[0],1,0],[-h[2]/h[0],0,1]])
    ps['M',2]=J*A([[M(a,b,2) for b in B] for a in B])*J.T
    w=3*(m-4)/(m-2)
    ps['M',4]=A([[w*w*M(4,4,4)-2*w*M(4,6,4)+M(6,6,4)]])
    Z=I(4)[1:,:];Z[:,0]=-A(small)
    H=J*Z
    G=[A(4,4,lambda u,v:gram(i,u,v)) for i in range(4)]
    for i in range(3):
        ps['pos',i]=H*G[i+1]*H.T
        ps['uc',i]=Z*(big[i]*G[0]-G[i+1])*Z.T
    off=sum((-1)**i*comb(i,2)*T(4,6,i) for i in range(2,5))
    vec=A([6,15])
    upper=(A([[S(6,4,2),off],[off,S(4,6,2)]])-(F-f*e)*vec*vec.T/45)/f
    cross=G[0][1:3,:]
    V=upper.row_join(cross).col_join(cross.T.row_join(G[3]))
    L=sp.zeros(4,6)
    for i in range(2):
        L[i,i]=1
        a=sp.Rational((i+2)*(i+1),20)
        L[i,2:]=-a*I(4)[0,:]-(big[i]/big[2]-a)*Z[2,:]/h[2]
    L[2:,2:]=H
    ps['inv']=L*V*L.T
    return eq,iq,ps

def rows():
    eq,iq,ps=build()
    names=[];L=[]
    for i,v in enumerate(eq):
        names.append(('eq',i));L.append(v)
    for i,v in iq.items():
        names.append(('iq',i));L.append(v)
    for k,A in ps.items():
        for i,j in keys(range(A.rows),2):
            names.append(('ps',k,i,j));L.append(A[i,j]*(1 if i==j else 2))
    def vec(z):
        a,b=sp.linear_eq_to_matrix([z],X)
        assert not b[0]
        return [sp.factor(v) for v in a]
    return names,sp.Matrix([vec(z) for z in L])

def signs(names,row,h):
    assert len(row)==len(names)==65 and all(type(x)==int for x in row)
    count=0
    for j,entry in enumerate(names):
        if entry[0]=='iq':assert row[j]>0
    for key in dict.fromkeys(z[1] for z in names if z[0]=='ps'):
        ids=[i for i,z in enumerate(names) if z[:2]==('ps',key)]
        a=1+max(names[i][3] for i in ids)
        G=sp.zeros(a,a)
        for i in ids:
            u,v=names[i][2:]
            G[u,v]=G[v,u]=row[i]
        if h==22 and key==('M',3):
            assert G[0,1]==G[1,1]==0
            G=G[:1,:1]
        assert all(G[:l,:l].det()>0 for l in range(1,G.rows+1))
        count+=G.rows
    return count


def numerator_matrix(L):
    common=m**2*(m-1)**2*(m-2)**3*(m-3)*(m-4)**2*(m-5)**2
    common*=sp.prod(2*m-j for j in (3,5,7,9))
    def poly(z):return sp.Poly(z,m,domain='QQ')
    Q=poly(common)
    assert Q.degree()==16
    @cache
    def clear(z):
        a,b=z.as_numer_denom()
        f=Q.exquo(poly(b))*poly(a)
        assert f.degree()<=16
        return f
    return [[clear(v) for v in row] for row in L.tolist()]


def check(L,data):
    x=sp.Poly(m-7,m,domain='QQ')
    coeff=[]
    for col in zip(*data,strict=True):
        p=sp.Poly(0,m,domain='QQ')
        for z in reversed(col):p=p*x+z
        coeff.append(p)
    assert len(coeff)==len(L)
    for col in zip(*L,strict=True):
        assert sum(a*b for a,b in zip(coeff,col) if b).is_zero


def run():
    data=json.loads(Path(__file__).with_name('four6.json').read_text())
    assert len(data)==23
    names,L=rows()
    assert L.shape==(65,32)
    print('rows, coefficients:',L.shape)
    print('scalar signs:',len(data)*sum(z[0]=='iq' for z in names))
    print('positive leading minors:',sum(signs(names,w,h) for h,w in enumerate(data)))
    check(numerator_matrix(L),data)
    print('32 polynomial identities verified, degree at most 38')


if __name__=='__main__':
    run()
