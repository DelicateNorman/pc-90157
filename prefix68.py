"""Exact comparisons of simultaneous partial sums in 66 and 68 orbitals."""
from math import comb,prod,isqrt
from functools import cache
from itertools import product
try:
    from gmpy2 import mpq as Q
except ImportError:
    from fractions import Fraction as Q
from pathlib import Path
import gzip,json

def settings(m):
    assert m in (33,34)
    return (Q(8,25),Q(24621,100),Q(24876,100),Q(24401,100),75,65,Q(146,10)) if m==33 else (Q(3077,10000),Q(25941,100),Q(26234,100),Q(25711,100),85,67,Q(151,10))

def up(x):
    assert x>=0
    return Q(1+isqrt(int(x*10**24)),10**12)
def diag(H):
    return [[x if j==i else Q(0) for j in range(len(H))] for i,x in enumerate(H)]
def pd(M):
    for i in range(len(M)):
        assert M[i][i]>0,i
        for j in range(i+1,len(M)):
            r=M[j][i]/M[i][i]
            for k in range(i+1,len(M)):M[j][k]-=r*M[i][k]

@cache
def form(m,l,u,i,j):
    n=m-4-u
    N=comb(m,16)
    pos,neg=settings(m)[4:6]
    z=(32-u-i-j-l)//2
    I=[(s,t) for s,t in product(range(2-i),range(2-j)) if 0<=z-s-t<=n]
    if not I:return None
    r=[z-s-t for s,t in I]
    d=len(I)
    scales=[comb(n,h) for h in r]
    def coeff(y,t):
        # lower one pair: active divided power goes to its predecessor with factor n+1-r
        H=[]
        for p,(s,v) in enumerate(I):
            col={}
            if r[p]:col[s,v]=n+1-r[p]
            if s:col[0,v]=y
            if v:col[s,0]=t
            H.append(col)
        return [[sum((a[g]*b[g]*comb(n,z-1-s-v) for g in a.keys()&b.keys() for s,v in [g]),Q(0)) for a in H] for b in H]
    K=coeff(Q(1),Q(1))
    def projection(mask,sign1=1,sign2=1,weights=None):
        def entry(p,q):
            if u or (i and mask&1) or (j and mask&2):return 0
            s,t=I[p];a,b=I[q]
            if (not mask&1 and s!=a) or (not mask&2 and t!=b):return 0
            w=l+(0 if mask&1 else i+2*s)+(0 if mask&2 else j+2*t)
            if w%2:return 0
            v=1 if weights is None else weights[w//2]
            return Q(scales[p]*scales[q],N)*sign1**abs(s-a)*sign2**abs(t-b)*v
        return [[entry(p,q) for q in range(d)] for p in range(d)]
    projections=[projection(3,x,y) for x,y in [(1,1),(-1,1),(1,-1),(-1,-1)]]
    projections.extend(projection(mask,a,a) for mask in (1,2) for a in (1,-1))
    projections.extend(projection(0,weights=w) for w in [[1,1,0,0,1],[1,0,0,1,1],[1,0,Q(6,70),0,1]])
    out=[]
    for p,(s,t) in enumerate(I):
        for q in range(p+1):
            Z=Q(scales[p] if p==q else 0)
            T=[x[p][q] for x in projections]
            H=T[0];J=H if l==2 else 0;P=H-J
            G=K[p][q]+max(l-2,0)*Z
            T.extend([G+pos*H,G-neg*P,G+Z*(l==2)/3])
            T.extend([Z*(2*s+i),Z*(2*t+j),Z*l,Z])
            out.append((p,q,T))
    return d,coeff,out

@cache
def groups(m):
    data=[]
    for l,u,i,j in product(range(5),range(m-3),range(2),range(2)):
        if (l+u+i+j)%2:continue
        item=form(m,l,u,i,j)
        if item:data.append(((l,u,i,j),*item))
    return data

def verify(m,y,z,prices):
    k,top,hi,lo,*_=settings(m)
    rhs=[k*k]*11+[hi,lo,top,Q(32,m),Q(32,m),Q(64,m),Q(1)]
    assert len(prices)==len(rhs) and min(prices[:-4])>=0
    total=sum(a*b for a,b in zip(prices,rhs))
    support=[(i,v) for i,v in enumerate(prices) if v]
    count=0
    for key,d,coeff,cols in groups(m):
        mat=coeff(y,z)
        for i,j,t in cols:
            mat[j][i]=mat[i][j]=sum(a*t[h] for h,a in support)-mat[i][j]
        try:pd(mat)
        except AssertionError as e:raise ValueError(key,e) from e
        count+=d
    return total,count

from functools import cache
from itertools import combinations
@cache
def prefix(m,g,d):
    t=1-Q(2,m-15)
    def sq(p):
        f=(p+t*d)*p*(1-p)
        b=d*d*(t+(1-t)*p)-(2*d-1)*p*p
        u=f/b
        a=((p+t*d)*(1-2*p)+p-p*p-u*(d*d*(1-t)-2*(2*d-1)*p))/b
        assert a>0 and u>a*p and u>0
        return d*u
    U=[Q(0)]
    for j in range(1,m-4):
        P=Q(16,m)+up(g*j*(m-j)/(2*m))/j
        z=sq(P) if P<=Q(13,25) else d*Q(m-16,4*(m-15))/(d-1)
        U.append(up(j*j*z))
    for b in range(5,12):
        n=m-b
        A=[(16-i)*(n-15+i) for i in range(b+1)]
        V=up(2*g*b*n/m)
        for i in range(b):
            s=Q(A[i+1]-A[i],2)
            U[n]=min(U[n],up(A[i]+s*(Q(32*b,m)-2*i)+abs(s)*V))
    U.extend([up(settings(m)[1])]*5)
    return tuple(U)

def slopes(t):
    out=[]
    for i in range(1,len(t)):
        out.append((t[i]-t[i-1],1))
        while len(out)>1:
            u,c=out[-1];v,b=out[-2]
            if u*b<=v*c:break
            out[-2:]=[(u+v,b+c)]
    v=tuple(z/b for z,b in out for _ in range(b))
    assert len(v)==len(t)-1 and v[-1]>=0
    return v

def cross(u,v):
    return tuple(u[i-2]*v[i-1]-u[i-1]*v[i-2] for i in range(3))
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def vertices(V):
    A=[tuple(map(Q,a[:3])) for a in V]
    b=[Q(a[-1]) for a in V]
    W=set()
    for i,j,k in combinations(range(len(V)),3):
        c=cross(A[i],A[j]);D=dot(c,A[k])
        if not D:continue
        p=cross(A[j],A[k]);q=cross(A[k],A[i])
        z=tuple((x*b[i]+y*b[j]+w*b[k])/D for x,y,w in zip(p,q,c))
        if z not in W and all(dot(a,z)<=r for a,r in zip(A,b)):W.add(z)
    return W


@cache
def load(m):
    tab={}
    with gzip.open(Path(__file__).with_name('planes68.jsonl.gz'),'rt') as stream:
        data=list(map(json.loads,stream))
    assert len(data)==168 and {p[0] for p in data}=={33,34}
    for n,i,j,u in data:
        if n!=m:continue
        assert all(type(h) is int for h in [n,i,j,*u]) and 0<=j<=i<=5
        a,b=Q(i,5),Q(j,5)
        prices=[Q(x,10**7) for x in u]
        base,count=verify(m,a,b,prices)
        assert count==sum(x[1] for x in groups(m))
        r,s,t=prices[-4:-1]
        Y=2*(r*r+s*s+2*t*t-(r+s+2*t)**2/m)
        tab.setdefault((a,b),[]).append((base,Y))
    assert len(tab)==21 and all(len(v)==4 for v in tab.values())
    return tab

def bounds(m,g,d):
    n=m-4
    U=prefix(m,g,d)
    S=settings(m)[6]
    cuts={Q(0),S/n}
    for j in range(m+1):
        if j==n:continue
        x=(U[j]-S)/(j-n)
        if 0<x<S/n:cuts.add(x)
    for x in cuts:
        yield slopes([min(u,S+(j-n)*x) for j,u in enumerate(U)])
    L=[]
    for (a,b),lst in load(m).items():
        val=min(s+up(g*t) for s,t in lst)
        L.append((1-a,a-b,b,up(val)))
    L.extend([(0,0,1,U[m]),(1,-1,0,0),(0,1,-1,0),(-1,0,0,-S),(1,-2,1,0)])
    for w in vertices(L):
        yield slopes(U[:n]+w+U[n+3:])

def certify(m,z,h):
    d=16-Q(240,m)-Q(h,m*m)
    W=[d-dot(v,v) for v in bounds(m,Q(z,1000),d)]
    assert min(W)>0
    return len(W),int(min(W)*10**9)
