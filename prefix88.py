"""Exact comparisons of simultaneous partial sums in 88 orbitals."""
from math import comb,prod,isqrt
from functools import cache
from itertools import product
try:
    from gmpy2 import mpq as Q
except ImportError:
    from fractions import Fraction as Q
from pathlib import Path
import gzip,json

S=Q(476,25)
k=Q(2223,10000)
m=44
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
    n=39-u
    N=comb(m,16)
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
    four=[[1,1,0,0,1],[1,0,0,1,1],[1,0,Q(6,70),0,1]]
    projections.extend(projection(mask,a,a,w) for mask in (1,2) for a in (1,-1) for w in four)
    projections.extend(projection(0,weights=w) for w in [[1,1,0,0,0,1],[1,0,0,0,1,1],[1,0,Q(1,21),Q(1,21),0,1]])
    out=[]
    for p,(s,t) in enumerate(I):
        for q in range(p+1):
            Z=Q(scales[p] if p==q else 0)
            T=[x[p][q] for x in projections]
            H=T[0]
            G=K[p][q]+max(l-3,0)*Z
            T.extend([G,G+240*H*(l!=4),G+240*H*(l!=2),G-87*H])
            T.extend([Z*(2*s+i),Z*(2*t+j),Z*l,Z])
            out.append((p,q,T))
    return d,coeff,out

@cache
def groups(m):
    data=[]
    for l,u,i,j in product(range(7),range(40),range(2),range(2)):
        if (l+u+i+j)%2:continue
        item=form(m,l,u,i,j)
        if item:data.append(((l,u,i,j),*item))
    return data

def verify(m,y,z,prices):
    rhs=[k*k]*19+[Q(39724,100),Q(40453,100),Q(40453,100),Q(39463,100),Q(32,m),Q(32,m),Q(96,m),Q(1)]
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
    with gzip.open(Path(__file__).with_name('planes88.jsonl.gz'),'rt') as stream:
        data=list(map(json.loads,stream))
    assert len(data)==252 and m==44
    for i,j,u in data:
        n=m
        assert all(type(h) is int for h in [n,i,j,*u]) and 0<=j<=i<=6
        a,b=Q(i,6),Q(j,6)
        prices=[Q(x,10**8) for x in u]
        base,count=verify(m,a,b,prices)
        assert count==sum(x[1] for x in groups(m))
        r,s,t=prices[-4:-1]
        Y=2*(r*r+s*s+3*t*t-(r+s+3*t)**2/m)
        tab.setdefault((a,b),[]).append((base,Y))
    assert len(tab)==28 and all(len(v)==9 for v in tab.values())
    return tab

R38=Q(38*6,44)
def base(m,g,d,lo,hi):
    tau=1-2/Q(m-15)
    q=Q(16,44)
    U=[Q(0)]
    r2=g/2
    a=max(0,lo,-hi)
    def occ(j):
        W=Q(j*(44-j),44)
        B=Q(6*j,44)
        z=up(r2/R38)
        top=(z if hi>=0 else z-Q(1,10**12))*hi*B
        return min(up(r2*W),top+up(r2*(1-a*a)*(W-B*B/R38)))
    for j in range(1,39):
        p=q+occ(j)/j
        if p<=Q(13,25):
            D=d*d*(tau+(1-tau)*p)-(2*d-1)*p*p
            f=(p+tau*d)*p*(1-p)/D
            s=((p+tau*d)*(1-2*p)+p-p*p-f*(d*d*(1-tau)-2*(2*d-1)*p))/D
            assert s>0 and f>s*p
        else:f=Q(7,29)/(d-1)
        u=up(d*j*j*f)
        b=m-j
        if 6<=b<=11:
            for i in range(b):
                z=Q(30-j-2*i,2)
                assert z<0
                u=min(u,up((16-i)*(j-15+i)+z*(Q(32*b,44)-2*i-2*occ(j))))
        U.append(u)
    return U+[up(Q(39724,100))]*6

@cache
def poly(g):
    V=[]
    limit={}
    for (a,b),lst in load(44).items():
        val=min(s+up(g*t) for s,t in lst)
        limit[a,b]=up(val)
        V.append((1-a,a-b,b,limit[a,b]))
    V.extend([(0,0,1,up(Q(39724,100))),(1,-1,0,0),(0,1,-1,0),(-1,0,0,-S),(1,-2,1,0),(-40,39,0,0),(-41,0,39,0)])
    w=vertices(V)
    inc={a:{i for i,v in enumerate(V) if dot(a,v)==v[3]} for a in w}
    edges=[(p,q) if p[0]<q[0] else (q,p) for p,q in combinations(w,2)
           if len(inc[p]&inc[q])>=2 and p[0]!=q[0]]
    return w,edges,limit[1,0],limit[1,1]
def profiles(g,d,lo,hi):
    U=base(44,g,d,lo,hi)
    w,edges,u,v=poly(g)
    bound=39*U[38]/38
    U[40]=min(U[40],u)
    U[41]=min(U[41],v)
    cut=min(bound,S)
    cuts={Q(0),cut/39}
    for i in range(45):
        if i==39:continue
        x=(U[i]-cut)/(i-39)
        if 0<x<cut/39:cuts.add(x)
    for x in cuts:
        yield slopes([min(t,cut+(j-39)*x) for j,t in enumerate(U)])
    subset=[p for p in w if p[0]<=bound]
    for p,q in edges:
        if p[0]<bound<q[0]:
            subset.append(tuple(x+(y-x)*(bound-p[0])/(q[0]-p[0]) for x,y in zip(p,q)))
    for a in subset:yield slopes(U[:39]+list(a)+U[42:])

def clearance(v,g,lo,hi,d):
    a=max(0,lo,-hi)
    c=[z*z for z in v]
    assert max(c)<=Q(28,100)
    n=sum(c)
    b=sum(c[:38])-Q(38,44)*n
    assert b>=0
    pos=up(g/(2*R38))
    r=(pos if lo<0 else pos-Q(1,10**12))*lo*b
    L=r-up(g*(1-a*a)*(dot(c,c)-n*n/44-b*b/R38)/2)
    lam=Q(118,1000)
    return (L+(d-n)/lam-Q(28,100)*lam*g/2)/d


def certify(z,h,t):
    d=Q(20416-h,1936)
    g=Q(z,1000)
    a=[d-dot(v,v) for v in profiles(g,d,Q(-1),Q(1))]
    assert min(a)>0
    b=[]
    if t<=0:
        for i in range(-10,10):
            l,r=Q(i,10),Q(i+1,10)
            for v in profiles(g,d-Q(1,25),l,r):
                b.append(clearance(v,g,l,r,d)+Q(t-4,10000))
        assert min(b)>0
    return len(a),int(min(a)*10**9),len(b),int(min(b)*10**9) if b else 10**9
