"""Alternative reciprocal-binomial normalization and half-space clipping for 88."""
from itertools import product,combinations_with_replacement
from functools import cache
from math import comb
try:
    from gmpy2 import mpq as F
except ImportError:
    from fractions import Fraction as F
def enumerate_blocks(m):
    for a in range(m-4):
        for p in (0,1):
            for q in (0,1):
                for w in range((a+p+q)%2,7,2):
                    cols=[]
                    for x in range(2-p):
                        for y in range(2-q):
                            t=(32-w-p-q-a)//2-x-y
                            if 0<=t<=m-5-a:cols.append((x,y,t))
                    if cols:yield (a,p,q,w),cols
def build(key,cols,m):
    M=comb(m,16)
    a,p,q,w=key;n=m-5-a
    d=len(cols)
    scale=[comb(n,z) for _,_,z in cols]
    def gain(i,j,f,g):
        x,y,t=cols[i];u,v,r=cols[j]
        if i==j:return (t*(n-t+1)+x*f*f+y*g*g)*F(1,scale[i])
        if r==t:return f*g*F(1,scale[i])
        if r>t:return gain(j,i,f,g)
        if t==r+1 and x<=u and y<=v:return ((u-x)*f+(v-y)*g)*F(t,scale[j])
        return F(0)
    H=[[gain(i,j,1,1) for j in range(d)] for i in range(d)]
    def projector(use1,use2,s,t,index1,index2):
        x,y,k=cols[index1];u,v,h=cols[index2]
        if a or (p and use1) or (q and use2) or (x!=u and not use1) or (y!=v and not use2):
            return F(0)
        return F(s**(x+u)*t**(y+v),M)
    ps=[]
    for i,j in combinations_with_replacement(range(d),2):
        ident=F(i==j,scale[j])
        mat=[projector(1,1,s,t,i,j) for t in [1,-1] for s in [1,-1]]
        x,y,k=cols[i]
        for flag in [1,0]:
            # The occupied pairs outside the projection include the unselected middle pair.
            l=w+(2*y+q if flag else 2*x+p)
            for b in [1,-1]:
                z=projector(flag,1-flag,b,b,i,j)
                mat.extend([z*(l in (0,2,8)),z*(l in (0,6,8)),z*((l in (0,8))+F(3,35)*(l==4))])
        l=32-2*k
        z=F(int(i==j and a==0),M)
        mat.extend([z*(l in (0,2,10)),z*(l in (0,8,10)),z*((l in (0,10))+F(1,21)*(l in (4,6)))])
        G=H[i][j]+max(0,w-3)*ident
        mat.extend([G,G+240*mat[0]*(w in (0,2,6)),G+240*mat[0]*(w in (0,4,6)),G-87*mat[0]])
        mat.extend([(x*2+p)*ident,(y*2+q)*ident,w*ident,ident])
        ps.append((i,j,mat))
    return gain,ps,scale

from pathlib import Path
import gzip,json
@cache
def matrices(tag):
    return [build(t,x,tag) for t,x in enumerate_blocks(tag)]
def verify(tag,y,z,c):
    assert len(c)==27 and all(x>=0 for x in c[:-4])
    nonzero=[(j,v) for j,v in enumerate(c) if v]
    count=0
    for gain,ps,scale in matrices(tag):
        d=len(scale)
        Z=[[0]*d for j in range(d)]
        for i,j,coeff in ps:
            Z[i][j]=sum(coeff[h]*x for h,x in nonzero)-gain(i,j,y,z)
        # fraction-free Schur with opposite pivots
        for j in reversed(range(d)):
            a=Z[j][j]
            assert a>0
            count+=1
            for l in range(j):
                for i in range(l+1):Z[i][l]=Z[i][l]*a-Z[i][j]*Z[l][j]
    return count
from math import isqrt
from pathlib import Path
from fractions import Fraction
from replayprofile14 import tangent
from functools import cache
from itertools import combinations
import json
DEN=2**46
def upper(x):
    assert x>=0
    return F(isqrt(int(x*DEN**2))+1,DEN)
@cache
def sectors(m,n):
    b=m-n
    out=[]
    for a in range(b):
        r=F(30-n-2*a,2)
        base=max(t*(n+1-u-t)-r*(w-F(32*b,m))
           for w in range(2*b+1) for t in range((32-w)//2+1)
           for u in [32-w-2*t] if u+t<=n)
        out.append((base,F(2*b*n,m)*r**2))
    return out
@cache
def table():
    out={}
    with gzip.open(Path(__file__).with_name('planes88.jsonl.gz'),'rt') as f:
        records=list(map(json.loads,f))
    assert len(records)==252
    for i,j,prices in reversed(records):
        assert 0<=j<=i<=6 and all(type(x) is int for x in [i,j,*prices])
        c=[F(x,10**8) for x in prices]
        a,b=F(i,6),F(j,6)
        assert verify(44,a,b,c)==898
        u,v,w,r=c[-4:]
        groups=[u,v,w,w,w]+[F(0)]*39
        mean=sum(groups)/44
        rad=2*sum((q-mean)**2 for q in groups)
        val=r+32*mean+F(2223,10000)**2*sum(c[:19])
        val+=sum(x*y for x,y in zip(c[19:23],(39724,40453,40453,39463),strict=True))/100
        out.setdefault((a,b),[]).append((val,rad))
    assert len(out)==28 and all(len(v)==9 for v in out.values())
    return out

@cache
def limits(g):
    return {(a,b):min(upper(y+upper(g*s)) for y,s in v) for (a,b),v in table().items()}

def steeper(t):
    i=0;v=[];m=len(t)-1
    while i<m:
        a,j=max(((t[h]-t[i])/(h-i),h) for h in range(i+1,m+1))
        v.extend([a]*(j-i));i=j
    assert len(v)==m and min(v)>=0
    return v
def clip(G,planes):
    # tetrahedron cut <= s0 <= s1 <= s2 <= G
    W={(F(476,25),)*i+(G,)*(3-i):frozenset(set(range(4))-{i}) for i in range(4)}
    for a,(p,q,t) in enumerate(planes,4):
        pos={};neg={};out={}
        for z,L in W.items():
            x,y,w=z
            r=x-2*y+w if p is None or isinstance(p,str) else x+p*(y-x)+q*(w-y)-t
            if p=='first':r=x-t
            if p=='second':r=y-40*x/39
            if p=='third':r=w-41*x/39
            if r==0:out[z]=L|{a}
            elif r<0:neg[z]=r;out[z]=L
            else:pos[z]=r
        for u,f in pos.items():
            for v,g in neg.items():
                K=W[u]&W[v]
                if len(K)<2:continue
                w=tuple((f*y-g*x)/(f-g) for x,y in zip(u,v))
                out[w]=out.get(w,frozenset())|K|{a}
        W=out
    return list(W)
def setup(d,g,a,b):
    # First-group and within-group Cauchy bounds, in units of average occupation.
    bound=tangent(44,Fraction(int(d.numerator),int(d.denominator)))
    q=g/2
    tau=max(0,a,-b)
    U=[F(0)]
    for j in range(1,39):
        X=F(6,44*38)
        Y=F(38-j,38*j)
        first=upper(X*q*b*b)
        if b<0:first=F(1,DEN)-first
        occ=min(upper(q*(X+Y)),first+upper(q*Y*(1-tau*tau)))
        p=F(4,11)+occ
        f=F(bound(Fraction(int(p.numerator),int(p.denominator)))) if p<=F(13,25) else F(7,29)/(d-1)
        val=j*upper(d*f)
        if j>=33:
            for l,(base,_) in enumerate(sectors(44,j)):
                val=min(val,upper(base+(j+2*l-30)*j*occ))
        U.append(val)
    return U+[upper(F(9931,25))]*6

def inspect(d,g,a,b,threshold=None):
    U=setup(d if threshold is None else d-F(1,25),g,a,b)
    def holds(v):
        z=[s*s for s in v]
        if threshold is None:return sum(z)<d
        if max(z)>F(7,25):return False
        c=sum(z[:38])/38
        t=sum(z[38:])/6
        assert c>=t
        q=upper((c-t)**2*g*F(38*6,88)*a*a)
        if a<0:q=-q
        else:q-=F(1,DEN)
        rem=sum((s-c)**2 for s in z[:38])+sum((s-t)**2 for s in z[38:])
        q-=upper(g*(1-max(0,a,-b)**2)*rem/2)
        # The sign is reversed because the target is a lower bound.
        return sum(z)+F(59,500)*(d*threshold-q+F(7,25)*F(59,500)*g/2)<d
    S=F(476,25)
    cap=39*U[38]/38
    cut=min(S,cap)
    L=limits(g)
    def visit(l,r):
        B=U.copy()
        B[40]=min(B[40],L[1,0])
        B[41]=min(B[41],L[1,1])
        v=steeper([min(y,cut+(j-39)*(l if j<39 else r)) for j,y in enumerate(B)])
        if holds(v):return 1
        assert r-l>F(1,2**25)
        u=(l+r)/2
        return visit(l,u)+visit(u,r)
    n=visit(F(0),cut/39)
    extra=[(None,None,None),('first',None,cap),('second',None,None),('third',None,None)]
    verts=clip(U[-1],extra+[(p,q,h) for (p,q),h in L.items()])
    for v in verts:assert holds(steeper(U[:39]+list(v)+U[42:]))
    return len(verts),n

def cap(z,h,t):
    d=F(16*44*29-h,44**2)
    g=F(z,1000)
    values=[inspect(d,g,-F(1),F(1))]
    if t<=0:
        for j in range(10,-10,-1):
            values.append(inspect(d,g,F(j-1,10),F(j,10),F(4-t,10000)))
    return [sum(t) for t in zip(*values)]
