"""Alternative reciprocal-binomial normalization and half-space clipping for 66 and 68."""
from itertools import product,combinations_with_replacement
from functools import cache
from math import comb
try:
    from gmpy2 import mpq as F
except ImportError:
    from fractions import Fraction as F
def enumerate_blocks(m):
    for a in range(m-3):
        for p in (0,1):
            for q in (0,1):
                for w in range((a+p+q)%2,5,2):
                    cols=[]
                    for x in range(2-p):
                        for y in range(2-q):
                            t=(32-w-p-q-a)//2-x-y
                            if 0<=t<=m-4-a:cols.append((x,y,t))
                    if cols:yield (a,p,q,w),cols
def build(key,cols,m):
    M=comb(m,16)
    a,p,q,w=key;n=m-4-a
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
        for flag in [1,0]:
            mat.extend(projector(flag,1-flag,b,b,i,j) for b in (1,-1))
        x,y,k=cols[i]
        l=(32-2*k)//2
        z=F(int(i==j and a==0),M)
        mat.extend([z*(l in (0,1,4)),z*(l in (0,3,4)),z*((l in (0,4))+F(3,35)*(l==2))])
        G=H[i][j]+(w-2)*ident*(w>=3)
        mat.extend([G+(10*m-255)*mat[0],G-(2*m-1)*mat[0]*(w!=2),G+F(w==2,3)*ident])
        mat.extend([(x*2+p)*ident,(y*2+q)*ident,w*ident,ident])
        ps.append((i,j,mat))
    return gain,ps,scale

from pathlib import Path
import gzip,json
@cache
def matrices(tag):
    return [build(t,x,tag) for t,x in enumerate_blocks(tag)]
def verify(tag,y,z,c):
    assert len(c)==18 and all(x>=0 for x in c[:-4])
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
def setup(m,d,g):
    s=Fraction(int(d.numerator),int(d.denominator))
    f=tangent(m,s)
    V=[F(0)]
    for j in range(1,m-4):
        a=F(16,m)+upper(g*(m-j)/(2*m*j))
        v=F(f(Fraction(int(a.numerator),int(a.denominator)))) if a<=F(13,25) else F(m-16,4*(m-15))/(d-1)
        q=upper(d*v)*j
        if j>=m-11:q=min(q,min(upper(x+upper(z*g)) for x,z in sectors(m,j)))
        V.append(q)
    return V+[upper(F(24621 if m==33 else 25941,100))]*5
def steeper(t):
    i=0;v=[];m=len(t)-1
    while i<m:
        a,j=max(((t[h]-t[i])/(h-i),h) for h in range(i+1,m+1))
        v.extend([a]*(j-i));i=j
    assert len(v)==m and min(v)>=0
    return v
def clip(m,G,planes):
    # tetrahedron cut <= s0 <= s1 <= s2 <= G
    W={(F(146 if m==33 else 151,10),)*i+(G,)*(3-i):frozenset(set(range(4))-{i}) for i in range(4)}
    for a,(p,q,t) in enumerate(planes,4):
        pos={};neg={};out={}
        for z,L in W.items():
            x,y,w=z
            r=x-2*y+w if p is None else x+p*(y-x)+q*(w-y)-t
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
@cache
def table(m):
    out={}
    with gzip.open(Path(__file__).with_name('planes68.jsonl.gz'),'rt') as stream:
        data=list(map(json.loads,stream))
    assert len(data)==168 and sorted(set(x[0] for x in data))==[33,34]
    for case,i,j,pr in reversed(data):
        if case!=m:continue
        assert all(type(e) is int for e in [i,j,*pr]) and 0<=j<=i<=5
        y,z=F(i,5),F(j,5)
        c=[F(e,10000000) for e in pr]
        assert verify(m,y,z,c)==(649 if m==33 else 659)
        u,v,w,r=c[-4:]
        groups=[u,v,w,w]+[F(0)]*(m-4)
        mean=sum(groups)/m
        rad=2*sum((q-mean)**2 for q in groups)
        val=r+32*mean+F(3200 if m==33 else 3077,10000)**2*sum(c[:11])
        charge=[24876,24401,24621] if m==33 else [26234,25711,25941]
        val+=sum(a*b for a,b in zip(c[11:14],charge))/100
        out.setdefault((y,z),[]).append((val,rad))
    assert len(out)==21 and all(len(L)==4 for L in out.values())
    return out

def cap(m,z,h):
    d=F(16*m*(m-15)-h,m*m)
    g=F(z,1000)
    S=F(146 if m==33 else 151,10)
    n=m-4
    b=setup(m,d,g)
    def visit(l,r):
        w=steeper([min(t,S+(j-n)*(l if j<n else r)) for j,t in enumerate(b)])
        if sum(t*t for t in w)<d:return 1
        assert r-l>F(1,2**28)
        u=(l+r)/2
        return visit(l,u)+visit(u,r)
    cells=visit(0,S/n)
    planes=[(a,b,min(upper(y+upper(g*s)) for y,s in v)) for (a,b),v in table(m).items()]
    vs=clip(m,b[-1],[(None,None,None)]+planes)
    for v in vs:
        w=steeper(b[:n]+list(v)+b[n+3:])
        assert sum(x*x for x in w)<d
    return len(vs),cells
