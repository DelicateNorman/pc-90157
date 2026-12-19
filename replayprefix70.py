"""Alternative reciprocal-binomial normalization and spectral projectors for 70."""
from itertools import product,combinations_with_replacement
from functools import cache
from math import comb
try:
    from gmpy2 import mpq as F
except ImportError:
    from fractions import Fraction as F
M=comb(35,16)
def mode(s,r):
    return F(comb(s,r),M)
def enumerate_blocks():
    for a in range(32):
        for p in (0,1):
            for q in (0,1):
                for w in range((a+p+q)%2,5,2):
                    cols=[]
                    for x in range(2-p):
                        for y in range(2-q):
                            t=(32-w-p-q-a)//2-x-y
                            if 0<=t<=31-a:cols.append((x,y,t))
                    if cols:yield (a,p,q,w),cols
def build(key,cols,tag):
    a,p,q,w=key;n=31-a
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
    # Project to the minimal full active primitive using all possible eigenvalues.
    allowed=range(w%2,min(32-w,34+w)+1,2)
    g=[(32-w-r)*(36+w-r)//4 for r in allowed]
    B=[[F(i==j) for j in range(d)] for i in range(d)]
    for val in g[1:]:
        B=[[(sum(B[i][h]*scale[h]*H[h][j] for h in range(d))-val*B[i][j])/(g[0]-val) for j in range(d)] for i in range(d)]
    def projector(use1,use2,s,t,index1,index2):
        x,y,k=cols[index1];u,v,h=cols[index2]
        if a or (p and use1) or (q and use2) or (x!=u and not use1) or (y!=v and not use2):
            return F(0)
        return F(s**(x+u)*t**(y+v),M)
    ps=[]
    for i,j in combinations_with_replacement(range(d),2):
        ident=F(i==j,scale[j]);u=B[i][j]/scale[i];v=ident-u
        mat=[projector(1,1,s,t,i,j) for t in [1,-1] for s in [1,-1]]
        for flag in [1,0]:
            mat.extend(projector(flag,1-flag,b,b,i,j) for b in (1,-1))
        x,y,k=cols[i]
        l=(32-2*k)//2
        z=F(int(i==j and a==0),M)
        mat.extend([z*(l in (0,1,4)),z*(l in (0,3,4)),z*((l in (0,4))+F(3,35)*(l==2))])
        Y0=u*mode(33,16) if w==0 else 0
        Y1=u*mode(33,15) if w==2 else 0
        Y2=u*mode(33,14) if w==4 else 0
        assert mat[0]==Y0+Y1+Y2
        G=H[i][j]+(w-2)*ident*(w>=3)
        mat.extend((G,G-68*(Y0+Y2),G+90*mat[0],G+F(w==2,3)*ident))
        base=F(77,2500)*(285*ident-G)+F(1059,500)*(mat[0]+Y1)
        if w==1:
            base+=F(269,500)*u-F(77,2500)*H[i][j]+(285*F(77,2500)-1)*ident
        m1=u if w==1 and a==0 else F(0)
        r=u if w==1 else F(0)
        t=u if w==3 else F(0)
        f=F(269,500)
        active=f*(2*m1-r-t-2*v)
        passive=f*(3*m1-2*r-(w==1)*v-2*(w==2)*ident-(w==3)*ident)
        for op,I,J in [(active,[F(3,20),F(1,2),2,8],[F(1,2),1,2]),(passive,[F(1,5),1,5],[F(1,2),F(3,2)])]:
            for s,h in product(I,J):
                shift=F(0)
                if w in (0,2):
                    shift=F(18101,250000)*u*F(s)**(1-w)+F(347781,500000)*v*F(h)**(1-w)
                mat.append(op-base-shift)
        if tag==3:mat.append(G)
        else:
            Y,Z=(Y0,Y2) if tag==1 else (Y2,Y0)
            mat.extend([-G,G-68*Y,Z,G+165*Y1,G+120*(Y+5*Z),G+90*(Y+3*Z+Y1)])
        z,h=x*2+p,y*2+q
        mat.extend([ident*(F(211*32,35)-36*z-49*h-63*w)/4000,z*ident,h*ident,w*ident,ident])
        ps.append((i,j,mat))
    return gain,ps,scale

from pathlib import Path
import gzip,json
@cache
def matrices(tag):
    return [build(t,x,tag) for t,x in enumerate_blocks()]
def verify(tag,y,z,c):
    assert len(c)==(44 if tag<3 else 39) and all(x>=0 for x in c[:-4])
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
def sectors(n):
    b=35-n
    out=[]
    for a in range(b):
        r=F(30-n-2*a,2)
        base=max(t*(n+1-u-t)-r*(w-F(32*b,35))
           for w in range(2*b+1) for t in range((32-w)//2+1)
           for u in [32-w-2*t] if u+t<=n)
        out.append((base,F(2*b*n,35)*r**2))
    return out
def setup(d,g):
    s=Fraction(int(d.numerator),int(d.denominator))
    f=tangent(35,s)
    V=[F(0)]
    for j in range(1,31):
        a=F(16,35)+upper(g*(35-j)/(70*j))
        v=F(f(Fraction(int(a.numerator),int(a.denominator)))) if a<=F(13,25) else F(19,80)/(d-1)
        q=upper(d*v)*j
        if j>=24:q=min(q,min(upper(x+upper(z*g)) for x,z in sectors(j)))
        V.append(q)
    return V+[upper(F(5457,20))]*5
def steeper(t):
    i=0;v=[]
    while i<35:
        a,j=max(((t[h]-t[i])/(h-i),h) for h in range(i+1,36))
        v.extend([a]*(j-i));i=j
    assert len(v)==35 and min(v)>=0
    return v
def clip(G,planes):
    # tetrahedron 15.6 <= s0 <= s1 <= s2 <= G
    W={(F(78,5),)*i+(G,)*(3-i):frozenset(set(range(4))-{i}) for i in range(4)}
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
def table(tag):
    out={}
    with gzip.open(Path(__file__).with_name('planes70.jsonl.gz'),'rt') as stream:
        data=list(map(json.loads,stream))
    assert len(data)==315 and sorted(set(x[0] for x in data))==[1,2,3]
    for case,s,h0,pr in reversed(data):
        if case==tag:
            assert all(type(e) is int for e in [s,h0,*pr]) and 0<=h0<=s<=5
            y,z=F(s,5),F(h0,5)
            c=[F(e,1000000) for e in pr]
            assert verify(tag,y,z,c)==663
            h,k=sum(c[15:27]),sum(c[27:33])
            u,v,w,r=c[-4:]
            groups=[u,v,w,w]+[F(0)]*31
            mean=sum(groups)/35
            rad=2*sum((q-mean)**2 for q in groups)+F(269,250)**2*(h*h+k*k)
            val=r+32*mean+F(2963,10000)**2*sum(c[:11])-F(56,125)*(h+k)
            val+=sum(p*q for p,q in zip(c[11:15],[27285,27050,27596,27285]))/100
            if tag<3:
                val+=sum(p*F(q,10**8) for p,q in zip(c[33:-5],[-27132000000,27050000000,343665,27290000000,27707000000,27596000000],strict=True))
            else:val+=F(6783,25)*c[33]
            out.setdefault((F(y),F(z)),[]).append((val,c[-5],rad))
    assert len(out)==21 and all(len(x)==5 for x in out.values())
    return out
def cap(z,h,t):
    g=F(z,1000)
    d=F(11200-h,1225)
    b=[F(0)]*31+list(map(F,['-9/500','-49/2000','-63/2000','-63/2000']))
    b=[r-sum(b)/35 for r in b]
    radius=upper(g*sum(v*v for v in b)/2)
    def valid(v,l):
        s=sum(a*a for a in v)
        if l is None:return s<d
        L=F(21,100)
        x=sum((a*a-s/35-d*y)**2 for a,y in zip(v,b,strict=True))
        assert v[0]*v[0]<=F(3,10)
        return s+L*upper(x*g/2)+L*L*F(3,20)*g<d*(1+L*(l+F(t-2,10000)))
    def small(P,l):
        R=[(F(0),F(78,155))]
        n=0
        while R:
            a,c=R.pop()
            v=steeper([min(x,F(78,5)+(j-31)*(a if j<31 else c)) for j,x in enumerate(P)])
            if valid(v,l):n+=1;continue
            assert c-a>F(1,10**8)
            b=(a+c)/2
            R.extend([(a,b),(b,c)])
        return n
    steps=pieces=0
    for mode in ([0,1] if z<=150 else [0]):
        P=setup(d-mode*F(1,20),g)
        cuts=[-radius]+[F(x,1000) for x in range(-10,7,2) if mode and abs(x)<1000*radius]+[radius]
        pieces+=small(P,-radius if mode else None)
        for tag in (3,2,1):
            for l,h0 in zip(cuts,cuts[1:]):
                planes=[(None,None,None)]
                for (y,w),rows in sorted(table(tag).items(),reverse=True):
                    c=min(x+a*h0+upper(g*r) for x,a,r in rows)
                    planes.append((y,w,upper(c)))
                poly=clip(P[-1],planes)
                assert poly
                for q in poly:
                    v=steeper(P[:31]+list(q)+P[34:])
                    assert valid(v,l if mode else None),(z,mode,tag,q)
                    steps+=1
    return steps,pieces
