"""Exact verification for m=28,...,32. Keep the range66 modules on the import path."""
from fractions import Fraction as F
from math import isqrt
import json,gzip
from pathlib import Path
from full32params import limits,planes,extend
from verifyrange66 import read
from prefixrange66 import certify
import sectorsrange66 as active

def upper(x):
    assert x>=0
    return F(1+isqrt(int(x*10**24)),10**12)

def spectral(m,z,h):
    # Bounds on the first two modes, and separately the first three.
    d=F(16*m*(m-15)-h,m*m)
    p=F(240,m*(m-1))
    g=F(z,1000)
    S,cap=limits[m]
    w=F(cap,100)
    x=F(2)
    assert p<1<x<w<d
    mu=F(16,m)
    b=1-2*mu
    a=(4*mu-1)/2
    c=F(m-16,4*(m-15))
    assert c/(d-1)>F(1,m)
    def excludes(lo,hi,weights):
        s=sum(weights)
        T=sum(y*v for y,v in zip(lo,weights))
        U=T+b*s
        t=sum(y*v for y,v in zip(hi,weights))
        u=t+b*s
        def coef(t):return (3*(t+b*s)/(m-16)+t/16)/2-s/m
        if U<=0 or coef(T)<a:return False
        assert a>0 and min(lo)>1
        def mass(j):
            ans=0
            for i,v in enumerate(j):
                ans+=v*(v+2*sum(j[i+1:]))*c/((w if len(j)==3 else lo[i])-1)
            return 2*(ans-sum(j)**2/m)
        v=[q*(coef(t)-a*q) for q in weights]
        rhs=sum(q*q*(y+mu*b) for y,q in zip(hi,weights))
        rhs+=s*(2*t+b*s)/m+mass(weights)/8+upper(g*mass(v))
        return T*T/16+U*U/(m-16)>rhs

    def third(l,r):
        if excludes([l]*3,[r]*3,[F(1)]*3):return 1
        assert r-l>F(1,10**7)
        k=(l+r)/2
        return third(l,k)+third(k,r)
    # For the third-mode test l and r enclose the MEAN. Each mode is
    # at least w, not necessarily l; use the fixed lower bound in mass.
    # The equal weights make the first sum depend only on total T.
    def visit(l,r,t,u):
        # y in [l,r], second eigenvalue in [t,u] and second <= first
        l=max(l,t)
        u=min(u,r)
        if l>r or t>u:return 0,0
        V=min(w,t)
        B=(r-V)*(r-p)**2+(u-V)*(u-p)**2+(min(w,u)-x)*S
        if B<=(d-p)**2*(d-x):return 1,0
        if excludes([l,t],[r,u],[F(1),F(3,4)]):return 0,1
        assert max(r-l,u-t)>F(1,10**6),(m,float(l),float(t))
        if r-l>=u-t:
            q=(r+l)/2
            parts=visit(l,q,t,u),visit(q,r,t,u)
        else:
            q=(t+u)/2
            parts=visit(l,r,t,q),visit(l,r,q,u)
        return tuple(a+b for a,b in zip(*parts))
    return third(w,d),*visit(x,d,x,d)

def source(name):
    with gzip.open(Path(__file__).with_name(name+'.jsonl.gz')) as f:
        return list(map(json.loads,f))
def cover(records,run=True):
    assert len(records)==20
    for i,m in enumerate(range(32,27,-1)):
        a,b,c,d=records[4*i:4*i+4]
        assert all(len(r)==11 and all(type(j) is int for j in r[:6]) for r in (a,b,c,d))
        assert a[:6]==[m,0,2300,0,0,0] and b[:6]==[m,0,0,0,0,100*limits[m][0]]
        for r,z,l in [(c,2300,250),(d,250,0)]:
            assert 0<r[3]<1000 and r[:6]==[m,z,l,r[3],200,0]
    if not run:return
    import sinefull32
    sinefull32.phases()
    stats=[]
    with extend(active):
        for plane,t in zip(planes,source('sectorsfull32'),strict=True):
            assert plane==t[:4]
            print('sector',*plane,*active.check(t))
        for row in records:
            m,z,_,h=row[:4]
            q=read(row)
            metrics=[*certify(m,z,h),*spectral(m,z,h)] if z else [0,10**9,0,0,0]
            stats.append([*q,*metrics])
            print('row',*row[:6],*stats[-1])
    return [(min if i==5 else sum)(v) for i,v in enumerate(zip(*stats,strict=True))]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('direct',cover(source('full32')))
