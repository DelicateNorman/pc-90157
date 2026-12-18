"""Two intervals' inner neighbours: 62 and 64 orbitals, thirty fermions."""
from fractions import Fraction as Q
from itertools import product
from math import comb, prod
from pathlib import Path
import gzip
import json
from verifyedges30 import parameters, system, pd, head, direction, monotone

K=F=Q

I=range(3)


def positive(M):
    for i in range(6):
        assert M[i][i]>0
        for j in range(i+1,6):
            y=M[j][i]/M[i][i]
            for k in range(i+1,6):M[j][k]-=y*M[i][k]


def node(L,R,data,K,P):
    assert len(data)==16 and all(type(v)==int for v in data)
    a,b,c,q,beta=data[:3],data[3:6],data[6:9],data[9:15],data[15]
    assert min(a)>0 and beta>=0 and R[3]-L[3]<=1
    def test(level,x):
        M=[[Q(0)]*6 for _ in range(6)]
        for i,k in enumerate(K):
            M[i][i]=M[i+3][i+3]=Q(2*a[i]*comb(sum(K)-k,level),comb(k,level))
            j,l=(i+1)%3,(i+2)%3
            M[j][l]=M[l][j]=Q(b[i])
            M[3+j][3+l]=M[3+l][3+j]=Q(-b[i])
            M[j][3+l]=M[3+l][j]=M[3+j][l]=M[l][3+j]=Q(c[i])
        if level==1:
            h=[(sum(K)-k)*v/18 for k,v in zip(K,x)]+[0]*3
            for i in range(6):
                for j in range(6):
                    M[i][j]+=q[i]*h[j]+h[i]*q[j]
        positive(M)
    test(2,None)
    for x in product(*zip(L[:3],R[:3])):test(1,x)
    for t in (L[3],R[3]):
        u,v=2*t/(1+t*t),(1-t*t)/(1+t*t)
        lin=[u*b[i]+v*c[i] for i in I]
        assert sum(max(z*m,z*n) for z,m,n in zip(lin,L,R))<0
        for w in product(range(3),repeat=3):
            x=[(L[i],(L[i]+R[i])/2,R[i])[w[i]] for i in I]
            y=[(L[i]**2,L[i]*R[i],R[i]**2)[w[i]] for i in I]
            z=sum(a[i]*(1-y[i])+lin[i]*x[i]-b[i]*x[i-1]*x[i-2] for i in I)
            assert z+beta*(sum(y)-P)<0


def boxes(tree,K,ETA,P):
    m=sum(K)
    g=[Q(k-2,m-k-2) for k in K]
    assert sum(g[i]*g[i-1] for i in I)<1
    it=iter(tree)
    stats=[0,0]
    def visit(L,R):
        entry=next(it)
        if entry is None:
            assert sum(t*t for t in R[:3])<P
            stats[0]+=1
        elif type(entry)==int:
            assert 0<=entry<=3
            i=entry
            m=(L[i]+R[i])/2
            visit(L,R[:i]+[m]+R[i+1:])
            visit(L[:i]+[m]+L[i+1:],R)
        else:
            node(L,R,entry,K,P)
            stats[1]+=1
    visit([Q(0)]*3+[Q(-1)],[Q(x,1000) for x in ETA]+[Q(1)])
    assert next(it,it) is it
    return tuple(stats)

def line(m,k,e,ys):
    def coef(t):
        v=1-F(2*t+2,t*(m+1-k+t))
        assert v>0
        return v
    def upper(p):
        b=[F(0)]*(k+2)
        for t in range(p//2,0,-1):
            b[t]=1+coef(t)*b[t+1]+(p-2*t)*e/t
        return b
    assert len(ys)==5
    a,b=upper(2*k)[6],0
    low=upper(2*k-1)
    for t in (5,4,3,2,1):
        y=F(ys[t-1],10**6)
        p=2*y-1-coef(t)*a
        assert p>0
        a,b=y*y/p,(prod(low[1:t+1])/t+coef(t)*b)/p
    return a,b

def mean(r,m,v,hu,p,lp,lines,tree):
    assert r in (6,7) and m in (31,32)
    ks=(r,15-r,m-15)
    s,*eta=[(t+999999)//1000000 for t in v]
    P=F(p,100)
    empty,n=boxes(tree,ks,eta,P)
    H=F(hu,10000);x=F(49,20)
    tau=1-F(2,m-r+1)
    assert F(4,5)<tau<1 and H>x
    monotone(tau,x)
    cnt,margin=head(ks,[F(t,1000) for t in eta],P,H,tau,lp)
    tail=[]
    for u,ys in zip(range(2,61),lines,strict=True):
        d=H if u<60 else x
        e=direction(tau,d)+(u-1)*direction(tau,x)
        a,b=zip(*(line(m,k,e,y) for k,y in zip(ks,ys,strict=True)))
        gap=d+(u-1)*x-(sum(a)+2*u*max(b))/3
        assert gap>0
        tail.append(gap)
    return empty,n,cnt,margin,min(tail)


def points():
    return [(r,m) for m in (31,32) for r in (5,6,7)]


def check(rec):
    r,m,e,v,w,hu,p,lp,lines,d,piv,Y,tree=rec
    assert (r,m) in points()
    assert all(type(t) is int for t in [r,m,e,hu,p,d,*piv,*Y]) and d>0
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    y=[x if i in piv else x*d for i,x in enumerate(Y)]
    caps,_=parameters(r,15-r,m-15,v,w)
    if r>=6:
        assert 0<p<300 and len(lines)==59 and all(type(x) is int for g in lines for line in g for x in line)
        stats=mean(r,m,v,hu,p,lp,lines,tree)
    else:
        assert hu==p==0 and lp==lines==tree==[]
        stats=(0,0,0,K(1),K(1))
    rows,sizes=system(r,m,K(e,10),caps,hu)
    pd(y,sizes)
    val={}
    for a,c in zip(rows,y,strict=True):
        for i,t in a.items():val[i]=val.get(i,0)+t*c
    assert not any(val.values()),(r,m,[t for t,v in val.items() if v][:4])
    assert len(val)==len(piv)
    return len(rows),sum(sizes),len(val),*stats


def records():
    with gzip.open(Path(__file__).with_name('inner30.jsonl.gz'),'rt') as f:
        return [json.loads(s) for s in f]


def cover(data):
    assert [tuple(t[:2]) for t in data]==points()


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    cover(data)
    stats=[check(rec) for rec in data]
    print('records',len(data),'multipliers, signs, cancellations, null, tangent, sector tests',
          [sum(a) for a in list(zip(*stats))[:6]])
    print('minimum margins, floors times 10^6:',
          [min(a)*10**6//1 for a in list(zip(*stats))[6:]])
