"""Check the simultaneous comparison on paired and decomposable examples."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as R
from itertools import combinations
from math import prod, comb as C
from pathlib import Path
import gzip
import json
import verifyedges30 as V
import replayedges30 as A


def gaps(r,k,l,u,w):
    m=k+l+r
    sigma,*values=[D(v)/10**9 for v in u]
    ks=(r,k,l)
    odds=[D(i)/(m-i) for i in ks]
    g=[D(C(i,2))/C(m-i,2) for i in ks]
    yield sigma-(1+(1-8*prod(odds)).sqrt())/2
    a=sum(g[i]*g[i-1] for i in range(3))
    b=2*prod(g)
    x=1+a+b
    for _ in range(40):
        x-=(x**3-a*x-b)/(3*x*x-a)
    assert abs(x**3-a*x-b)<D('1e-63')
    yield sigma-x
    for i,q in enumerate(ks):
        eta=values[i]
        rho=(odds[i-1]*odds[i-2]).sqrt()
        yield eta+2*((eta-rho)/(1-rho)).sqrt()-3*sigma/(2-sigma)
        for j,Q in ((i,q),(i+3,m-q)):
            n=m-Q
            d=D(w[j][0])/w[j][1]
            L=(((Q+1)*n-m*(1-eta**2))/d).sqrt()
            assert 1<d<D((Q+1)*n)/m
            # Maximize both parabolas, including endpoints (no branch flags).
            x=min((Q*(1-d/(Q+1))).sqrt(),L*Q/(2*(Q+1)))
            y=min((n*(n-d)/(n-1)).sqrt(),L/2)
            yield d-min(1+L*x-(1+1/D(Q))*x*x,L*y-y*y+(n-d)/(n-1))


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('accepted a corruption')


def trial(r,m,edge):
    q=(r,15-r,m-15)
    # Paired split spectrum, primitive degree u=h-2t with t full pairs.
    def eig(r,k,t):
        u=k-2*t
        if r<u+t or m-r<t:return R(0)
        return R(C(m-u,r-u-t)*C(m-r+t,t)**2,C(m-u,t)*C(m,r))
    def dim(u):return C(2*m,u)-(C(2*m,u-2) if u>1 else 0)
    def mixed(i,j,k):
        if i==j==2 and m>30:
            return sum(dim(k-2*t)*eig(15,k,t)**2 for t in range(k//2+1))
        for a in (i,j):
            assert sum(dim(k-2*t)*eig(q[a],k,t) for t in range(k//2+1))==C(2*q[a],k)
        return sum(dim(k-2*t)*eig(q[i],k,t)*eig(q[j],k,t) for t in range(k//2+1))
    def cub(i,t):
        return eig(q[i-1],2,t) if i<4 else R(q[i-4],m)
    def coord(key):
        if not key:return R(1)
        if len(key)==3:return mixed(*key)
        return sum(dim(2-2*t)*prod(cub(i,t) for i in key[1:]) for t in (0,1))
    caps=[R((r+1)*(m-r),m) for r in (*q,*(m-u for u in q))]
    hu=sum(caps[3:])*R(10000,3) if m<=30 else 0
    rows,sizes=V.system(r,m,R(edge,10),caps,hu)
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[:off+2]==[0]*(off+1)+[1]
    for n in sizes:
        M=[[R(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i+1):
                M[i][j]=M[j][i]=res[off]/(1+(i!=j))
                off+=1
        for i in range(n):
            p=M[i][i]
            assert p>=0
            if not p:assert not any(M[i][i:])
            else:
                for j in range(i+1,n):
                    for k in range(i+1,n):
                        M[j][k]-=M[j][i]*M[i][k]/p
    assert off==len(rows)
    return len(rows)

def moves(r,m,e,caps,hu):
    # Disjoint determinants in the three positions. These test the
    # coefficients; these examples are not maximizing states.
    j=(r,15-r,m-15)
    b=[2*q for q in j]
    rows,sizes=V.system(r,m,R(e,10),caps,hu)
    def val(key):
        if not key:return 1
        i,k,h=key
        if i==k==2 and m>30:return C(30,h)
        return C(b[i],h) if i==k else 0
    def evalrow(pos):return sum(v*val(key) for key,v in rows[pos].items())
    def ratio(u,a,d):
        x,y,z=sorted(q+d*((i==a)-(i==u)) for i,q in enumerate(j))
        c=R(C(j[u],d)*C(m-j[u]+d,d),C(j[a]+d,d)*C(m-j[a],d))
        assert c==R(C(x+y,x)*C(x+z,x)*C(m,r),C(m,x)*C(15,r)*C(m-j[1],r))
        if a<2 and j[u]-d>=4:
            assert x+y==15 and x in range(4,8)
            return c
        if a==2:assert x+y==15-d
        else:assert x<=3
        if j[u]-d==1:
            assert u==0 and d==3
            return caps[3-u-a]*R(C(m,r),C(15,r)*C(m-j[1],r))
        return c
    pos=7+2*(b[0]*2+b[1]+3)
    start=pos
    for u,a in ((0,1),(0,2),(1,0),(1,2)):
        for d in (2,3):
            for i in range(3):
                right=ratio(u,a,d)*(i!=a)-(i==u)
                assert evalrow(pos)==C(b[i],2*d)*right
                pos+=1
    count=0
    for a,idx in enumerate(i for i,t in enumerate(sizes) if t==8):
        idx+=6
        for u in range(2):
            if u==a:continue
            assert sizes[idx]==6
            q=5+sum(v*(v+1)//2 for v in sizes[:idx])
            assert evalrow(q)==ratio(u,a,1)*C(2*m-b[a],2)-C(b[u],2)
            idx+=1
            count+=1
    assert count==4 and pos-start==24
    return count+pos-start


def bad(rec):
    from copy import deepcopy
    r,m,e,v,w,hu,p,lp,ys,d,idx,y=rec
    count=0
    for method in (V.check,A.replay):
        count+=reject(method,rec[:-3]+[d+1,idx,y])
        for i in (5,7,-1):
            q=y.copy()
            q[i]+=1
            count+=reject(method,rec[:-1]+[q])
    if hu:
        for method in (V.check,A.replay):
            t=deepcopy(rec)
            t[7][2][0]=-10**12
            count+=reject(method,t)
            t=deepcopy(rec)
            t[8][0][0][0]=0
            count+=reject(method,t)
            t=deepcopy(rec)
            t[5]-=100
            count+=reject(method,t)
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with localcontext() as ctx:
        ctx.prec=95
        data=V.records()
        trials=moves_checked=tests=0
        count=reject(V.cover,data[:-1])+reject(V.cover,data[1:]+data[-1:])
        for rec in data:
            r,m,e,v,w,h,*_=rec
            checks=list(gaps(r,15-r,m-15,v,w))
            assert min(checks)>0
            tests+=len(checks)
            caps=[R(x,y) for x,y in w]
            trials+=trial(r,m,e)
            moves_checked+=moves(r,m,e,caps,h)
            count+=bad(rec)
        print('paired entries, determinant checks, cap differences, corruptions',trials,moves_checked,tests,count)
