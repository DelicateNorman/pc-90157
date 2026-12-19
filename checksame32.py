"""Check the simultaneous comparison on paired and decomposable examples."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as R
from itertools import combinations
from math import prod, comb as C
from pathlib import Path
import gzip
import json
import verifysame32 as V
import replaysame32 as A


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
    q=(r,16-r,m-16)
    # Paired split spectrum, primitive degree u=h-2t with t full pairs.
    def eig(r,k,t):
        u=k-2*t
        if r<u+t or m-r<t:return R(0)
        return R(C(m-u,r-u-t)*C(m-r+t,t)**2,C(m-u,t)*C(m,r))
    def dim(u):return C(2*m,u)-(C(2*m,u-2) if u>1 else 0)
    def mixed(i,j,k):
        if i==j==2 and m>32:
            return sum(dim(k-2*t)*eig(16,k,t)**2 for t in range(k//2+1))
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
    rows,sizes=V.system(r,m,R(edge,10),caps)
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[:off+2]==[0]*(off+1)+[1]
    if r==8:assert res[7]==0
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

def moves(r,m,e,caps):
    # Disjoint determinants in the three positions. These test the
    # coefficients; these examples are not maximizing states.
    j=(r,16-r,m-16)
    b=[2*q for q in j]
    rows,sizes=V.system(r,m,R(e,10),caps)
    def val(key):
        if not key:return 1
        i,k,h=key
        if i==k==2 and m>32:return C(32,h)
        return C(b[i],h) if i==k else 0
    def evalrow(pos):return sum(v*val(key) for key,v in rows[pos].items())
    def ratio(u,a,d):
        x,y,z=sorted(q+d*((i==a)-(i==u)) for i,q in enumerate(j))
        c=R(C(j[u],d)*C(m-j[u]+d,d),C(j[a]+d,d)*C(m-j[a],d))
        assert c==R(C(x+y,x)*C(x+z,x)*C(m,r),C(m,x)*C(16,r)*C(m-j[1],r))
        if a<2 and j[u]-d>=4:
            assert x+y==16 and x in range(4,9)
            return c
        if a==2:assert x+y==16-d
        else:assert x<=3
        if j[u]-d==1:
            assert u==0 and d==3
            return caps[3-u-a]*R(C(m,r),C(16,r)*C(m-j[1],r))
        return c
    if r==8:assert evalrow(7)==-1
    pos=7+(r==8)+2*(b[0]*2+b[1]+3)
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
    r,m,e,v,w,d,idx,y=rec
    count=0
    for method in (V.check,A.replay):
        count+=reject(method,rec[:-3]+[d+1,idx,y])
        count+=reject(method,rec[:-1]+[[-x for x in y]])
        count+=reject(method,rec[:-2]+[[0]+idx[1:],y])
        count+=reject(method,rec[:2]+[e-1]+rec[3:])
        count+=reject(method,[r,109-m]+rec[2:])
        if r==8:
            count+=reject(method,rec[:-1]+[y[:7]+y[8:]])
        for i in (0,5,6,7,8,9,-1):
            q=y.copy()
            q[i]+=1
            count+=reject(method,rec[:-1]+[q])
    return count


def polarization():
    # Two disjoint 16-determinants, signed volume on a fixed complement.
    # Gaussian integer examples; all arithmetic below is exact in binary.
    def f(x,y):return x[0]*y[1]+x[1]*y[0]
    def sq(x):return sum(int(z.real)**2+int(z.imag)**2 for z in x)
    def ab(z):return sq((z,))
    count=0
    for i in range(-2,3):
        for j in range(-2,3):
            x=(1+i*1j,j-1j)
            y=(j+1j,i+2j)
            a=tuple(v+w for v,w in zip(x,y))
            b=tuple(v-w for v,w in zip(x,y))
            assert 4*f(x,y)==f(a,a)-f(b,b)
            assert sq(a)+sq(b)==2*sq(x)+2*sq(y)
            assert ab(f(x,y))<=sq(x)*sq(y)
            count+=1
    x=(1,0)
    y=(0,1)
    z=(1,1j)
    assert ab(f(x,y))==1 and ab(f(z,z))==sq(z)**2
    assert ab(f(x,x))==0 and ab(f(x,y))!=ab(f(x,x))
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('complex polarization tests',polarization())
    with localcontext() as ctx:
        ctx.prec=95
        data=V.records()
        trials=moves_checked=tests=0
        count=reject(V.cover,data[:-1])+reject(V.cover,data[1:]+data[-1:])
        for rec in data:
            r,m,e,v,w,*_=rec
            checks=list(gaps(r,16-r,m-16,v,w))
            assert min(checks)>0
            tests+=len(checks)
            caps=[R(x,y) for x,y in w]
            trials+=trial(r,m,e)
            moves_checked+=moves(r,m,e,caps)
            count+=bad(rec)
        print('paired entries, determinant checks, cap differences, corruptions',trials,moves_checked,tests,count)
