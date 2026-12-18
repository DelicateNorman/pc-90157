"""Check the simultaneous comparison on paired and decomposable examples."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as R
from itertools import combinations
from math import prod, comb as C
from pathlib import Path
import gzip
import json
import verifythirty as V
import replaythirty as A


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

def moves(r,m,e,caps,delta):
    # Disjoint determinants in the three positions. These test the
    # coefficients; these examples are not maximizing states.
    j=(r,15-r,m-15)
    b=[2*q for q in j]
    rows,sizes=V.system(r,m,R(e,10),caps,delta)
    def val(key):
        if not key:return 1
        i,k,h=key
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
        scaled=c*R(100000,100000+delta)
        if a==2 and d==1 and m>=350:scaled*=R(1005,1000)
        if a==2 and d==2 and m>=560:scaled*=R(1002,1000)
        return scaled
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


def stress(rec):
    r,m,e,delta,v,w,d,piv,Y=rec
    bad=[rec[:-1]+[Y[:-1]],rec[:-2]+[piv[::-1],Y],rec[:-3]+[d+1,piv,Y]]
    for i in (0,3,5,6,7,30,60,80,87,94,101,120,135,140,150,173,200,398,600,-1):
        z=Y[:]
        z[i]+=1
        bad.append(rec[:-1]+[z])
    bad.extend([rec[:2]+[e-1]+rec[3:],rec[:2]+[e+1]+rec[3:],[(r+1 if r<7 else 4)]+rec[1:],rec[:3]+[delta+1]+rec[4:]])
    return sum(reject(fn,b) for fn in [V.check,A.replay] for b in bad)


def commutator():
    # Integer real and imaginary parts. Each test mode has squared norm four.
    def ip(a,b):return sum(x.conjugate()*b.get(k,0) for k,x in a.items())
    def norm(a):return ip(a,a).real
    def term(out,k,x):out[k]=out.get(k,0)+x
    def sign(i,j):return (-1)**sum(a>b for a in i for b in j)
    def drop(v,A):
        out={}
        for k,x in A.items():
            for p,y in v.items():
                if p<=k:term(out,k-p,sign(p,k-p)*y.conjugate()*x)
        return out
    def one_body(v):
        for p,z in v.items():
            a,b=sorted(p)
            yield a,b,z
            yield b,a,-z
    def cross(v,w,Y,Z):
        # <Y, Gamma(G_v G_w^*) Z>
        ans=0
        for a,b,x in one_body(v):
            for c,d,y in one_body(w):
                if b==d:
                    ans+=x*y.conjugate()*ip(drop({frozenset([a]):1},Y),drop({frozenset([c]):1},Z))
        return ans
    modes=[{frozenset(p):1j**(i*k) for k,p in enumerate([(0,1),(1,2),(2,3),(0,4)])} for i in range(3)]
    for n in (30,):
        X={frozenset(range(n+4))-frozenset(j):((1j)**i)*(1+i%5)
           for i,j in enumerate(combinations(range(8),4))}
        Y=[drop(v,X) for v in modes]
        H={}
        for v,y in zip(modes,Y):
            for p,x in v.items():
                for k,z in y.items():
                    if not p&k:term(H,p|k,x*z*sign(p,k))
        t1=sum(norm(y) for y in Y)
        t2=sum(norm(drop(v,y)) for v in modes for y in Y)
        d=sum(cross(v,w,y,z) for v,z in zip(modes,Y) for w,y in zip(modes,Y))
        wrong=sum(cross(w,v,y,z) for v,z in zip(modes,Y) for w,y in zip(modes,Y))
        assert d!=wrong and norm(H)==4*t1+t2-d
        assert ip(X,H)==t1 and t1**2<=norm(X)*norm(H)
        assert all(cross(v,v,y,y).real>=0 for v,y in zip(modes,Y))


def main():
    commutator()
    print('Complex commutator and reversed-order negative test at degree 30')
    total=corrupt=tests=paired=0
    least=1
    points=[]
    with gzip.open(Path(__file__).with_name('thirty.jsonl.gz'),'rt') as f:
        for line in f:
            z=json.loads(line)
            r,m,e,delta,v,w=z[:6]
            k=15-r
            points.append((r,m))
            caps=V.parameters(r,k,m-15,v,w)[0]
            total+=moves(r,m,e,caps,delta)
            if m in (28,29,30,51,52,60,74,75,80,100,120,128,315,350,500,560,6000):paired+=trial(r,m,e)
            if m in (28,52,120,6000):corrupt+=stress(z)
            for i in range(10):
                u=v[:]
                y=w[:]
                if i<4:u[i]=1
                else:y[i-4]=[100001,100000]
                corrupt+=reject(V.parameters,r,k,m-15,u,y)
                corrupt+=reject(A.validate,r,m,u,y)
            with localcontext() as ctx:
                ctx.prec=90
                for gap in gaps(r,k,m-15,v,w):
                    assert gap>0
                    tests+=1
                    least=min(least,gap)
    for fn in (V.coverage,A.cover):
        fn(points)
        for i in range(len(points)):
            corrupt+=reject(fn,points[:i]+points[i+1:])
            corrupt+=reject(fn,points[:i]+[points[i-1]]+points[i+1:])
    print(total,'comparisons;',tests,'decimal checks; minimum',least)
    print(corrupt,'rejections;',paired,'paired entries')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
